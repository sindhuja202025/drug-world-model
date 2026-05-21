"""BioKG loaders — OpenTargets, STRING, Reactome → normalized parquet.

Each loader is idempotent via a sibling ``.snapshot`` marker file: if the output
parquet exists and the marker matches the pinned snapshot string, the loader
returns the existing path without re-downloading or re-parsing.

For testability, each loader factors download from parsing. The public
``load_*`` functions accept an optional ``source`` (Path | URL | None). Tests
pass a Path to a small fixture; production usage lets ``source`` default to None
and the function downloads from the canonical URL.

OpenTargets ships a multi-shard parquet directory that is too large to auto-download
in a typical dev loop. The loader expects a local download (instructions in
``docs/BIOKG_SETUP.md``) and accepts either a single parquet file or a directory.
"""

from __future__ import annotations

import gzip
from collections.abc import Iterable
from pathlib import Path
from typing import Final

import httpx
import polars as pl
from tenacity import retry, stop_after_attempt, wait_exponential

OPENTARGETS_SNAPSHOT: Final = "25.06"
OPENTARGETS_PLATFORM_PATH: Final = (
    f"pub/databases/opentargets/platform/{OPENTARGETS_SNAPSHOT}/output/etl/parquet"
)

STRING_VERSION: Final = "12.0"
STRING_PPI_URL: Final = (
    "https://stringdb-downloads.org/download/"
    f"protein.links.full.v{STRING_VERSION}/9606.protein.links.full.v{STRING_VERSION}.txt.gz"
)
STRING_ALIASES_URL: Final = (
    "https://stringdb-downloads.org/download/"
    f"protein.aliases.v{STRING_VERSION}/9606.protein.aliases.v{STRING_VERSION}.txt.gz"
)
STRING_SNAPSHOT: Final = f"v{STRING_VERSION}"

REACTOME_SNAPSHOT: Final = "current"
REACTOME_URL: Final = "https://reactome.org/download/current/UniProt2Reactome_All_Levels.txt"

USER_AGENT: Final = "drug-world-model/0.1 (https://github.com/ravimeduri76/drug-world-model)"


def _snapshot_marker_path(out_path: Path) -> Path:
    return out_path.with_suffix(out_path.suffix + ".snapshot")


def _is_up_to_date(out_path: Path, snapshot: str) -> bool:
    marker = _snapshot_marker_path(out_path)
    return out_path.exists() and marker.exists() and marker.read_text().strip() == snapshot


def _write_marker(out_path: Path, snapshot: str) -> None:
    _snapshot_marker_path(out_path).write_text(snapshot + "\n")


@retry(stop=stop_after_attempt(3), wait=wait_exponential(multiplier=1, min=2, max=30))
def _download_to(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with httpx.stream(
        "GET", url, headers={"User-Agent": USER_AGENT}, timeout=300.0, follow_redirects=True
    ) as r:
        r.raise_for_status()
        with dest.open("wb") as f:
            for chunk in r.iter_bytes(chunk_size=65536):
                f.write(chunk)
    return dest


# ---------------------------------------------------------------------------
# OpenTargets
# ---------------------------------------------------------------------------


def _parse_opentargets_associations(source: Path) -> pl.DataFrame:
    """Read OpenTargets associationByOverallDirect parquet(s); normalize to our schema.

    Accepts either a single .parquet file or a directory of parquet shards.
    """
    if source.is_dir():
        files = sorted(source.glob("*.parquet"))
        if not files:
            raise ValueError(f"no parquet files under {source}")
        df = pl.concat([pl.read_parquet(p) for p in files], how="diagonal_relaxed")
    else:
        df = pl.read_parquet(source)

    # OpenTargets columns of interest: targetId (ENSG…), diseaseId (EFO_…), score, …
    keep = {"targetId", "diseaseId", "score"}
    missing = keep - set(df.columns)
    if missing:
        raise ValueError(f"OpenTargets parquet missing columns: {sorted(missing)}")

    out = df.select(
        pl.col("targetId").alias("target_ensembl_id"),
        pl.col("diseaseId").alias("disease_efo_id"),
        pl.col("score").cast(pl.Float64).alias("evidence_score"),
    )
    return out


def load_opentargets_associations(
    out_dir: Path,
    *,
    source: Path | None = None,
    snapshot: str = OPENTARGETS_SNAPSHOT,
) -> Path:
    """Load OpenTargets direct disease↔target associations into ``out_dir``.

    Args:
        out_dir: Directory to write ``opentargets_associations.parquet`` under.
        source: Optional local Path to a parquet file or shard directory.
            If None, the function will not auto-download (the dataset is multi-GB);
            see ``docs/BIOKG_SETUP.md`` for the manual download flow.

    Returns:
        Path to the written parquet.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "opentargets_associations.parquet"

    if _is_up_to_date(out_path, snapshot):
        return out_path

    if source is None:
        raise FileNotFoundError(
            "OpenTargets source not provided and auto-download is disabled "
            "for the multi-GB dataset. See docs/BIOKG_SETUP.md for the "
            f"manual download flow (snapshot {snapshot})."
        )

    df = _parse_opentargets_associations(source)
    df.write_parquet(out_path)
    _write_marker(out_path, snapshot)
    return out_path


def _parse_opentargets_targets(source: Path) -> pl.DataFrame:
    """Read OpenTargets ``targets`` parquet(s); emit (target_ensembl_id, uniprot_id, symbol).

    Each Ensembl gene may map to multiple UniProt accessions — the output is
    exploded so each (ensembl, uniprot) pair is one row.
    """
    if source.is_dir():
        files = sorted(source.glob("*.parquet"))
        if not files:
            raise ValueError(f"no parquet files under {source}")
        df = pl.concat([pl.read_parquet(p) for p in files], how="diagonal_relaxed")
    else:
        df = pl.read_parquet(source)

    keep = {"id", "approvedSymbol", "proteinIds"}
    missing = keep - set(df.columns)
    if missing:
        raise ValueError(f"OpenTargets targets parquet missing columns: {sorted(missing)}")

    out = (
        df.select(
            pl.col("id").alias("target_ensembl_id"),
            pl.col("approvedSymbol").alias("symbol"),
            pl.col("proteinIds"),
        )
        .explode("proteinIds")
        .with_columns(pl.col("proteinIds").struct.field("id").alias("uniprot_id"))
        .filter(pl.col("uniprot_id").is_not_null())
        .select("target_ensembl_id", "uniprot_id", "symbol")
        .unique(subset=["target_ensembl_id", "uniprot_id"])
    )
    return out


def load_opentargets_targets(
    out_dir: Path,
    *,
    source: Path | None = None,
    snapshot: str = OPENTARGETS_SNAPSHOT,
) -> Path:
    """Load OpenTargets target metadata (ENSG → UniProt mapping) into ``out_dir``."""
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "opentargets_targets.parquet"
    if _is_up_to_date(out_path, snapshot):
        return out_path
    if source is None:
        raise FileNotFoundError(
            "OpenTargets targets source not provided. See docs/BIOKG_SETUP.md "
            f"(snapshot {snapshot})."
        )
    df = _parse_opentargets_targets(source)
    df.write_parquet(out_path)
    _write_marker(out_path, snapshot)
    return out_path


def _parse_opentargets_diseases(source: Path) -> pl.DataFrame:
    """Read OpenTargets ``diseases`` parquet(s); emit (disease_efo_id, name)."""
    if source.is_dir():
        files = sorted(source.glob("*.parquet"))
        if not files:
            raise ValueError(f"no parquet files under {source}")
        df = pl.concat([pl.read_parquet(p) for p in files], how="diagonal_relaxed")
    else:
        df = pl.read_parquet(source)

    keep = {"id", "name"}
    missing = keep - set(df.columns)
    if missing:
        raise ValueError(f"OpenTargets diseases parquet missing columns: {sorted(missing)}")
    return df.select(
        pl.col("id").alias("disease_efo_id"),
        pl.col("name"),
    ).unique(subset=["disease_efo_id"])


def load_opentargets_diseases(
    out_dir: Path,
    *,
    source: Path | None = None,
    snapshot: str = OPENTARGETS_SNAPSHOT,
) -> Path:
    """Load OpenTargets disease metadata (EFO → name) into ``out_dir``."""
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "opentargets_diseases.parquet"
    if _is_up_to_date(out_path, snapshot):
        return out_path
    if source is None:
        raise FileNotFoundError(
            "OpenTargets diseases source not provided. See docs/BIOKG_SETUP.md "
            f"(snapshot {snapshot})."
        )
    df = _parse_opentargets_diseases(source)
    df.write_parquet(out_path)
    _write_marker(out_path, snapshot)
    return out_path


# ---------------------------------------------------------------------------
# STRING
# ---------------------------------------------------------------------------


def _parse_string_aliases(aliases_text: str) -> pl.DataFrame:
    """Parse STRING aliases TSV → string_id → uniprot_id mapping.

    Filters to ``source`` rows that indicate a UniProt accession.
    """
    df = pl.read_csv(
        aliases_text.encode(),
        separator="\t",
        has_header=True,
        new_columns=["string_id", "alias", "source"],
        truncate_ragged_lines=True,
    )
    uniprot = df.filter(
        pl.col("source").str.contains("UniProt_AC", literal=True)
        | pl.col("source").str.contains("BLAST_UniProt_AC", literal=True)
    )
    return uniprot.select(
        pl.col("string_id"),
        pl.col("alias").alias("uniprot_id"),
    ).unique(subset=["string_id"])


def _parse_string_ppi(links_text: str, aliases_df: pl.DataFrame, min_score: int) -> pl.DataFrame:
    """Parse STRING links TSV (space-separated) → normalized PPI parquet."""
    df = pl.read_csv(
        links_text.encode(),
        separator=" ",
        has_header=True,
        truncate_ragged_lines=True,
    )
    if "combined_score" not in df.columns:
        raise ValueError(f"STRING links file missing 'combined_score' column; got {df.columns}")

    filtered = df.filter(pl.col("combined_score") >= min_score)
    out = (
        filtered.join(
            aliases_df.rename({"string_id": "protein1", "uniprot_id": "protein_a_uniprot_id"}),
            on="protein1",
        )
        .join(
            aliases_df.rename({"string_id": "protein2", "uniprot_id": "protein_b_uniprot_id"}),
            on="protein2",
        )
        .select(
            "protein_a_uniprot_id",
            "protein_b_uniprot_id",
            pl.col("combined_score").cast(pl.Int64),
        )
        .unique(subset=["protein_a_uniprot_id", "protein_b_uniprot_id"])
    )
    return out


def load_string_ppi(
    out_dir: Path,
    *,
    species_taxid: int = 9606,
    min_score: int = 700,
    links_source: Path | None = None,
    aliases_source: Path | None = None,
    snapshot: str = STRING_SNAPSHOT,
) -> Path:
    """Load STRING PPI for the given species into ``out_dir``.

    Args:
        out_dir: Directory to write ``string_ppi.parquet`` under.
        species_taxid: NCBI taxon id. Default 9606 (human).
        min_score: Inclusive lower bound on STRING ``combined_score``.
        links_source / aliases_source: Optional local Paths. If None, the
            canonical STRING URLs are used (auto-download).
        snapshot: Pinned STRING version marker.

    Returns:
        Path to the written parquet.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "string_ppi.parquet"

    if _is_up_to_date(out_path, snapshot):
        return out_path

    cache_dir = out_dir / ".cache"
    links_path = links_source or _download_to(
        STRING_PPI_URL, cache_dir / f"{species_taxid}.protein.links.full.txt.gz"
    )
    aliases_path = aliases_source or _download_to(
        STRING_ALIASES_URL, cache_dir / f"{species_taxid}.protein.aliases.txt.gz"
    )

    def _read_text(p: Path) -> str:
        if p.suffix == ".gz":
            with gzip.open(p, "rt") as f:
                return f.read()
        return p.read_text()

    aliases_df = _parse_string_aliases(_read_text(aliases_path))
    df = _parse_string_ppi(_read_text(links_path), aliases_df, min_score)
    df.write_parquet(out_path)
    _write_marker(out_path, snapshot)
    return out_path


# ---------------------------------------------------------------------------
# Reactome
# ---------------------------------------------------------------------------


def _parse_reactome_pathways(text: str, *, species_filter: str | None = None) -> pl.DataFrame:
    """Parse UniProt2Reactome_All_Levels.txt → normalized parquet.

    Columns: uniprot_id, reactome_id, url, pathway_name, evidence_code, species.
    """
    cols = [
        "uniprot_id",
        "reactome_id",
        "url",
        "pathway_name",
        "evidence_code",
        "species",
    ]
    df = pl.read_csv(
        text.encode(),
        separator="\t",
        has_header=False,
        new_columns=cols,
        truncate_ragged_lines=True,
    )
    if species_filter is not None:
        df = df.filter(pl.col("species") == species_filter)
    return df.select("uniprot_id", "reactome_id", "pathway_name", "evidence_code", "species")


def load_reactome_pathways(
    out_dir: Path,
    *,
    species: str = "Homo sapiens",
    source: Path | None = None,
    snapshot: str = REACTOME_SNAPSHOT,
) -> Path:
    """Load Reactome pathway memberships into ``out_dir``.

    Args:
        out_dir: Directory to write ``reactome_pathways.parquet`` under.
        species: Species name as used in the Reactome file (default Homo sapiens).
        source: Optional local Path to ``UniProt2Reactome_All_Levels.txt``. If
            None, downloads from the canonical Reactome URL.
        snapshot: Pinned marker; Reactome publishes a rolling ``current`` release.

    Returns:
        Path to the written parquet.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "reactome_pathways.parquet"

    if _is_up_to_date(out_path, snapshot):
        return out_path

    cache_dir = out_dir / ".cache"
    source_path = source or _download_to(
        REACTOME_URL, cache_dir / "UniProt2Reactome_All_Levels.txt"
    )
    df = _parse_reactome_pathways(source_path.read_text(), species_filter=species)
    df.write_parquet(out_path)
    _write_marker(out_path, snapshot)
    return out_path


# ---------------------------------------------------------------------------
# Convenience
# ---------------------------------------------------------------------------


def all_sources() -> Iterable[str]:
    """Names of supported sources for the CLI."""
    return ("opentargets", "string", "reactome")
