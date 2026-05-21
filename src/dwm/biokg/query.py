"""BioKG query helpers — Kuzu materialized graph + Cypher queries.

Two backends share the same parquet snapshots produced by ``loader.py``:

* **DuckDB** over the raw parquet — fast SQL, no graph semantics. Use it when
  you only need filtered tabular access (not exposed here yet; trivial to add).
* **Kuzu** property graph — materialized once from the parquet, then queried
  with Cypher (BFS / multi-hop / shortest path).

Schema:

* Nodes: ``Protein(uniprot_id)``, ``Disease(efo_id, name)``,
  ``Pathway(reactome_id, name)``
* Edges: ``TARGETS`` (Disease → Protein, evidence_score),
  ``INTERACTS_WITH`` (Protein → Protein, combined_score),
  ``IN_PATHWAY`` (Protein → Pathway)

OpenTargets associations use Ensembl gene IDs (``ENSG…``). The build step joins
on ``opentargets_targets.parquet`` to resolve ENSG → UniProt so ``TARGETS``
endpoints match our UniProt-keyed ``Protein`` table.
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Final, cast

import kuzu  # type: ignore[import-not-found]
import polars as pl

_MIN_INDIRECT_HOPS: Final = 2

KUZU_SCHEMA_DDL: Final = """
CREATE NODE TABLE IF NOT EXISTS Protein(uniprot_id STRING, PRIMARY KEY(uniprot_id));
CREATE NODE TABLE IF NOT EXISTS Disease(efo_id STRING, name STRING, PRIMARY KEY(efo_id));
CREATE NODE TABLE IF NOT EXISTS Pathway(reactome_id STRING, name STRING, PRIMARY KEY(reactome_id));
CREATE REL TABLE IF NOT EXISTS TARGETS(FROM Disease TO Protein, evidence_score DOUBLE);
CREATE REL TABLE IF NOT EXISTS INTERACTS_WITH(FROM Protein TO Protein, combined_score INT64);
CREATE REL TABLE IF NOT EXISTS IN_PATHWAY(FROM Protein TO Pathway);
""".strip()


@dataclass(frozen=True)
class ProteinHit:
    uniprot_id: str
    score: float
    via: tuple[str, ...] = ()


def _exec_ddl(conn: kuzu.Connection, ddl: str) -> None:
    for stmt in (s.strip() for s in ddl.split(";") if s.strip()):
        conn.execute(stmt)


def _rows(conn: kuzu.Connection, cypher: str, params: dict[str, Any]) -> Iterator[list[Any]]:
    """Run a Cypher query and yield each row as a list of column values.

    Wraps Kuzu's ``Connection.execute`` (which is typed as a union and whose
    cursor methods are not fully stubbed) so callers get an iterator of rows
    they can index by position.
    """
    result = cast(kuzu.QueryResult, conn.execute(cypher, params))
    while result.has_next():
        yield cast(list[Any], result.get_next())


def _collect_proteins(
    targets_path: Path | None,
    ppi_path: Path | None,
    reactome_path: Path | None,
) -> pl.DataFrame:
    """Union of UniProt IDs appearing anywhere across sources."""
    frames: list[pl.DataFrame] = []
    if targets_path is not None and targets_path.exists():
        frames.append(pl.read_parquet(targets_path).select(pl.col("uniprot_id")).drop_nulls())
    if ppi_path is not None and ppi_path.exists():
        ppi = pl.read_parquet(ppi_path)
        frames.append(ppi.select(pl.col("protein_a_uniprot_id").alias("uniprot_id")))
        frames.append(ppi.select(pl.col("protein_b_uniprot_id").alias("uniprot_id")))
    if reactome_path is not None and reactome_path.exists():
        frames.append(pl.read_parquet(reactome_path).select(pl.col("uniprot_id")).drop_nulls())
    if not frames:
        return pl.DataFrame({"uniprot_id": pl.Series([], dtype=pl.String)})
    return pl.concat(frames, how="vertical").unique(subset=["uniprot_id"])


def build_kuzu_graph(biokg_root: Path, kuzu_db_path: Path) -> None:
    """Materialize the BioKG Kuzu graph from parquet snapshots under ``biokg_root``.

    Expected files (any subset is accepted; missing files are skipped):

    * ``opentargets_associations.parquet``
      cols: target_ensembl_id, disease_efo_id, evidence_score
    * ``opentargets_targets.parquet`` — cols: target_ensembl_id, uniprot_id, symbol
    * ``opentargets_diseases.parquet`` — cols: disease_efo_id, name (optional)
    * ``string_ppi.parquet``
      cols: protein_a_uniprot_id, protein_b_uniprot_id, combined_score
    * ``reactome_pathways.parquet``
      cols: uniprot_id, reactome_id, pathway_name, evidence_code
    """
    kuzu_db_path.parent.mkdir(parents=True, exist_ok=True)
    db = kuzu.Database(str(kuzu_db_path))
    conn = kuzu.Connection(db)
    _exec_ddl(conn, KUZU_SCHEMA_DDL)

    assoc_path = biokg_root / "opentargets_associations.parquet"
    targets_path = biokg_root / "opentargets_targets.parquet"
    diseases_path = biokg_root / "opentargets_diseases.parquet"
    ppi_path = biokg_root / "string_ppi.parquet"
    reactome_path = biokg_root / "reactome_pathways.parquet"

    # --- Protein nodes (union from all UniProt-bearing sources) ---
    for row in _collect_proteins(targets_path, ppi_path, reactome_path).iter_rows(named=True):
        conn.execute("MERGE (:Protein {uniprot_id: $uid})", {"uid": row["uniprot_id"]})

    # --- Disease nodes ---
    if diseases_path.exists():
        for row in pl.read_parquet(diseases_path).iter_rows(named=True):
            conn.execute(
                "MERGE (:Disease {efo_id: $eid, name: $name})",
                {"eid": row["disease_efo_id"], "name": row.get("name", "") or ""},
            )
    elif assoc_path.exists():
        for row in (
            pl.read_parquet(assoc_path).select("disease_efo_id").unique().iter_rows(named=True)
        ):
            conn.execute(
                "MERGE (:Disease {efo_id: $eid, name: $name})",
                {"eid": row["disease_efo_id"], "name": ""},
            )

    # --- Pathway nodes + IN_PATHWAY edges ---
    if reactome_path.exists():
        reactome = pl.read_parquet(reactome_path).select(
            "uniprot_id", "reactome_id", "pathway_name"
        )
        for row in (
            reactome.select("reactome_id", "pathway_name").unique(subset=["reactome_id"])
        ).iter_rows(named=True):
            conn.execute(
                "MERGE (:Pathway {reactome_id: $rid, name: $name})",
                {"rid": row["reactome_id"], "name": row["pathway_name"] or ""},
            )
        for row in reactome.unique().iter_rows(named=True):
            conn.execute(
                "MATCH (p:Protein {uniprot_id: $uid}), (r:Pathway {reactome_id: $rid}) "
                "CREATE (p)-[:IN_PATHWAY]->(r)",
                {"uid": row["uniprot_id"], "rid": row["reactome_id"]},
            )

    # --- TARGETS edges (join associations on targets to resolve ENSG -> UniProt) ---
    if assoc_path.exists() and targets_path.exists():
        assoc = pl.read_parquet(assoc_path)
        targets = pl.read_parquet(targets_path).select("target_ensembl_id", "uniprot_id")
        edges = assoc.join(targets, on="target_ensembl_id").select(
            "disease_efo_id", "uniprot_id", "evidence_score"
        )
        for row in edges.iter_rows(named=True):
            conn.execute(
                "MATCH (d:Disease {efo_id: $eid}), (p:Protein {uniprot_id: $uid}) "
                "CREATE (d)-[:TARGETS {evidence_score: $score}]->(p)",
                {
                    "eid": row["disease_efo_id"],
                    "uid": row["uniprot_id"],
                    "score": float(row["evidence_score"]),
                },
            )

    # --- INTERACTS_WITH edges ---
    if ppi_path.exists():
        for row in pl.read_parquet(ppi_path).iter_rows(named=True):
            conn.execute(
                "MATCH (a:Protein {uniprot_id: $au}), (b:Protein {uniprot_id: $bu}) "
                "CREATE (a)-[:INTERACTS_WITH {combined_score: $sc}]->(b)",
                {
                    "au": row["protein_a_uniprot_id"],
                    "bu": row["protein_b_uniprot_id"],
                    "sc": int(row["combined_score"]),
                },
            )


def disease_to_targets(
    disease_efo_id: str,
    *,
    kuzu_db_path: Path,
    max_hops: int = 1,
    min_evidence: float = 0.5,
    limit: int = 100,
) -> list[ProteinHit]:
    """Return proteins targeted by the given disease, ranked by evidence.

    ``max_hops=1`` returns direct OpenTargets associations only. ``max_hops>=2``
    additionally expands one PPI hop via STRING and applies a 0.5 decay per
    indirect hop (so direct hits always outrank indirect ones of the same source
    evidence).
    """
    db = kuzu.Database(str(kuzu_db_path))
    conn = kuzu.Connection(db)

    direct_q = (
        "MATCH (d:Disease {efo_id: $eid})-[t:TARGETS]->(p:Protein) "
        "WHERE t.evidence_score >= $min_ev "
        "RETURN p.uniprot_id AS uid, t.evidence_score AS score "
        "ORDER BY score DESC LIMIT $lim"
    )
    hits: dict[str, ProteinHit] = {}
    for row in _rows(conn, direct_q, {"eid": disease_efo_id, "min_ev": min_evidence, "lim": limit}):
        uid = str(row[0])
        hits[uid] = ProteinHit(uniprot_id=uid, score=float(row[1]), via=("TARGETS",))

    if max_hops >= _MIN_INDIRECT_HOPS and hits:
        indirect_q = (
            "MATCH (d:Disease {efo_id: $eid})-[t:TARGETS]->(:Protein)"
            "-[:INTERACTS_WITH]-(p2:Protein) "
            "WHERE t.evidence_score >= $min_ev "
            "RETURN DISTINCT p2.uniprot_id AS uid, t.evidence_score AS score"
        )
        for row in _rows(conn, indirect_q, {"eid": disease_efo_id, "min_ev": min_evidence}):
            uid = str(row[0])
            decayed = float(row[1]) * 0.5
            existing = hits.get(uid)
            if existing is None or existing.score < decayed:
                hits[uid] = ProteinHit(
                    uniprot_id=uid,
                    score=decayed,
                    via=("TARGETS", "INTERACTS_WITH"),
                )

    return _rank(hits.values(), limit)


def _rank(hits: Iterable[ProteinHit], limit: int) -> list[ProteinHit]:
    return sorted(hits, key=lambda h: h.score, reverse=True)[:limit]
