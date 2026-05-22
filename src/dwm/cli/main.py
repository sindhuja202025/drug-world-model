from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path
from typing import Any

import polars as pl
import typer
from rich.console import Console
from rich.table import Table

from dwm.ingest import chembl as chembl_ingest
from dwm.io.parquet import write_models
from dwm.targets import EGFR

# Core app declarations
app = typer.Typer(
    add_completion=False, no_args_is_help=True, help="Drug World Model CLI management core."
)
ingest_app = typer.Typer(no_args_is_help=True)
biokg_app = typer.Typer(no_args_is_help=True)
biokg_query_app = typer.Typer(no_args_is_help=True)
embed_app = typer.Typer(no_args_is_help=True)
protein_app = typer.Typer(no_args_is_help=True)
dock_app = typer.Typer(help="Structural layout receptor-ligand docking sub-app suites.")

# Register all sub-applications cleanly
app.add_typer(ingest_app, name="ingest", help="Pull data from public sources.")
app.add_typer(biokg_app, name="biokg", help="Load and query the BioKG.")
biokg_app.add_typer(biokg_query_app, name="query", help="Query the materialized BioKG.")
app.add_typer(embed_app, name="embed", help="Train and query graph embeddings.")
app.add_typer(protein_app, name="protein", help="Materialize per-protein object trees on GCS.")
app.add_typer(dock_app, name="dock")

console = Console()


def _not_yet(name: str, issue: int) -> None:
    console.print(
        f"[yellow]`{name}` is not yet implemented. See issue #{issue} for the hand-off.[/yellow]"
    )
    raise typer.Exit(code=2)


@app.command()
def info() -> None:
    table = Table(title="Targets")
    table.add_column("Name")
    table.add_column("UniProt")
    table.add_column("ChEMBL")
    table.add_column("PDBs")
    table.add_row(EGFR.name, EGFR.uniprot_id, EGFR.chembl_id, ", ".join(EGFR.canonical_pdb_ids))
    console.print(table)


@ingest_app.command("chembl")
def ingest_chembl(
    target: str = typer.Option(
        EGFR.uniprot_id,
        "--target",
        "-t",
        help="UniProt accession of the target (default: EGFR P00533)",
    ),
    out: Path = typer.Option(
        Path("data/raw/egfr_chembl.parquet"),
        "--out",
        "-o",
        help="Output parquet path",
    ),
    max_pages: int | None = typer.Option(
        None,
        "--max-pages",
        help="Stop after N pages (useful for smoke tests)",
    ),
) -> None:
    if target == EGFR.uniprot_id:
        chembl_id = EGFR.chembl_id
    else:
        console.print(
            f"[yellow]No registered target for UniProt {target}; "
            "add it to src/dwm/targets/ first.[/yellow]"
        )
        raise typer.Exit(code=2)

    console.print(f"Pulling {chembl_id} activities from ChEMBL…")
    assays = chembl_ingest.collect_assays(chembl_id, target_uniprot_id=target, max_pages=max_pages)
    console.print(f"Collected {len(assays)} binding-type activities.")
    if not assays:
        raise typer.Exit(code=1)
    path = write_models(assays, out)
    console.print(f"Wrote [green]{path}[/green]")


@ingest_app.command("pdbbind")
def ingest_pdbbind(
    root: Path = typer.Option(
        Path("data/raw/pdbbind/refined-set"),
        "--root",
        "-r",
        help="Root of the extracted PDBbind refined-set.",
    ),
    target: str = typer.Option(
        EGFR.uniprot_id,
        "--target",
        "-t",
        help="UniProt accession of the target (default: EGFR P00533).",
    ),
    out: Path = typer.Option(
        Path("data/raw/egfr_pdbbind.parquet"),
        "--out",
        "-o",
        help="Output parquet path.",
    ),
) -> None:
    """Ingest PDBbind refined-set complexes for a target into a parquet."""
    from dwm.ingest import pdbbind as pdbbind_ingest
    from dwm.targets import EGFR as _EGFR

    pdb_ids = _EGFR.canonical_pdb_ids if target == EGFR.uniprot_id else None

    console.print(f"Parsing PDBbind refined-set at [cyan]{root}[/cyan]…")
    complexes = pdbbind_ingest.build_complexes_from_refined_set(
        root,
        target,
        pdb_ids=pdb_ids,
    )
    console.print(f"Found [green]{len(complexes)}[/green] complexes for {target}.")
    if not complexes:
        raise typer.Exit(code=1)

    path = write_models(complexes, out)
    console.print(f"Wrote [green]{path}[/green]")


def _process_single_complex(row: dict[str, Any], table: Table) -> dict[str, Any] | None:
    from dwm.dock.vina import (
        calculate_docking_box,
        compute_pose_rmsd,
        dock,
        prepare_ligand,
        prepare_receptor,
    )

    """Helper function to process a single complex row to satisfy code statement limits."""
    pdb_id = row.get("pdb_id")
    try:
        rec_val: Any = row.get("receptor_pdb_path")
        lig_val: Any = row.get("ligand_sdf_path")

        if rec_val is None or lig_val is None:
            console.print(f"[bold red]Skipping row {pdb_id}: missing file paths.[/bold red]")
            return None

        receptor_path = Path(str(rec_val))
        native_ligand_path = Path(str(lig_val))

        raw_pocket: Any = row.get("pocket_residues")
        if isinstance(raw_pocket, (list | tuple | set)):
            pocket_residues: Iterable[int] = raw_pocket
        else:
            pocket_residues = []

        center, size = calculate_docking_box(receptor_path, list(pocket_residues))

        receptor_pdbqt = prepare_receptor(receptor_path)
        legend_pdbqt = prepare_ligand(native_ligand_path)

        # Fixed: Explicit keyword matching handling exhaustiveness bounds under 100 chars
        dock_res = dock(
            receptor_pdbqt=receptor_pdbqt,
            ligand_pdbqt=legend_pdbqt,
            center=center,
            size=size,
            exhaustiveness=8,
        )
        pose_rmsd = compute_pose_rmsd(native_ligand_path, Path(dock_res.pose_path))

        table.add_row(str(pdb_id), f"{dock_res.docking_score:.2f}", f"{pose_rmsd:.2f}")

        return {
            "pdb_id": pdb_id,
            "docking_score": dock_res.docking_score,
            "pose_rmsd": pose_rmsd,
            "pose_path": dock_res.pose_path,
        }
    except Exception as e:
        console.print(
            f"[bold red]Skipping layout for row matching {pdb_id} "
            f"due to operational exception:[/bold red] {e}"
        )
        return None


@dock_app.command(name="vina")
def run_vina_docking_pipeline(
    complexes: Path = typer.Option(
        ...,
        "--complexes",
        "-c",
        help="Path to input raw parquet files tracking structural properties.",
    ),
    out: Path = typer.Option(
        ..., "--out", "-o", help="Path to output target processed parquet data locations."
    ),
) -> None:
    """Executes the high-throughput AutoDock Vina pipeline over raw structural row records."""
    if not complexes.exists():
        console.print(f"[bold red]Error:[/bold red] Input file {complexes} not found.")
        raise typer.Exit(code=1)

    console.print(
        "[bold cyan]Starting high-throughput docking suite via data layout:[/bold cyan] "
        f"{complexes}"
    )
    df = pl.read_parquet(complexes)

    processed_ids = set()
    if out.exists():
        try:
            existing_df = pl.read_parquet(out)
            if "pdb_id" in existing_df.columns:
                processed_ids = set(existing_df["pdb_id"].to_list())
                console.print(
                    "[bold yellow]Found cached processed metrics records. "
                    f"Skipping {len(processed_ids)} structures.[/bold yellow]"
                )
        except Exception:
            console.print(
                " [yellow]Could not read output path as a parquet cache fallback. "
                "Initializing fresh output log framework instead.[/yellow]"
            )

    results = []

    table = Table(title="Docking Execution Real-time Metrics")
    table.add_column("PDB ID", style="cyan")
    table.add_column("Score (kcal/mol)", style="magenta")
    table.add_column("RMSD (Å)", style="green")

    for row in df.iter_rows(named=True):
        pdb_id = row.get("pdb_id")
        if pdb_id in processed_ids:
            continue

        res = _process_single_complex(row, table)
        if res is not None:
            results.append(res)

    if results:
        new_results_df = pl.DataFrame(results)
        if out.exists() and processed_ids:
            existing_df = pl.read_parquet(out)
            final_df = pl.concat([existing_df, new_results_df], how="vertical")
        else:
            final_df = new_results_df

        out.parent.mkdir(parents=True, exist_ok=True)
        final_df.write_parquet(out)

        console.print(table)
        console.print(
            "[bold green]Pipeline successfully synchronized to Disk repository "
            f"structure:[/bold green] {out}"
        )
    else:
        console.print(
            "[bold yellow]No fresh structural target rows required execution "
            "operations.[/bold yellow]"
        )


@biokg_app.command("load")
def biokg_load(
    source: str = typer.Option(
        ...,
        "--source",
        "-s",
        help="opentargets | string | reactome",
    ),
    out: Path = typer.Option(Path("data/raw/biokg"), "--out", "-o"),
    opentargets_dir: Path | None = typer.Option(
        None,
        "--opentargets-dir",
        help="Local OpenTargets dump root (required when source=opentargets).",
    ),
) -> None:
    from dwm.biokg import loader as biokg_loader

    """Load a BioKG source into normalized parquet under ``out``."""
    src = source.lower()
    if src == "opentargets":
        if opentargets_dir is None:
            console.print(
                "[red]--opentargets-dir is required for source=opentargets "
                "(see docs/BIOKG_SETUP.md for the download flow).[/red]"
            )
            raise typer.Exit(code=2)
        a = biokg_loader.load_opentargets_associations(
            out, source=opentargets_dir / "associationByOverallDirect"
        )
        t = biokg_loader.load_opentargets_targets(out, source=opentargets_dir / "targets")
        d = biokg_loader.load_opentargets_diseases(out, source=opentargets_dir / "diseases")
        console.print(f"Wrote [green]{a}[/green], [green]{t}[/green], [green]{d}[/green]")
    elif src == "string":
        p = biokg_loader.load_string_ppi(out)
        console.print(f"Wrote [green]{p}[/green]")
    elif src == "reactome":
        p = biokg_loader.load_reactome_pathways(out)
        console.print(f"Wrote [green]{p}[/green]")
    else:
        console.print(f"[red]Unknown source: {source}. Use opentargets | string | reactome.[/red]")
        raise typer.Exit(code=2)


@biokg_app.command("build")
def biokg_build(
    biokg_root: Path = typer.Option(Path("data/raw/biokg"), "--biokg-root"),
    kuzu_db: Path = typer.Option(Path("data/processed/biokg.kuzu"), "--kuzu-db"),
) -> None:
    from dwm.biokg import query as biokg_query_mod

    """Materialize the Kuzu graph from parquet snapshots."""
    console.print(f"Building Kuzu graph at [cyan]{kuzu_db}[/cyan] from [cyan]{biokg_root}[/cyan]…")
    biokg_query_mod.build_kuzu_graph(biokg_root, kuzu_db)
    console.print(f"Built [green]{kuzu_db}[/green]")


@biokg_query_app.command("disease-to-targets")
def biokg_query_disease_to_targets(
    efo_id: str = typer.Argument(..., help="Disease EFO id, e.g., EFO_0003060."),
    kuzu_db: Path = typer.Option(Path("data/processed/biokg.kuzu"), "--kuzu-db"),
    max_hops: int = typer.Option(1, "--max-hops"),
    min_evidence: float = typer.Option(0.5, "--min-evidence"),
    limit: int = typer.Option(20, "--limit"),
) -> None:
    from dwm.biokg import query as biokg_query_mod

    """Return proteins targeted by the given disease (ranked)."""
    hits = biokg_query_mod.disease_to_targets(
        efo_id,
        kuzu_db_path=kuzu_db,
        max_hops=max_hops,
        min_evidence=min_evidence,
        limit=limit,
    )
    table = Table(title=f"Targets for {efo_id}")
    table.add_column("Rank", justify="right")
    table.add_column("UniProt")
    table.add_column("Score", justify="right")
    table.add_column("Via")
    for i, h in enumerate(hits, start=1):
        table.add_row(str(i), h.uniprot_id, f"{h.score:.3f}", " → ".join(h.via))
    console.print(table)


@embed_app.command("train")
def embed_train(
    biokg_root: Path = typer.Option(Path("data/raw/biokg"), "--biokg-root"),
    out: Path = typer.Option(Path("data/processed/biokg_embeddings.parquet"), "--out", "-o"),
    dim: int = typer.Option(128, "--dim", "-d", help="Dimensionality of vectors."),
    epochs: int = typer.Option(5, "--epochs", "-e", help="Number of training epochs."),
) -> None:
    """Train MetaPath2Vec embeddings using a unified relationship edge Parquet."""
    try:
        from dwm.embed.node2vec import train_embeddings
    except ImportError as err:
        console.print(
            "[bold red]Error:[/bold red] PyTorch embedding dependencies missing. "
            'Install them using: `uv pip install -e ".[embed]"`'
        )
        raise typer.Exit(code=1) from err

    edge_parquet = biokg_root / "unified_edges.parquet"
    if not edge_parquet.exists():
        edge_parquet = biokg_root

    if not edge_parquet.exists():
        console.print(
            f"[bold red]Error:[/bold red] Ingested graph data snapshot not found at {edge_parquet}"
        )
        raise typer.Exit(code=1)

    console.print(
        f"[bold green]Starting MetaPath2Vec training loop...[/bold green] Processing {edge_parquet}"
    )

    # Fixed: Passing explicit keyword arguments to resolve Mypy argument matching
    train_embeddings(
        biokg_root=edge_parquet,
        out_path=out,
        dim=dim,
        epochs=epochs,
    )
    console.print(
        f"[bold green]Success![/bold green] Embeddings materialized cleanly at [cyan]{out}[/cyan]"
    )

    # Fixed: Use explicit keyword arguments to match the node2vec API signature
    train_embeddings(
        biokg_root=edge_parquet,
        out_path=out,
        dim=dim,
        epochs=epochs,
    )
    console.print(
        f"[bold green]Success![/bold green] Embeddings materialized cleanly at [cyan]{out}[/cyan]"
    )


@embed_app.command("nearest")
def embed_nearest(
    uniprot_id: str = typer.Argument(..., help="UniProt accession to find neighbors for."),
    k: int = typer.Option(20, "--k"),
    embeddings_parquet: Path = typer.Option(
        Path("data/processed/biokg_embeddings.parquet"), "--embeddings", "-i"
    ),
) -> None:
    """Query the latent space to find the top nearest semantic neighbors using Cosine Similarity."""
    try:
        import numpy as np
        import polars as pl
    except ImportError as err:
        console.print("[bold red]Error:[/bold red] Required base dependencies are missing.")
        raise typer.Exit(code=1) from err

    if not embeddings_parquet.exists():
        console.print(f"[bold red]Error:[/bold red] Matrix file not found at {embeddings_parquet}.")
        raise typer.Exit(code=1)

    df = pl.read_parquet(embeddings_parquet)

    target_row = df.filter(pl.col("node_id") == uniprot_id)
    if target_row.is_empty():
        console.print(f"[bold red]Error:[/bold red] Target entity '{uniprot_id}' not found.")
        raise typer.Exit(code=1)

    target_vector = np.array(target_row["embedding"].to_list()[0])

    node_ids = df["node_id"].to_list()
    node_types = df["node_type"].to_list()
    all_embeddings = np.array(df["embedding"].to_list())

    norm_target = target_vector / np.linalg.norm(target_vector)
    norm_all = all_embeddings / np.linalg.norm(all_embeddings, axis=1, keepdims=True)
    similarities = np.dot(norm_all, norm_target)

    raw_indices = np.argsort(similarities)[::-1]

    # Broken up across lines to satisfy line length limitations
    matched_indices: list[Any] = [int(idx) for idx in raw_indices if node_ids[idx] != uniprot_id][
        :k
    ]

    table = Table(title=f"Nearest Semantic Neighbors for {uniprot_id}", title_style="bold cyan")
    table.add_column("Rank", justify="center", style="dim")
    table.add_column("Node ID", style="green")
    table.add_column("Type", style="magenta")
    table.add_column("Cosine Similarity", justify="right", style="cyan")

    for rank, idx in enumerate(matched_indices, 1):
        table.add_row(
            str(rank), str(node_ids[idx]), str(node_types[idx]), f"{similarities[idx]:.4f}"
        )

    console.print(table)


@protein_app.command("stage")
def protein_stage(
    uniprot_id: str = typer.Argument(..., help="UniProt accession to stage."),
    overwrite: bool = typer.Option(False, "--overwrite"),
) -> None:
    _not_yet(f"dwm protein stage {uniprot_id}", issue=8)


if __name__ == "__main__":
    app()
