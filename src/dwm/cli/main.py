from collections.abc import Iterable
from pathlib import Path
from typing import Any

import polars as pl
import typer
from rich.console import Console
from rich.table import Table

from dwm.dock.vina import (
    calculate_docking_box,
    compute_pose_rmsd,
    dock,
    prepare_ligand,
    prepare_receptor,
)

app = typer.Typer(help="Drug World Model CLI management core.")
dock_app = typer.Typer(help="Structural layout receptor-ligand docking sub-app suites.")
app.add_typer(dock_app, name="dock")

console = Console()


def _process_single_complex(row: dict[str, Any], table: Table) -> dict[str, Any] | None:
    """Helper function to process a single complex row to satisfy code statement limits."""
    pdb_id = row.get("pdb_id")
    try:
        # Safely extract and check type layout constraints to satisfy strict mypy
        rec_val: Any = row.get("receptor_pdb_path")
        lig_val: Any = row.get("ligand_sdf_path")

        if rec_val is None or lig_val is None:
            console.print(f"[bold red]Skipping row {pdb_id}: missing file paths.[/bold red]")
            return None

        receptor_path = Path(str(rec_val))
        native_ligand_path = Path(str(lig_val))

        # Explicit type coercion handling checking for valid collections
        raw_pocket: Any = row.get("pocket_residues")
        if isinstance(raw_pocket, (list, tuple, set)):
            pocket_residues: Iterable[int] = raw_pocket
        else:
            pocket_residues = []

        center, size = calculate_docking_box(receptor_path, pocket_residues)

        receptor_pdbqt = prepare_receptor(receptor_path)
        ligand_pdbqt = prepare_ligand(native_ligand_path)

        dock_res = dock(receptor_pdbqt, ligand_pdbqt, center, size)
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


if __name__ == "__main__":
    app()
