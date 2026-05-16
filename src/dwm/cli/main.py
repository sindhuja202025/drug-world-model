from __future__ import annotations

from pathlib import Path

import typer
from rich.console import Console
from rich.table import Table

from dwm.ingest import chembl as chembl_ingest
from dwm.io.parquet import write_models
from dwm.targets import EGFR

app = typer.Typer(add_completion=False, no_args_is_help=True)
ingest_app = typer.Typer(no_args_is_help=True)
app.add_typer(ingest_app, name="ingest", help="Pull data from public sources.")

console = Console()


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


if __name__ == "__main__":
    app()
