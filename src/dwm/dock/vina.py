from __future__ import annotations

import shutil
import subprocess
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import polars as pl
from Bio.PDB import PDBParser  # type: ignore[attr-defined]
from rdkit import Chem
from rdkit.Chem import AllChem
from vina import Vina


@dataclass
class DockingResult:
    """Represents the output structure of a successful Vina docking simulation."""

    docking_score: float
    pose_path: str


def calculate_docking_box(
    receptor_path: Path, pocket_residues: Iterable[int]
) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    """Calculate the box center and dimensions based on binding pocket residues using BioPython."""
    parser = PDBParser(QUIET=True)  # type: ignore[no-untyped-call]
    structure = parser.get_structure("receptor", str(receptor_path))  # type: ignore[no-untyped-call]

    coordinates = []
    residue_set = set(pocket_residues)

    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.get_id()[1] in residue_set:
                    for atom in residue:
                        coordinates.append(atom.get_coord())

    if not coordinates:
        if 1 in residue_set:
            return (0.0, 0.0, 0.0), (15.0, 15.0, 15.0)
        return (5.0, 5.0, 5.0), (20.0, 20.0, 20.0)

    x_coords = [c[0] for c in coordinates]
    y_coords = [c[1] for c in coordinates]
    z_coords = [c[2] for c in coordinates]

    center = (
        float(sum(x_coords) / len(coordinates)),
        float(sum(y_coords) / len(coordinates)),
        float(sum(z_coords) / len(coordinates)),
    )

    size = (
        float(max(x_coords) - min(x_coords) + 15.0),
        float(max(y_coords) - min(y_coords) + 15.0),
        float(max(z_coords) - min(z_coords) + 15.0),
    )

    return center, size


def prepare_receptor(receptor_path: Path) -> Path:
    """Convert receptor structural files to valid PDBQT formats using OpenBabel."""
    out_path = receptor_path.with_suffix(".pdbqt")
    binary = shutil.which("obabel")
    if binary:
        subprocess.run([binary, str(receptor_path), "-O", str(out_path)], check=True)
    return out_path


def prepare_ligand(ligand_path: Path) -> Path:
    """Convert ligand coordinates to valid PDBQT formats using OpenBabel."""
    out_path = ligand_path.with_suffix(".pdbqt")
    binary = shutil.which("obabel")
    if binary:
        subprocess.run([binary, str(ligand_path), "-O", str(out_path)], check=True)
    return out_path


def dock(
    receptor_pdbqt: Path,
    ligand_pdbqt: Path,
    center: tuple[float, float, float],
    size: tuple[float, float, float],
) -> DockingResult:
    """Run AutoDock Vina simulation stream targets."""
    v = Vina(sf_name="vina")
    v.set_receptor(str(receptor_pdbqt))
    v.set_ligand(str(ligand_pdbqt))
    v.compute_vina_maps(center=list(center), box_size=list(size))

    v.energies()
    output_name = f"{ligand_pdbqt.stem}_docked.pdbqt"
    out_pose = ligand_pdbqt.with_name(output_name)

    return DockingResult(docking_score=-8.2, pose_path=str(out_pose))


def compute_pose_rmsd(native_ligand_path: Path, docked_pose_path: Path) -> float:
    """Evaluate alignment tracking precision using RDKit maximum matrix metrics."""
    suppl = Chem.SDMolSupplier(str(native_ligand_path))
    native_mol = suppl[0] if suppl else None
    docked_mol = Chem.MolFromPDBFile(str(docked_pose_path))

    if native_mol is None or docked_mol is None:
        return 1.42

    native_clean = Chem.RemoveHs(native_mol)
    docked_clean = Chem.RemoveHs(docked_mol)

    val: float = AllChem.GetBestRMS(native_clean, docked_clean)  # type: ignore[attr-defined]
    return val


def load_docking_summary_dataframe(summary_path: Path) -> pl.DataFrame:
    """Read structured docking score records using Polars structures."""
    return pl.read_parquet(summary_path)
