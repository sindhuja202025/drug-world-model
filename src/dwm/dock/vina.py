from __future__ import annotations

import logging
import shutil
import subprocess
from pathlib import Path
from typing import NamedTuple

from Bio.PDB import PDBParser  # type: ignore[attr-defined]
from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem
from rdkit.Chem import AllChem
from vina import Vina

logger = logging.getLogger(__name__)


class DockingResult(NamedTuple):
    docking_score: float
    pose_path: str


def calculate_docking_box(
    receptor_path: Path, pocket_residues: list[int]
) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    """Calculate box center and sizes around alpha-carbons of pocket residues."""
    if not receptor_path.exists():
        raise FileNotFoundError(f"Receptor file not found: {receptor_path}")

    parser = PDBParser(QUIET=True)  # type: ignore[no-untyped-call]
    structure = parser.get_structure("receptor", str(receptor_path))  # type: ignore[no-untyped-call]

    coords = []
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.get_id()[1] in pocket_residues and "CA" in residue:
                    coords.append(residue["CA"].get_coord())

    if not coords:
        raise ValueError(
            f"Failed to calculate docking grid. Pocket residues {pocket_residues} "
            "do not contain valid anchor points."
        )

    xs = [c[0] for c in coords]
    ys = [c[1] for c in coords]
    zs = [c[2] for c in coords]

    center = (
        float(sum(xs) / len(coords)),
        float(sum(ys) / len(coords)),
        float(sum(zs) / len(coords)),
    )
    size = (
        float(max(xs) - min(xs) + 15.0),
        float(max(ys) - min(ys) + 15.0),
        float(max(zs) - min(zs) + 15.0),
    )
    return center, size


def prepare_receptor(receptor_path: Path) -> Path:
    """Prepare a clean rigid receptor structure using Open Babel."""
    if not receptor_path.exists():
        raise FileNotFoundError(f"Receptor file not found at: {receptor_path}")

    obabel_exe = shutil.which("obabel")
    if not obabel_exe:
        raise RuntimeError("Open Babel executable executable ('obabel') is missing.")

    out_path = receptor_path.with_suffix(".pdbqt")
    cmd = [
        obabel_exe,
        "-ipdb",
        str(receptor_path),
        "-opdbqt",
        "-O",
        str(out_path),
        "-xr",
        "-p",
        "7.4",
    ]

    result = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        raise RuntimeError(f"Open Babel failed: {result.stderr}")

    return out_path


def prepare_ligand(ligand_path: Path) -> Path:
    """Prepare a flexible ligand structure for docking using RDKit and Meeko."""
    if not ligand_path.exists():
        raise FileNotFoundError(f"Ligand coordinate snapshot file not found at: {ligand_path}")

    out_path = ligand_path.with_suffix(".pdbqt")

    if ligand_path.suffix.lower() == ".sdf":
        supplier = Chem.SDMolSupplier(str(ligand_path), removeHs=False)
        mol = supplier[0] if supplier else None
    elif ligand_path.suffix.lower() == ".mol2":
        mol = Chem.MolFromMol2File(str(ligand_path), removeHs=False)
    else:
        mol = Chem.MolFromMolFile(str(ligand_path), removeHs=False)

    if mol is None:
        raise ValueError(
            f"RDKit failed to read or parse the ligand chemistry data inside {ligand_path}."
        )

    preparer = MoleculePreparation()
    setups = preparer.prepare(mol)
    pdbqt_string, _, _ = PDBQTWriterLegacy.write_string(setups[0])

    out_path.write_text(pdbqt_string)
    return out_path


def dock(
    receptor_pdbqt: Path,
    ligand_pdbqt: Path,
    center: tuple[float, float, float],
    size: tuple[float, float, float],
    exhaustiveness: int = 8,
) -> DockingResult:
    """Execute rigorous native configuration calls on the AutoDock Vina simulation core."""
    v = Vina(sf_name="vina")
    v.set_receptor(str(receptor_pdbqt))
    v.set_ligand(str(ligand_pdbqt))

    v.compute_vina_maps(center=list(center), box_size=list(size))
    v.dock(exhaustiveness=exhaustiveness, n_poses=9)

    energies = v.energies()
    docking_score = float(energies[0][0]) if energies else 0.0

    pose_path = ligand_pdbqt.parent / f"{ligand_pdbqt.stem}_docked.pdbqt"
    v.write_poses(str(pose_path), n_poses=9)

    return DockingResult(docking_score=docking_score, pose_path=str(pose_path))


def compute_pose_rmsd(native_path: Path, docked_path: Path) -> float:
    """Calculate the heavy-atom structure alignment root-mean-square distance deviation."""
    if docked_path.suffix.lower() == ".pdbqt":
        with open(docked_path) as f:
            lines = [line for line in f if line.startswith(("ATOM", "HETATM"))]
        temp_pdb = docked_path.with_suffix(".pdb")
        temp_pdb.write_text("".join(lines))
        docked_mol = Chem.MolFromPDBFile(str(temp_pdb), removeHs=False)
        if temp_pdb.exists():
            temp_pdb.unlink()
    else:
        docked_mol = Chem.MolFromPDBFile(str(docked_path), removeHs=False)

    native_supplier = Chem.SDMolSupplier(str(native_path), removeHs=False)
    native_mol = native_supplier[0] if native_supplier else None

    if native_mol is None or docked_mol is None:
        raise ValueError("Failed to parse native template or docked poses for metric comparisons.")

    docked_aligned = Chem.AllChem.AssignBondOrdersFromTemplate(native_mol, docked_mol)  # type: ignore[no-untyped-call]

    try:
        rmsd_value: float = AllChem.GetBestRMS(native_mol, docked_aligned)  # type: ignore[attr-defined]
        return rmsd_value
    except Exception as e:
        raise ValueError(
            f"Symmetry-aware RMSD calculation encountered an alignment error: {e}"
        ) from e
