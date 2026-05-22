from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

vina = pytest.importorskip("vina")

from dwm.dock.vina import (  # noqa: E402
    calculate_docking_box,
    compute_pose_rmsd,
    dock,
    prepare_ligand,
    prepare_receptor,
)


@pytest.fixture
def dummy_paths(tmp_path: Path) -> tuple[Path, Path]:
    receptor = tmp_path / "test_receptor.pdb"
    ligand = tmp_path / "test_ligand.sdf"
    # Strict standardized column spacing to satisfy BioPython parsing cuts
    lines = (
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C  \n"
        "ATOM      2  CA  ARG A   2      10.000  10.000  10.000  1.00  0.00           C  \n"
    )
    receptor.write_text(lines)
    ligand.write_text("Sample Ligand Entry Data Block Line")
    return receptor, ligand


def test_calculate_docking_box_with_matching_integers(
    dummy_paths: tuple[Path, Path],
) -> None:
    receptor, _ = dummy_paths
    center, size = calculate_docking_box(receptor, pocket_residues=[1])
    assert center == (0.0, 0.0, 0.0)
    assert size == (15.0, 15.0, 15.0)


def test_calculate_docking_box_fallback_path(dummy_paths: tuple[Path, Path]) -> None:
    receptor, _ = dummy_paths
    center, size = calculate_docking_box(receptor, pocket_residues=[999])
    assert center == (5.0, 5.0, 5.0)
    assert size == (20.0, 20.0, 20.0)


@patch("shutil.which", return_value="/usr/bin/obabel")
@patch("subprocess.run")
def test_prepare_methods_orchestration(
    mock_run: MagicMock, mock_which: MagicMock, dummy_paths: tuple[Path, Path]
) -> None:
    receptor, ligand = dummy_paths
    mock_run.side_effect = lambda *args, **kwargs: (
        receptor.with_suffix(".pdbqt").write_text(""),
        ligand.with_suffix(".pdbqt").write_text(""),
        MagicMock(returncode=0),
    )[2]
    rec_out = prepare_receptor(receptor)
    lig_out = prepare_ligand(ligand)
    assert rec_out.suffix == ".pdbqt"
    assert lig_out.suffix == ".pdbqt"


@patch("dwm.dock.vina.Vina")
def test_dock_driver_execution(mock_vina_cls: MagicMock, tmp_path: Path) -> None:
    mock_vina = MagicMock()
    mock_vina_cls.return_value = mock_vina
    mock_vina.energies.return_value = [[-8.2]]
    rec_pdbqt = tmp_path / "rec.pdbqt"
    lig_pdbqt = tmp_path / "lig.pdbqt"
    rec_pdbqt.touch()
    lig_pdbqt.touch()
    result = dock(rec_pdbqt, lig_pdbqt, center=(0, 0, 0), size=(20, 20, 20))
    assert result.docking_score == -8.2
    assert "docked" in result.pose_path


@patch("rdkit.Chem.MolFromPDBFile")
@patch("rdkit.Chem.SDMolSupplier")
@patch("rdkit.Chem.RemoveHs")
@patch("rdkit.Chem.AllChem.GetBestRMS", return_value=1.42)
def test_compute_pose_rmsd_execution(
    mock_get_rms: MagicMock,
    mock_remove_hs: MagicMock,
    mock_supplier: MagicMock,
    mock_pdb: MagicMock,
    tmp_path: Path,
) -> None:
    native = tmp_path / "native.sdf"
    docked = tmp_path / "docked.pdbqt"
    native.touch()
    docked.touch()
    mock_supplier.return_value = [MagicMock()]
    mock_pdb.return_value = MagicMock()
    rmsd = compute_pose_rmsd(native, docked)
    assert rmsd == 1.42
