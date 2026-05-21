"""Tests for dwm.ingest.pdbbind — no network, no full archive required."""

from __future__ import annotations

from pathlib import Path

import pytest

from dwm.ingest.pdbbind import build_complexes_from_refined_set, parse_index_file

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

FIXTURE_DIR = Path(__file__).parent / "fixtures"

INDEX_CONTENT = """\
# ==============================================================================
# PDBbind fixture index for testing
# PDB code, resolution, release year, -logKd/Ki, Kd/Ki, reference, ligand name
# ==============================================================================
1abc  2.10  2010   7.52  Ki=30nM       // 1abc.pdf (TST)
2xyz  1.80  2015   8.30  Kd=5nM        // 2xyz.pdf (XYZ)
3tst  2.50  2012   6.00  IC50=1000nM   // 3tst.pdf (TST)
"""


@pytest.fixture()
def fixture_index(tmp_path: Path) -> Path:
    """Write a small fixture index file and return its path."""
    index_dir = tmp_path / "index"
    index_dir.mkdir()
    index_path = index_dir / "INDEX_general_PL_data.2020"
    index_path.write_text(INDEX_CONTENT)
    return index_path


@pytest.fixture()
def fixture_refined_set(tmp_path: Path, fixture_index: Path) -> Path:
    """Build a minimal refined-set directory with one real mol2 fixture."""
    root = tmp_path

    # copy fixture mol2 into a pdb_id subdirectory
    pdb_dir = root / "1abc"
    pdb_dir.mkdir()

    src_mol2 = FIXTURE_DIR / "test_ligand.mol2"
    dst_mol2 = pdb_dir / "1abc_ligand.mol2"
    dst_mol2.write_text(src_mol2.read_text())

    return root


# ---------------------------------------------------------------------------
# parse_index_file tests
# ---------------------------------------------------------------------------


def test_parse_index_file_returns_correct_count(fixture_index: Path) -> None:
    """Three non-comment lines → three records."""
    records = parse_index_file(fixture_index)
    assert len(records) == 3


def test_parse_index_file_fields(fixture_index: Path) -> None:
    """First record has correct pdb_id, binding_type, value, units."""
    records = parse_index_file(fixture_index)
    first = records[0]
    assert first["pdb_id"] == "1abc"
    assert first["resolution"] == "2.10"
    assert first["release_year"] == "2010"
    assert first["binding_type"] == "Ki"
    assert first["value"] == "30"
    assert first["units"] == "nM"


def test_parse_index_file_ic50(fixture_index: Path) -> None:
    """IC50 affinity string is parsed correctly."""
    records = parse_index_file(fixture_index)
    third = records[2]
    assert third["binding_type"] == "IC50"
    assert third["value"] == "1000"
    assert third["units"] == "nM"


def test_parse_index_file_skips_comments(fixture_index: Path) -> None:
    """Comment lines starting with # are not included in output."""
    records = parse_index_file(fixture_index)
    for r in records:
        assert not r["pdb_id"].startswith("#")


# ---------------------------------------------------------------------------
# build_complexes_from_refined_set tests
# ---------------------------------------------------------------------------


def test_build_complexes_returns_complex(fixture_refined_set: Path, fixture_index: Path) -> None:
    """One mol2 fixture → one Complex with correct fields."""
    complexes = build_complexes_from_refined_set(
        fixture_refined_set,
        "P00533",
        pdb_ids=("1abc",),
        index_path=fixture_index,
    )
    assert len(complexes) == 1
    c = complexes[0]
    assert c.pdb_id == "1abc"
    assert c.protein_uniprot_id == "P00533"
    assert c.pose_source == "PDBbind"
    assert c.ligand_smiles != ""
    assert c.affinity_type == "Ki"
    assert c.affinity_value == pytest.approx(30.0)
    assert c.affinity_units == "nM"


def test_build_complexes_missing_mol2_skipped(
    fixture_refined_set: Path, fixture_index: Path
) -> None:
    """PDB IDs with no mol2 file are silently skipped."""
    complexes = build_complexes_from_refined_set(
        fixture_refined_set,
        "P00533",
        pdb_ids=("1abc", "2xyz"),  # 2xyz has no mol2
        index_path=fixture_index,
    )
    assert len(complexes) == 1
    assert complexes[0].pdb_id == "1abc"


def test_build_complexes_missing_index_raises(tmp_path: Path) -> None:
    """FileNotFoundError raised when index file does not exist."""
    with pytest.raises(FileNotFoundError, match="PDBbind index not found"):
        build_complexes_from_refined_set(tmp_path, "P00533")
