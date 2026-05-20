from __future__ import annotations

import pytest
from pydantic import ValidationError

from dwm.schemas import Assay, Complex, Ligand, Protein
from dwm.targets import EGFR


def test_egfr_protein_validates() -> None:
    p = Protein(
        uniprot_id=EGFR.uniprot_id,
        name=EGFR.name,
        sequence="MRPSGTAGAALLALLAALCPASRALEEK",
        structure_source="PDB",
        structure_id="1M17",
        pocket_residues=EGFR.pocket_residues,
    )
    assert p.uniprot_id == "P00533"
    assert p.organism_taxid == 9606


def test_protein_rejects_bad_uniprot() -> None:
    with pytest.raises(ValidationError):
        Protein(uniprot_id="not-uniprot", name="x", sequence="A")


def test_protein_rejects_nonstandard_residue() -> None:
    with pytest.raises(ValidationError):
        Protein(uniprot_id="P00533", name="x", sequence="ACDEFGH#")


def test_protein_rejects_bad_structure_source() -> None:
    with pytest.raises(ValidationError):
        Protein(
            uniprot_id="P00533",
            name="x",
            sequence="A",
            structure_source="not-a-source",
        )


def test_ligand_minimal() -> None:
    lig = Ligand(smiles="CCO")
    assert lig.smiles == "CCO"
    assert lig.mw is None


def test_ligand_inchikey_pattern() -> None:
    Ligand(smiles="CCO", inchikey="LFQSCWFLJHTTHZ-UHFFFAOYSA-N")
    with pytest.raises(ValidationError):
        Ligand(smiles="CCO", inchikey="bad-key")


def test_assay_minimal() -> None:
    a = Assay(
        source="ChEMBL",
        standard_type="IC50",
        standard_value=12.5,
        standard_units="nM",
        ligand_smiles="CCO",
    )
    assert a.source == "ChEMBL"


def test_complex_minimal() -> None:
    c = Complex(
        protein_uniprot_id="P00533",
        ligand_smiles="CCO",
        affinity_type="IC50",
        affinity_value=10.0,
        affinity_units="nM",
    )
    assert c.protein_uniprot_id == "P00533"


def test_models_are_frozen() -> None:
    p = Protein(uniprot_id="P00533", name="EGFR", sequence="A")
    with pytest.raises(ValidationError):
        p.name = "other"  # type: ignore[misc]
