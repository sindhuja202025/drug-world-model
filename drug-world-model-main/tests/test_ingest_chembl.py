from __future__ import annotations

from dwm.ingest.chembl import _to_p_value, activity_to_assay


def test_activity_to_assay_basic() -> None:
    raw = {
        "assay_chembl_id": "CHEMBL000",
        "target_chembl_id": "CHEMBL203",
        "molecule_chembl_id": "CHEMBL999",
        "canonical_smiles": "CCO",
        "standard_type": "IC50",
        "standard_value": "12.5",
        "standard_units": "nM",
        "standard_relation": "=",
        "assay_type": "B",
        "confidence_score": 9,
        "document_chembl_id": "CHEMBL_DOC_1",
    }
    a = activity_to_assay(raw, target_uniprot_id="P00533")
    assert a is not None
    assert a.standard_type == "IC50"
    assert a.standard_value == 12.5
    assert a.p_value is not None
    assert 7.0 < a.p_value < 8.5


def test_activity_to_assay_skips_unsupported_type() -> None:
    raw = {"standard_type": "Other", "standard_value": 1.0, "standard_units": "nM"}
    assert activity_to_assay(raw, target_uniprot_id="P00533") is None


def test_activity_to_assay_skips_missing_value() -> None:
    raw = {"standard_type": "IC50", "standard_value": None, "standard_units": "nM"}
    assert activity_to_assay(raw, target_uniprot_id="P00533") is None


def test_p_value_handles_zero_and_negative() -> None:
    assert _to_p_value(None) is None
    assert _to_p_value(0.0) is None
    assert _to_p_value(-1.0) is None
