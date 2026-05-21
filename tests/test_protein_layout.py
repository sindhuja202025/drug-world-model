from __future__ import annotations

import pytest

from dwm.store import protein_layout as pl


def test_protein_root_simple() -> None:
    assert pl.protein_root("P00533") == "proteins/P00533"


def test_protein_root_rejects_bad_uniprot() -> None:
    with pytest.raises(ValueError, match="invalid UniProt"):
        pl.protein_root("not-uniprot")


def test_alphafold_key() -> None:
    assert (
        pl.alphafold_structure_key("P00533")
        == "proteins/P00533/structure/alphafold/AF-P00533-F1.pdb"
    )


def test_pdb_key_lowercases_id() -> None:
    assert pl.pdb_structure_key("P00533", "1M17") == "proteins/P00533/structure/pdb/1m17.cif"


def test_pdb_key_rejects_bad_id() -> None:
    with pytest.raises(ValueError, match="invalid PDB id"):
        pl.pdb_structure_key("P00533", "M17")


def test_properties_default_name() -> None:
    assert pl.properties_key("P00533") == "proteins/P00533/properties/physchem.parquet"


def test_properties_custom_name() -> None:
    assert (
        pl.properties_key("P00533", "domains.parquet")
        == "proteins/P00533/properties/domains.parquet"
    )


def test_properties_rejects_slash() -> None:
    with pytest.raises(ValueError, match="basename"):
        pl.properties_key("P00533", "sub/file.parquet")


def test_interactions_string() -> None:
    assert pl.interactions_key("P00533", "STRING") == "proteins/P00533/interactions/string.parquet"


def test_interactions_rejects_unknown_source() -> None:
    with pytest.raises(ValueError, match="unknown interactions source"):
        pl.interactions_key("P00533", "made-up-source")


def test_annotations_default() -> None:
    assert pl.annotations_key("P00533") == "proteins/P00533/annotations/uniprot.json"


def test_gs_url_prepends_bucket() -> None:
    key = pl.alphafold_structure_key("P00533")
    assert pl.gs_url(key) == "gs://dwm-data/proteins/P00533/structure/alphafold/AF-P00533-F1.pdb"


def test_bucket_constant() -> None:
    assert pl.BUCKET == "dwm-data"
