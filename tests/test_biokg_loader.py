from __future__ import annotations

from pathlib import Path

import polars as pl
import pytest

from dwm.biokg import loader


def test_snapshot_marker_roundtrip(tmp_path: Path) -> None:
    out = tmp_path / "x.parquet"
    out.write_text("placeholder")
    assert not loader._is_up_to_date(out, "v1")
    loader._write_marker(out, "v1")
    assert loader._is_up_to_date(out, "v1")
    assert not loader._is_up_to_date(out, "v2")


def test_parse_opentargets_associations(tmp_path: Path) -> None:
    src = tmp_path / "assoc.parquet"
    pl.DataFrame(
        {
            "targetId": ["ENSG00000146648", "ENSG00000141736"],
            "diseaseId": ["EFO_0003060", "EFO_0003060"],
            "score": [0.85, 0.42],
        }
    ).write_parquet(src)

    df = loader._parse_opentargets_associations(src)
    assert set(df.columns) == {"target_ensembl_id", "disease_efo_id", "evidence_score"}
    assert df.height == 2
    egfr = df.filter(pl.col("target_ensembl_id") == "ENSG00000146648")["evidence_score"][0]
    assert egfr == 0.85


def test_parse_opentargets_targets_explodes_protein_ids(tmp_path: Path) -> None:
    src = tmp_path / "targets.parquet"
    pl.DataFrame(
        {
            "id": ["ENSG00000146648"],
            "approvedSymbol": ["EGFR"],
            "proteinIds": [[{"id": "P00533", "source": "uniprot_swissprot"}]],
        }
    ).write_parquet(src)

    df = loader._parse_opentargets_targets(src)
    assert df.height == 1
    row = df.row(0, named=True)
    assert row["target_ensembl_id"] == "ENSG00000146648"
    assert row["uniprot_id"] == "P00533"
    assert row["symbol"] == "EGFR"


def test_load_opentargets_associations_is_idempotent(tmp_path: Path) -> None:
    src = tmp_path / "assoc.parquet"
    pl.DataFrame({"targetId": ["ENSG1"], "diseaseId": ["EFO_1"], "score": [0.5]}).write_parquet(src)
    out_dir = tmp_path / "out"
    p1 = loader.load_opentargets_associations(out_dir, source=src, snapshot="snap-1")
    assert p1.exists()

    src.unlink()  # if loader re-parses after a successful snapshot, this would error
    p2 = loader.load_opentargets_associations(out_dir, source=src, snapshot="snap-1")
    assert p1 == p2


def test_load_opentargets_without_source_raises(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match="OpenTargets source not provided"):
        loader.load_opentargets_associations(tmp_path / "out")


def test_parse_string_aliases_keeps_only_uniprot() -> None:
    text = (
        "string_id\talias\tsource\n"
        "9606.ENSP1\tP00533\tUniProt_AC\n"
        "9606.ENSP1\tEGFR\tEnsembl_gene_name\n"
        "9606.ENSP2\tP04626\tBLAST_UniProt_AC\n"
    )
    df = loader._parse_string_aliases(text)
    assert df.height == 2
    assert set(df["uniprot_id"].to_list()) == {"P00533", "P04626"}


def test_parse_string_ppi_filters_and_joins() -> None:
    aliases_text = (
        "string_id\talias\tsource\n"
        "9606.ENSP1\tP00533\tUniProt_AC\n"
        "9606.ENSP2\tP04626\tUniProt_AC\n"
        "9606.ENSP3\tQ15303\tUniProt_AC\n"
    )
    aliases_df = loader._parse_string_aliases(aliases_text)
    links_text = (
        "protein1 protein2 combined_score\n9606.ENSP1 9606.ENSP2 900\n9606.ENSP1 9606.ENSP3 600\n"
    )
    df = loader._parse_string_ppi(links_text, aliases_df, min_score=700)
    assert df.height == 1
    row = df.row(0, named=True)
    assert {row["protein_a_uniprot_id"], row["protein_b_uniprot_id"]} == {"P00533", "P04626"}
    assert row["combined_score"] == 900


def test_parse_reactome_species_filter() -> None:
    text = (
        "P00533\tR-HSA-1\thttp://x\tEGFR signaling\tIEA\tHomo sapiens\n"
        "P12345\tR-MMU-2\thttp://x\tMouse pathway\tIEA\tMus musculus\n"
    )
    df = loader._parse_reactome_pathways(text, species_filter="Homo sapiens")
    assert df.height == 1
    assert df.row(0, named=True)["uniprot_id"] == "P00533"


def test_all_sources_lists_expected() -> None:
    assert set(loader.all_sources()) == {"opentargets", "string", "reactome"}
