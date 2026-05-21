from __future__ import annotations

from pathlib import Path

import polars as pl  # Added back to resolve the F821 undefined name errors
import pytest

# Guard the entire test module so it safely skips if kuzu isn't installed
kuzu = pytest.importorskip("kuzu")

# Lazy import project modules after the skip guard to prevent collection crashes
from dwm.biokg.query import ProteinHit, build_kuzu_graph, disease_to_targets  # noqa: E402

pytest.importorskip("kuzu")


def _write_fixture(biokg_root: Path) -> None:
    """Write a tiny biokg parquet set: lung adenocarcinoma → EGFR (and ERBB2 via PPI)."""
    biokg_root.mkdir(parents=True, exist_ok=True)

    pl.DataFrame(
        {
            "target_ensembl_id": ["ENSG_EGFR", "ENSG_FAKE"],
            "disease_efo_id": ["EFO_0003060", "EFO_0003060"],
            "evidence_score": [0.85, 0.10],
        }
    ).write_parquet(biokg_root / "opentargets_associations.parquet")

    pl.DataFrame(
        {
            "target_ensembl_id": ["ENSG_EGFR", "ENSG_FAKE", "ENSG_ERBB2"],
            "uniprot_id": ["P00533", "FAKE01", "P04626"],
            "symbol": ["EGFR", "FAKE", "ERBB2"],
        }
    ).write_parquet(biokg_root / "opentargets_targets.parquet")

    pl.DataFrame(
        {
            "disease_efo_id": ["EFO_0003060"],
            "name": ["lung adenocarcinoma"],
        }
    ).write_parquet(biokg_root / "opentargets_diseases.parquet")

    pl.DataFrame(
        {
            "protein_a_uniprot_id": ["P00533"],
            "protein_b_uniprot_id": ["P04626"],
            "combined_score": [950],
        }
    ).write_parquet(biokg_root / "string_ppi.parquet")

    pl.DataFrame(
        {
            "uniprot_id": ["P00533"],
            "reactome_id": ["R-HSA-EGFR-PATHWAY"],
            "pathway_name": ["EGFR signaling"],
            "evidence_code": ["IEA"],
            "species": ["Homo sapiens"],
        }
    ).write_parquet(biokg_root / "reactome_pathways.parquet")


def test_disease_to_targets_returns_egfr_for_lung_adenocarcinoma(tmp_path: Path) -> None:
    biokg_root = tmp_path / "biokg"
    _write_fixture(biokg_root)
    db = tmp_path / "graph.kuzu"
    build_kuzu_graph(biokg_root, db)

    hits = disease_to_targets("EFO_0003060", kuzu_db_path=db, max_hops=1, min_evidence=0.5)

    assert hits, "expected at least one hit"
    assert isinstance(hits[0], ProteinHit)
    assert hits[0].uniprot_id == "P00533"
    assert hits[0].score == pytest.approx(0.85)
    assert hits[0].via == ("TARGETS",)


def test_min_evidence_filters_low_score(tmp_path: Path) -> None:
    biokg_root = tmp_path / "biokg"
    _write_fixture(biokg_root)
    db = tmp_path / "graph.kuzu"
    build_kuzu_graph(biokg_root, db)

    hits = disease_to_targets("EFO_0003060", kuzu_db_path=db, max_hops=1, min_evidence=0.5)
    uniprot_ids = {h.uniprot_id for h in hits}
    assert "FAKE01" not in uniprot_ids  # 0.10 < 0.5


def test_multi_hop_reaches_ppi_neighbor(tmp_path: Path) -> None:
    biokg_root = tmp_path / "biokg"
    _write_fixture(biokg_root)
    db = tmp_path / "graph.kuzu"
    build_kuzu_graph(biokg_root, db)

    hits = disease_to_targets("EFO_0003060", kuzu_db_path=db, max_hops=2, min_evidence=0.5)
    uniprot_ids = {h.uniprot_id for h in hits}
    assert "P00533" in uniprot_ids  # direct
    assert "P04626" in uniprot_ids  # via STRING PPI to EGFR

    # Direct EGFR should still outrank ERBB2 (decayed by 0.5)
    egfr = next(h for h in hits if h.uniprot_id == "P00533")
    erbb2 = next(h for h in hits if h.uniprot_id == "P04626")
    assert egfr.score > erbb2.score
    assert erbb2.via == ("TARGETS", "INTERACTS_WITH")


def test_unknown_disease_returns_empty(tmp_path: Path) -> None:
    biokg_root = tmp_path / "biokg"
    _write_fixture(biokg_root)
    db = tmp_path / "graph.kuzu"
    build_kuzu_graph(biokg_root, db)

    hits = disease_to_targets("EFO_9999999", kuzu_db_path=db, max_hops=1, min_evidence=0.5)
    assert hits == []
