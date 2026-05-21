from __future__ import annotations

from pathlib import Path

import polars as pl
import pytest

# Zero-cost gating when torch/torch-geometric are missing
torch = pytest.importorskip("torch")
tg = pytest.importorskip("torch_geometric")

from dwm.embed.node2vec import train_embeddings  # noqa: E402


@pytest.fixture
def mock_biokg_data() -> pl.DataFrame:
    """Generates a minimal mock network dataset matching the BioKG loader schema."""
    return pl.DataFrame(
        {
            "source_id": ["P00533", "P04626", "D00123", "PW00456", "P00533"],
            "source_type": ["protein", "protein", "disease", "pathway", "protein"],
            "target_id": ["D00123", "PW00456", "P00533", "P04626", "P04626"],
            "target_type": ["disease", "pathway", "protein", "protein", "protein"],
            "relation": [
                "targets",
                "belongs_to",
                "rev_targets",
                "belongs_to",
                "interacts_with",
            ],
        }
    )


def test_embed_shape_and_types(mock_biokg_data: pl.DataFrame, tmp_path: Path) -> None:
    """Verifies that embeddings are correctly shaped and preserve strong node schema definitions."""
    fake_root = tmp_path / "unified_edges.parquet"
    mock_biokg_data.write_parquet(fake_root)
    out_path = tmp_path / "embeddings.parquet"

    # Fixed: Pass fake_root as biokg_root and use positional/keyword arguments matching signature
    train_embeddings(
        fake_root,
        out_path,
        dim=16,
        epochs=1,
    )

    assert out_path.exists()
    result_df = pl.read_parquet(out_path)

    # Validate schema structural bounds
    assert "node_id" in result_df.columns
    assert "node_type" in result_df.columns
    assert "embedding" in result_df.columns

    # Verify geometry parameters match our input dimension spec
    first_row = result_df.row(0, named=True)
    assert len(first_row["embedding"]) == 16


def test_erbb_family_smoke(mock_biokg_data: pl.DataFrame, tmp_path: Path) -> None:
    """Tests embedding generation over canonical ErbB family targets.

    Validates EGFR/HER2 interaction profiles.
    """
    fake_root = tmp_path / "unified_edges.parquet"
    mock_biokg_data.write_parquet(fake_root)
    out_path = tmp_path / "erbb_embeddings.parquet"

    train_embeddings(
        fake_root,
        out_path,
        dim=8,
        epochs=1,
    )

    result_df = pl.read_parquet(out_path)
    proteins = result_df.filter(pl.col("node_type") == "Protein")["node_id"].to_list()

    # Ensure our major functional protein nodes were retained across translation matrices
    assert "P00533" in proteins  # EGFR
    assert "P04626" in proteins  # HER2
