# Embedding Pipeline Environment Setup

The graph embedding pipeline trains `MetaPath2Vec` over the BioKG (loaded by issue #6) using PyTorch + PyTorch Geometric. To avoid bloating the base install, these are packaged as an optional dependency group.

## Installation

### All platforms (Python deps via uv)
```bash
uv sync --extra embed --extra dev
```

`torch>=2.5` and `torch-geometric>=2.7` ship Python wheels for macOS, Linux, and Windows — no system-level Boost / Open Babel requirements, unlike `docking`.

### Optional GPU (Linux only, recommended for large BioKGs)
PyTorch Geometric auto-detects CUDA at runtime. With an NVIDIA GPU on Linux:

```bash
uv sync --extra embed --extra dev
uv run python -c "import torch; print('cuda:', torch.cuda.is_available())"
```

On macOS and Windows without NVIDIA, `MetaPath2Vec` falls back to CPU automatically. For a BioKG of a few thousand nodes this is fine; for ≥100k nodes plan on GPU.

## Continuous Integration

CI installs the embed extra alongside dev in `.github/workflows/ci.yml`:

```yaml
- name: Install Complete Project Environment
  run: uv sync --extra docking --extra embed --extra dev
```

Tests that import torch are gated with `pytest.importorskip("torch")` so the suite is offline-safe even when the extra is absent.

## Running the pipeline

```bash
# 1. Load BioKG sources (see docs/BIOKG_SETUP.md)
uv run dwm biokg load --source opentargets --opentargets-dir <path> --out data/raw/biokg
uv run dwm biokg load --source string   --out data/raw/biokg
uv run dwm biokg load --source reactome --out data/raw/biokg

# 2. Train embeddings (CPU by default; auto-CUDA if available)
uv run dwm embed train --biokg-root data/raw/biokg --out data/processed/biokg_embeddings.parquet

# 3. Query nearest neighbors
uv run dwm embed nearest P00533 --k 20 --embeddings data/processed/biokg_embeddings.parquet
```

## Verifying the install

```bash
uv run python -c "from dwm.embed.node2vec import train_embeddings, nearest; print('ok')"
uv run dwm embed train --help
uv run pytest tests/test_embed.py -v   # tiny fixture BioKG; skips if torch missing
```

## Storage layout

For runs that produce checkpoints or large embedding parquets, write under the digital-twin GCS prefix:

```
gs://dwm-data/twin/biokg_embeddings/<run-id>/embeddings.parquet
```

Use Application Default Credentials (`gcloud auth application-default login`) — same auth pattern as the rest of the platform.
