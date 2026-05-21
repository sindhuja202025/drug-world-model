"""Protein staging — STUB.

Materializes the canonical per-protein object tree on GCS for a given UniProt
accession. The output is the input for embedding generation and downstream
protein-digital-twin work.

Sources, in order:
    - AlphaFold DB API (https://alphafold.ebi.ac.uk/api/prediction/{uniprot}) →
      structure/alphafold/AF-{uid}-F1.pdb
    - RCSB PDB (per-PDB-id, from Protein.canonical_pdb_ids or AlphaFold response) →
      structure/pdb/{pdb}.cif
    - UniProt REST (https://rest.uniprot.org/uniprotkb/{uid}.json) →
      annotations/uniprot.json
    - Biopython ProtParam over the sequence → properties/physchem.parquet
    - STRING TSV slice for this UniProt (filtered from biokg/) →
      interactions/string.parquet
    - ChEMBL drug-target slice (filtered from data/raw/egfr_chembl.parquet for
      now; later from the per-target ingestion) → interactions/chembl.parquet

Hand-off for first contribution (see docs/PHASE_0_5_PLAN.md):

    1. Add `google-cloud-storage` to runtime dependencies. Verify ADC works
       (`gcloud auth application-default login`).

    2. Implement `stage_protein(uniprot_id: str, *, overwrite: bool = False,
       sources: set[str] | None = None) -> StageReport`:
       - Resolve the protein (UniProt fetch first; cache locally before upload).
       - Download each source artifact.
       - Upload to the keys defined by `dwm.store.protein_layout`.
       - Skip already-uploaded blobs unless `overwrite=True`.
       - Return a `StageReport` with per-source success/skip/fail status and
         object URIs.

    3. Add CLI: `dwm protein stage P00533` and `dwm protein stage --uniprot-list
       targets.txt` (line-delimited UniProt IDs).

    4. Use the google-cloud-storage SDK, not gsutil — interns learn the SDK
       pattern, and it's how the real pipeline will work.

    5. Smoke-test target: `dwm protein stage P00533` should populate at least
       AlphaFold structure + UniProt annotations + 1+ PDB structure. Verify with
       `gcloud storage ls gs://dwm-data/proteins/P00533/`.

See: github.com/ravimeduri76/drug-world-model/issues — "[help wanted] Protein staging CLI".
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class StagedArtifact:
    source: str
    object_key: str
    gs_uri: str
    status: str
    bytes_uploaded: int = 0


@dataclass(frozen=True)
class StageReport:
    uniprot_id: str
    artifacts: tuple[StagedArtifact, ...] = ()
    errors: tuple[str, ...] = ()


def stage_protein(
    uniprot_id: str,
    *,
    overwrite: bool = False,
    sources: set[str] | None = None,
) -> StageReport:
    raise NotImplementedError("see module docstring for hand-off")
