"""Canonical per-protein object-store layout.

Single GCS bucket, per-protein object prefixes. Twenty thousand human proteins
is well under any per-bucket scaling limit; bucket-per-protein would hit GCS's
hard cap of ~1000 buckets per project and require globally-unique names.

Layout:
    gs://{BUCKET}/{PROTEINS_PREFIX}/{uniprot_id}/
        structure/
            alphafold/AF-{uniprot_id}-F1.pdb
            pdb/{pdb_id_lower}.cif
        properties/
            {name}                  e.g. physchem.parquet, domains.parquet
        interactions/
            {source}.parquet        source ∈ {string, chembl, biogrid, intact}
        annotations/
            {source}.json           e.g. uniprot.json

All helpers return *object keys* (paths relative to the bucket). Use `gs_url()`
to prepend the `gs://{BUCKET}/` scheme when you need a URI for fsspec / gsutil.
For the google-cloud-storage SDK, pass the key directly to `bucket.blob(key)`.
"""

from __future__ import annotations

import re

BUCKET = "dwm-data"
PROTEINS_PREFIX = "proteins"

_UNIPROT_PATTERN = re.compile(r"^[A-NR-Z0-9][0-9][A-Z0-9]{3}[0-9]$|^[OPQ][0-9][A-Z0-9]{3}[0-9]$")
_PDB_PATTERN = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
_INTERACTION_SOURCES = frozenset({"string", "chembl", "biogrid", "intact"})


def _validate_uniprot(uniprot_id: str) -> str:
    if not _UNIPROT_PATTERN.match(uniprot_id):
        raise ValueError(f"invalid UniProt accession: {uniprot_id!r}")
    return uniprot_id


def protein_root(uniprot_id: str) -> str:
    return f"{PROTEINS_PREFIX}/{_validate_uniprot(uniprot_id)}"


def alphafold_structure_key(uniprot_id: str) -> str:
    uid = _validate_uniprot(uniprot_id)
    return f"{protein_root(uid)}/structure/alphafold/AF-{uid}-F1.pdb"


def pdb_structure_key(uniprot_id: str, pdb_id: str) -> str:
    if not _PDB_PATTERN.match(pdb_id):
        raise ValueError(f"invalid PDB id: {pdb_id!r}")
    return f"{protein_root(uniprot_id)}/structure/pdb/{pdb_id.lower()}.cif"


def properties_key(uniprot_id: str, name: str = "physchem.parquet") -> str:
    if not name or "/" in name:
        raise ValueError(f"properties filename must be a basename: {name!r}")
    return f"{protein_root(uniprot_id)}/properties/{name}"


def interactions_key(uniprot_id: str, source: str) -> str:
    s = source.lower()
    if s not in _INTERACTION_SOURCES:
        raise ValueError(
            f"unknown interactions source {source!r}; "
            f"expected one of {sorted(_INTERACTION_SOURCES)}"
        )
    return f"{protein_root(uniprot_id)}/interactions/{s}.parquet"


def annotations_key(uniprot_id: str, source: str = "uniprot") -> str:
    return f"{protein_root(uniprot_id)}/annotations/{source.lower()}.json"


def gs_url(key: str) -> str:
    return f"gs://{BUCKET}/{key}"
