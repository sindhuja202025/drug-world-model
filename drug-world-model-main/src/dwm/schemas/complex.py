from __future__ import annotations

from pydantic import BaseModel, ConfigDict


class Complex(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    pdb_id: str | None = None
    protein_uniprot_id: str
    ligand_smiles: str
    ligand_chembl_id: str | None = None

    pose_source: str | None = None
    pose_rmsd_to_native: float | None = None
    docking_score: float | None = None

    interaction_fingerprint: tuple[int, ...] | None = None

    affinity_type: str | None = None
    affinity_value: float | None = None
    affinity_units: str | None = None

    md_stable: bool | None = None
    md_rmsd_mean: float | None = None

    assay_ids: tuple[str, ...] = ()
