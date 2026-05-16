from __future__ import annotations

from pydantic import BaseModel, ConfigDict, Field


class Assay(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    source: str
    source_assay_id: str | None = None

    target_uniprot_id: str | None = None
    target_chembl_id: str | None = None
    ligand_chembl_id: str | None = None
    ligand_smiles: str | None = None

    standard_type: str | None = None
    standard_value: float | None = None
    standard_units: str | None = None
    standard_relation: str | None = None

    p_value: float | None = Field(
        default=None, description="negative log10 of molar standard_value when type is IC50/Ki/Kd"
    )
    assay_type: str | None = None
    confidence_score: int | None = None
    document_id: str | None = None
