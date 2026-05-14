from __future__ import annotations

from pydantic import BaseModel, ConfigDict, Field


class Ligand(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    smiles: str
    inchikey: str | None = Field(default=None, pattern=r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
    chembl_id: str | None = Field(default=None, pattern=r"^CHEMBL\d+$")

    mw: float | None = None
    logp: float | None = None
    hbd: int | None = None
    hba: int | None = None
    tpsa: float | None = None
    rotatable_bonds: int | None = None
    qed: float | None = None
    sa_score: float | None = None

    n_conformers: int = 0
    synthesis_routes_available: int = 0
    patent_refs: tuple[str, ...] = ()
