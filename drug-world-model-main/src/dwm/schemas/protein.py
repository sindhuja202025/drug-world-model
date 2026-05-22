from __future__ import annotations

from pydantic import BaseModel, ConfigDict, Field, field_validator


class Protein(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    uniprot_id: str = Field(
        pattern=r"^[A-NR-Z0-9][0-9][A-Z0-9]{3}[0-9]$|^[OPQ][0-9][A-Z0-9]{3}[0-9]$"
    )
    name: str
    sequence: str
    organism_taxid: int = 9606

    structure_source: str | None = None
    structure_id: str | None = None
    pocket_residues: tuple[int, ...] = ()

    pathway_ids: tuple[str, ...] = ()
    disease_efo_ids: tuple[str, ...] = ()
    known_ligand_chembl_ids: tuple[str, ...] = ()

    @field_validator("sequence")
    @classmethod
    def _validate_sequence(cls, v: str) -> str:
        allowed = set("ACDEFGHIKLMNPQRSTVWYX")
        bad = set(v.upper()) - allowed
        if bad:
            raise ValueError(f"non-standard residues: {sorted(bad)}")
        return v.upper()

    @field_validator("structure_source")
    @classmethod
    def _validate_source(cls, v: str | None) -> str | None:
        if v is None:
            return None
        allowed = {"PDB", "AlphaFold", "predicted", "homology"}
        if v not in allowed:
            raise ValueError(f"structure_source must be one of {allowed}")
        return v
