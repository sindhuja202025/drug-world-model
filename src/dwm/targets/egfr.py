from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class TargetSpec:
    name: str
    uniprot_id: str
    chembl_id: str
    organism_taxid: int
    canonical_pdb_ids: tuple[str, ...]
    pocket_residues: tuple[int, ...]
    clinically_important_mutations: tuple[str, ...]


EGFR = TargetSpec(
    name="EGFR",
    uniprot_id="P00533",
    chembl_id="CHEMBL203",
    organism_taxid=9606,
    canonical_pdb_ids=("1xkk", "3ug2", "4rj8", "5cap", "5caq", "5cas", "5cau", "5c8n", "5hcy"),
    pocket_residues=(
        718,
        719,
        720,
        721,
        722,
        723,
        743,
        745,
        766,
        767,
        768,
        769,
        776,
        777,
        778,
        790,
        791,
        792,
        793,
        794,
        797,
        800,
        855,
        856,
        858,
    ),
    clinically_important_mutations=("L858R", "T790M", "C797S", "del19", "G719S"),
)
