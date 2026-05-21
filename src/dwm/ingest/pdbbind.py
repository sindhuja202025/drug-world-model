"""PDBbind ingestion — refined-set parser.

Downloads are not automated (PDBbind requires academic registration).
See docs/PDBBIND_SETUP.md for the manual download flow.

Expected on-disk layout after extraction::

    data/raw/pdbbind/refined-set/
        index/
            INDEX_general_PL_data.2020   ← affinity labels
        <pdb_id>/
            <pdb_id>_protein.pdb
            <pdb_id>_ligand.mol2
            <pdb_id>_pocket.pdb

Index file format (space-separated, lines starting with '#' are comments)::

    pdb_id  resolution  release_year  -logKd/Ki  affinity_string  //  ref  (ligand)
    2ity    3.42        2007          7.27        Kd=53.5nM        //  ...

affinity_string is parsed into binding_type / value / units, e.g.
    "Ki=400mM"   → binding_type="Ki",   value=400.0, units="mM"
    "Kd=53.5nM"  → binding_type="Kd",  value=53.5,  units="nM"
    "IC50=6.9nM" → binding_type="IC50", value=6.9,   units="nM"
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Final

from rdkit import Chem
from rdkit.Chem import AllChem  # noqa: F401 — side-effect: registers mol2 parser

from dwm.schemas import Complex

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

MIN_INDEX_FIELDS: Final = 5
PDBBIND_VERSION: Final = "2020"
INDEX_FILENAME: Final = f"INDEX_general_PL_data.{PDBBIND_VERSION}"

# Regex to parse affinity string like "Ki=400mM", "Kd=53.5nM", "IC50=6.9nM"
_AFFINITY_RE: Final = re.compile(
    r"(?P<binding_type>Ki|Kd|IC50|Km|Ka)"
    r"[=~<>]+"
    r"(?P<value>[0-9]+(?:\.[0-9]+)?)"
    r"(?P<units>[a-zA-Z]+)"
)


def parse_index_file(index_path: Path) -> list[dict[str, str]]:
    """Parse ``INDEX_general_PL_data.<version>`` into a list of dicts.

    Each dict has keys:
        pdb_id, resolution, release_year, neg_log_affinity,
        affinity_string, binding_type, value, units

    Lines starting with ``#`` are skipped.

    Args:
        index_path: Path to the PDBbind index file.

    Returns:
        List of parsed records (one per complex).
    """
    records: list[dict[str, str]] = []

    with index_path.open() as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue

            # split on whitespace, take first 5 tokens
            # format: pdb_id  resolution  release_year  -logKd/Ki  affinity_string  // ...
            parts = line.split()
            if len(parts) < MIN_INDEX_FIELDS:
                continue

            pdb_id = parts[0].lower()
            resolution = parts[1]
            release_year = parts[2]
            neg_log_affinity = parts[3]
            affinity_string = parts[4]

            # parse binding_type / value / units from affinity_string
            m = _AFFINITY_RE.match(affinity_string)
            if m:
                binding_type = m.group("binding_type")
                value = m.group("value")
                units = m.group("units")
            else:
                binding_type = ""
                value = ""
                units = ""

            records.append(
                {
                    "pdb_id": pdb_id,
                    "resolution": resolution,
                    "release_year": release_year,
                    "neg_log_affinity": neg_log_affinity,
                    "affinity_string": affinity_string,
                    "binding_type": binding_type,
                    "value": value,
                    "units": units,
                }
            )

    return records


# ---------------------------------------------------------------------------
# MOL2 → SMILES helper
# ---------------------------------------------------------------------------


def _mol2_to_smiles(mol2_path: Path) -> str | None:
    """Read a ``.mol2`` file and return canonical SMILES, or None on failure."""
    mol = Chem.MolFromMol2File(str(mol2_path), removeHs=True, sanitize=True)
    if mol is None:
        return None
    smiles: str = Chem.MolToSmiles(mol, canonical=True)
    return smiles


def build_complexes_from_refined_set(
    root: Path,
    target_uniprot_id: str,
    *,
    pdb_ids: tuple[str, ...] | None = None,
    index_path: Path | None = None,
) -> list[Complex]:
    """Build ``Complex`` records for a target from the PDBbind refined set.

    Filters to PDB IDs supplied via ``pdb_ids`` (canonical list from
    ``dwm.targets``) or falls back to scanning all subdirectories.

    Args:
        root:              Root of the extracted refined-set, e.g.
                           ``data/raw/pdbbind/refined-set``.
        target_uniprot_id: UniProt accession of the target (e.g. "P00533").
        pdb_ids:           Optional allowlist of PDB IDs to process. If None,
                           all subdirectories under ``root`` are scanned.
        index_path:        Path to the index file. Defaults to
                           ``root/index/INDEX_general_PL_data.2020``.

    Returns:
        List of ``Complex`` objects with pose and affinity data populated.
    """
    if index_path is None:
        index_path = root / "index" / INDEX_FILENAME

    if not index_path.exists():
        raise FileNotFoundError(
            f"PDBbind index not found at {index_path}. "
            "See docs/PDBBIND_SETUP.md for the download flow."
        )

    # build lookup: pdb_id → affinity record
    index_records = parse_index_file(index_path)
    affinity_map: dict[str, dict[str, str]] = {r["pdb_id"]: r for r in index_records}

    # determine which PDB IDs to process
    if pdb_ids is not None:
        candidates = [p.lower() for p in pdb_ids]
    else:
        candidates = [p.name.lower() for p in root.iterdir() if p.is_dir()]

    complexes: list[Complex] = []

    for pdb_id in candidates:
        complex_dir = root / pdb_id
        if not complex_dir.is_dir():
            continue

        mol2_path = complex_dir / f"{pdb_id}_ligand.mol2"
        if not mol2_path.exists():
            continue

        smiles = _mol2_to_smiles(mol2_path)
        if smiles is None:
            continue

        # affinity from index
        record = affinity_map.get(pdb_id, {})
        affinity_type = record.get("binding_type") or None
        affinity_value_str = record.get("value", "")
        affinity_value: float | None = float(affinity_value_str) if affinity_value_str else None
        affinity_units = record.get("units") or None

        complexes.append(
            Complex(
                pdb_id=pdb_id,
                protein_uniprot_id=target_uniprot_id,
                ligand_smiles=smiles,
                pose_source="PDBbind",
                affinity_type=affinity_type,
                affinity_value=affinity_value,
                affinity_units=affinity_units,
            )
        )

    return complexes
