"""PDBbind ingestion — STUB.

PDBbind is not a public REST API; it requires academic registration and a download
of the refined-set archive. This module owns the parser once a local archive exists.

Hand-off for first contribution:
    1. Register at http://www.pdbbind.org.cn/ and download the refined-set archive.
    2. Extract under data/raw/pdbbind/ so the tree looks like:
           data/raw/pdbbind/refined-set/<pdb_id>/{<pdb_id>_protein.pdb,
                                                  <pdb_id>_ligand.mol2,
                                                  <pdb_id>_pocket.pdb}
    3. The INDEX file under refined-set/index/INDEX_general_PL_data.<version> has
       affinity labels keyed by PDB ID. Parse it into the Assay schema.
    4. For each <pdb_id>, build a Complex record using the protein/ligand pair and
       attach affinity from the index. Filter to EGFR (UniProt P00533) for Phase 0.

See: github.com/ravimeduri76/drug-world-model/issues — "[good first issue] PDBbind parser".
"""

from __future__ import annotations

from pathlib import Path
from rdkit import Chem

from dwm.schemas import Complex


def parse_index_file(index_path: Path) -> list[dict[str, str]]:
    records = []

    with open(index_path, "r") as f:
        for line in f:
            line = line.strip()

            if not line or line.startswith("#"):
                continue

            parts = line.split()

            if len(parts) < 5:
                continue

            record = {
                "pdb_id": parts[0],
                "resolution": parts[1],
                "release_year": parts[2],
                "affinity_string": parts[3],
                "binding_type": parts[4],
            }

            records.append(record)

    return records
    

def build_complexes_from_refined_set(
    root: Path,
    target_uniprot_id: str,
):
    complexes = []

    refined_set_path = root / "refined-set"

    for pdb_dir in refined_set_path.iterdir():
        if not pdb_dir.is_dir():
            continue

        pdb_id = pdb_dir.name

        protein_file = pdb_dir / f"{pdb_id}_protein.pdb"
        ligand_file = pdb_dir / f"{pdb_id}_ligand.mol2"

        if not protein_file.exists() or not ligand_file.exists():
            continue

        mol = Chem.MolFromMol2File(str(ligand_file))

        if mol is None:
            continue

        ligand_smiles = Chem.MolToSmiles(mol)

        complex_record = {
            "pdb_id": pdb_id,
            "protein_uniprot_id": target_uniprot_id,
            "ligand_smiles": ligand_smiles,
            "protein_file": str(protein_file),
            "ligand_file": str(ligand_file),
            "pose_source": "PDBbind",
        }

        complexes.append(complex_record)

    return complexes
