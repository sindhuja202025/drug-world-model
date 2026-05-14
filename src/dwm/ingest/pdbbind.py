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

from dwm.schemas import Complex


def parse_index_file(index_path: Path) -> list[dict[str, str]]:
    raise NotImplementedError("see module docstring for hand-off")


def build_complexes_from_refined_set(root: Path, target_uniprot_id: str) -> list[Complex]:
    raise NotImplementedError("see module docstring for hand-off")
