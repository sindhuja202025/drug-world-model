"""BindingDB ingestion — STUB.

BindingDB publishes per-target TSV dumps at https://www.bindingdb.org/. The
EGFR-filtered dump is the smallest useful slice.

Hand-off for first contribution:
    1. Pull "BindingDB_All_2025mX.tsv" (latest monthly) OR a UniProt-filtered subset.
    2. Place under data/raw/bindingdb/.
    3. Parse rows where "UniProt (SwissProt) Primary ID of Target Chain" == P00533.
    4. Map to the Assay schema: IC50, Ki, Kd, EC50 columns are present in nM. Use the
       same _to_p_value helper as chembl.py for p_value calculation.
    5. Deduplicate against ChEMBL by (ligand_smiles, target_uniprot_id, standard_type).

See: github.com/ravimeduri76/drug-world-model/issues — "[good first issue] BindingDB parser".
"""

from __future__ import annotations

from pathlib import Path

from dwm.schemas import Assay


def parse_tsv(tsv_path: Path, target_uniprot_id: str) -> list[Assay]:
    raise NotImplementedError("see module docstring for hand-off")
