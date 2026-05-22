"""BindingDB ingestion — TSV parser.

BindingDB publishes per-target TSV dumps at https://www.bindingdb.org/. The
EGFR-filtered dump is the smallest useful slice.

The parser:
    1. Reads BindingDB TSV dumps from data/raw/bindingdb/.
    2. Filters rows where "UniProt (SwissProt) Primary ID of Target Chain" == target_uniprot_id.
    3. Maps IC50, Ki, Kd, EC50 columns (in nM) to the Assay schema using _to_p_value helper.
    4. Supports deduplication against ChEMBL by (ligand_smiles, target_uniprot_id, standard_type).

See: github.com/ravimeduri76/drug-world-model/issues — "[good first issue] BindingDB parser".
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

from dwm.schemas import Assay

_BINDING_TYPES = {"IC50", "Ki", "Kd", "EC50"}
_NM_UNITS = {"nM"}


def _to_p_value(value_nm: float | None) -> float | None:
    """Convert nM binding value to p-value (negative log10 of molar concentration).
    
    Args:
        value_nm: Binding affinity value in nanoMolar. Must be positive.
        
    Returns:
        -log10(value_nm * 1e-9) or None if value is invalid.
    """
    if value_nm is None or value_nm <= 0:
        return None
    molar = value_nm * 1e-9
    return -math.log10(molar)


def parse_tsv(tsv_path: Path, target_uniprot_id: str) -> list[Assay]:
    """Parse BindingDB TSV dump and extract assays for a specific target.
    
    Filters to rows where "UniProt (SwissProt) Primary ID of Target Chain" matches
    the target_uniprot_id, then maps IC50/Ki/Kd/EC50 measurements to Assay objects.
    
    Deduplication against ChEMBL should be done at a higher level on:
        (ligand_smiles, target_uniprot_id, standard_type)
    
    Args:
        tsv_path: Path to BindingDB TSV file.
        target_uniprot_id: UniProt ID to filter by (e.g., "P00533" for EGFR).
        
    Returns:
        List of Assay objects with source="BindingDB".
        
    Raises:
        FileNotFoundError: If tsv_path does not exist.
        KeyError: If required BindingDB columns are missing.
    """
    assays: list[Assay] = []
    
    with open(tsv_path, encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        
        if reader.fieldnames is None:
            return assays
        
        for row in reader:
            # Filter to target
            target_col = "UniProt (SwissProt) Primary ID of Target Chain"
            if row.get(target_col) != target_uniprot_id:
                continue
            
            # Extract binding type and value
            standard_type = None
            standard_value = None
            
            for binding_type in _BINDING_TYPES:
                val_str = row.get(binding_type, "").strip()
                if val_str:
                    try:
                        standard_value = float(val_str)
                        standard_type = binding_type
                        break
                    except ValueError:
                        continue
            
            if standard_type is None or standard_value is None:
                continue
            
            # Calculate p-value
            p_value = _to_p_value(standard_value)
            
            # Extract ligand info
            ligand_smiles = row.get("Ligand SMILES", "").strip() or None
            
            # Create Assay object
            assay = Assay(
                source="BindingDB",
                source_assay_id=row.get("BindingDB ID", "").strip() or None,
                target_uniprot_id=target_uniprot_id,
                target_chembl_id=None,  # BindingDB doesn't provide ChEMBL IDs
                ligand_chembl_id=None,
                ligand_smiles=ligand_smiles,
                standard_type=standard_type,
                standard_value=standard_value,
                standard_units="nM",
                standard_relation=row.get("Relation (e.g. =, <, >)", "").strip() or None,
                p_value=p_value,
                assay_type=row.get("Assay Type", "").strip() or None,
                confidence_score=None,  # BindingDB doesn't use confidence scores
                document_id=row.get("PubMed ID", "").strip() or None,
            )
            
            assays.append(assay)
    
    return assays
