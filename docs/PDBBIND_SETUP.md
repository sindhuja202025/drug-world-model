# PDBbind Setup

PDBbind requires academic registration and a manual download — the dataset
is not available via a public API or auto-download.

## Registration

1. Go to <http://www.pdbbind.org.cn/> and register a free academic account.
2. Log in and navigate to **Downloads → Refined Set**.

## Download

Download the refined-set archive (PDBbind v2020 or later):

```
PDBbind_v2020_refined.tar.gz  (~1.5 GB)
```

## Extraction

Extract under `data/raw/pdbbind/` so the tree looks like:

```
data/raw/pdbbind/refined-set/
    index/
        INDEX_general_PL_data.2020
        INDEX_refined_data.2020
        INDEX_refined_name.2020
        ...
    <pdb_id>/
        <pdb_id>_protein.pdb
        <pdb_id>_ligand.mol2
        <pdb_id>_ligand.sdf
        <pdb_id>_pocket.pdb
```

On Linux/macOS:

```bash
tar -xzf PDBbind_v2020_refined.tar.gz -C data/raw/pdbbind/
```

On Windows (PowerShell):

```powershell
tar -xzf PDBbind_v2020_refined.tar.gz -C data\raw\pdbbind\
```

## Pinned snapshot

The loader pins snapshot `2020` via the `PDBBIND_VERSION` constant in
`src/dwm/ingest/pdbbind.py`. The index filename is derived from this
constant (`INDEX_general_PL_data.2020`). To upgrade to a newer release,
bump `PDBBIND_VERSION` and re-run the ingest command.

## Ingest

Once extracted, run:

```bash
dwm ingest pdbbind \
    --root data/raw/pdbbind/refined-set \
    --target P00533 \
    --out data/raw/egfr_pdbbind.parquet
```

This will:
1. Parse the index file for affinity labels.
2. For each canonical EGFR PDB ID, read the `.mol2` ligand file and
   convert to canonical SMILES via RDKit.
3. Write a parquet of `Complex` records to `--out`.

## EGFR complexes in the refined set

The following 9 EGFR (`P00533`) complexes are present in the refined set
(v2020):

| PDB ID | Year | Affinity |
|--------|------|----------|
| 1xkk   | 2004 | Ki=3nM   |
| 3ug2   | 2012 | —        |
| 4rj8   | 2014 | —        |
| 5cap   | 2015 | —        |
| 5caq   | 2015 | —        |
| 5cas   | 2015 | —        |
| 5cau   | 2015 | —        |
| 5c8n   | 2015 | —        |
| 5hcy   | 2016 | —        |

## References

- PDBbind: <http://www.pdbbind.org.cn/>
- Stub with hand-off notes: `src/dwm/ingest/pdbbind.py`
- Schema: `src/dwm/schemas/complex.py`
