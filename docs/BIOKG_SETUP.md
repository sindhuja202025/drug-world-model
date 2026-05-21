# BioKG setup

The BioKG layer pulls disease–target–pathway data from three public sources,
normalizes them into parquet under `data/raw/biokg/`, then materializes a Kuzu
property graph at `data/processed/biokg.kuzu` for Cypher queries.

## Sources and snapshot policy

| Source | Snapshot pin | Auto-download? | Approximate size |
|---|---|---|---|
| OpenTargets associations / targets / diseases | `25.06` (in `loader.OPENTARGETS_SNAPSHOT`) | No — multi-GB | ~3–5 GB per release |
| STRING PPI (human) v12.0 | `v12.0` (in `loader.STRING_VERSION`) | Yes | ~150 MB gzipped |
| Reactome `UniProt2Reactome_All_Levels.txt` | `current` (rolling) | Yes | ~20 MB |

Each loader writes a sibling `*.snapshot` marker. Re-running with the same
snapshot is a fast no-op.

## OpenTargets — manual download

OpenTargets parquet shards are too large to auto-download in a typical dev loop.
Pick one of the published release directories and grab three sub-directories:

```bash
RELEASE=25.06
DEST=data/raw/opentargets/${RELEASE}
mkdir -p ${DEST}

# Three parquet directories we need
for d in associationByOverallDirect targets diseases; do
    wget -r -nH --cut-dirs=7 \
        -P ${DEST} \
        "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/${RELEASE}/output/etl/parquet/${d}/"
done
```

Then load:

```bash
uv run dwm biokg load --source opentargets --opentargets-dir ${DEST} --out data/raw/biokg
```

## STRING and Reactome — one-shot

```bash
uv run dwm biokg load --source string   --out data/raw/biokg
uv run dwm biokg load --source reactome --out data/raw/biokg
```

Both auto-download to `data/raw/biokg/.cache/` on first run.

## Build the Kuzu graph

```bash
uv run dwm biokg build --biokg-root data/raw/biokg --kuzu-db data/processed/biokg.kuzu
```

## Query

```bash
# Direct disease → target lookup (1 hop)
uv run dwm biokg query disease-to-targets EFO_0003060

# Include one-hop PPI expansion (decayed scores)
uv run dwm biokg query disease-to-targets EFO_0003060 --max-hops 2

# Tighten the evidence cutoff
uv run dwm biokg query disease-to-targets EFO_0003060 --min-evidence 0.7 --limit 20
```

Smoke check: `EFO_0003060` (lung adenocarcinoma) returns `P00533` (EGFR) in the
top hits when OpenTargets associations are loaded. See `tests/test_biokg_query.py`
for the unit-level version of this check (uses a fixture graph; no network).

## Disk layout

```
data/raw/biokg/
  opentargets_associations.parquet     (+ .snapshot marker)
  opentargets_targets.parquet
  opentargets_diseases.parquet
  string_ppi.parquet
  reactome_pathways.parquet
  .cache/                              (downloaded raw files; safe to delete)
data/processed/
  biokg.kuzu/                          (Kuzu database directory)
```

Everything under `data/` is gitignored.
