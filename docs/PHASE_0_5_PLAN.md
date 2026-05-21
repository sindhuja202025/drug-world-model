# Phase 0.5 plan — BioKG, graph embeddings, per-protein object store

Three intern tracks running in parallel. Each maps to one issue, each owns one
new module tree, each ships one new CLI subcommand. The point of this phase is
to close the data-spine → Protein-Digital-Twin gap *before* we start training
the v1 critic.

This phase is gated by PR #1 (Phase 0 scaffold) landing. Don't merge the issues
under this phase until the scaffold is in `main`.

## Why this phase exists

The Phase 0 scaffold gives us per-target ChEMBL bioactivities and a place to
put PDBbind / BindingDB once those land. That's enough to *score* candidate
ligands against a target. It is **not** enough to:

- Pick which targets matter for a given disease (need disease ↔ target).
- Find proteins semantically near a known one (need graph embeddings).
- Materialize the per-protein "everything about this protein" view that the
  Protein Digital Twin will read from (need per-protein object layout).

Phase 0.5 fixes all three. Phase 1 (the v1 critic) then has a real input
surface to model.

## Track A — BioKG loader and query

Module tree (already stubbed): `src/dwm/biokg/{loader,query}.py`.
CLI: `dwm biokg load --source {opentargets|string|reactome}` and `dwm biokg query "..."`.
Backends: DuckDB over the parquet snapshots (SQL); Kuzu materialized graph (Cypher).

Three sources, in priority order:

1. **OpenTargets Platform** — monthly parquet dumps. Provides the
   `associationByOverallDirect` table (disease ↔ target with evidence scores).
   This is the unblock for the headline use case "give me the targets in lung
   adenocarcinoma."
2. **STRING** — TSV; protein ↔ protein interactions with confidence scores.
3. **Reactome** — TSV; pathway memberships.

Why local parquet and not a hosted Neo4j: interns can run everything offline,
the DuckDB + Kuzu stack avoids ops burden, and the parquet is the natural input
for the embeddings track.

Issue: #6.

## Track B — Graph embeddings (semantic BFS)

Module tree (already stubbed): `src/dwm/embed/node2vec.py`.
CLI: `dwm embed train` and `dwm embed nearest <uniprot_id>`.
Algorithm: **metapath2vec** over the heterogeneous BioKG, with Node2Vec as a
fallback for the protein-only homogeneous case.

The user-facing payoff is replacing strict BFS hops with cosine-similarity
queries: "show me proteins semantically near EGFR" returns other ErbB-family
kinases and lung-cancer-associated genes — not just the literal one-hop
neighbors in the graph.

GraphRAG over text is **deferred**: it shines when there's a paper corpus to
extract entities from, which we don't have yet. We'll revisit once a corpus is
in place.

Issue: #7.

## Track C — Per-protein object store on GCS

Module tree (already partially real): `src/dwm/store/{protein_layout,protein_stage}.py`.
CLI: `dwm protein stage <uniprot_id>`.
GCS layout: **single bucket** `gs://dwm-data`, **per-protein object prefixes**.

The layout helpers in `protein_layout.py` are already implemented and unit-tested
in this PR — they are the canonical truth for the key structure. The staging
CLI (`protein_stage.py`) is the stub the intern picks up.

Sources, in order:

- AlphaFold DB API → `structure/alphafold/AF-<uid>-F1.pdb`
- RCSB PDB → `structure/pdb/<pdb_id>.cif`
- UniProt REST → `annotations/uniprot.json`
- Biopython ProtParam (over the sequence) → `properties/physchem.parquet`
- STRING slice (filtered for this UniProt) → `interactions/string.parquet`
- ChEMBL slice (filtered for this UniProt) → `interactions/chembl.parquet`

Why this matters for Phase 1: when we go to compute a protein embedding for the
digital twin, every signal lives at a known, predictable key under
`gs://dwm-data/proteins/<UniProt>/`. No bespoke path logic per protein. No
"where did we put the AlphaFold model for P00533 again."

Issue: #8.

## How the three tracks interact

```
                         OpenTargets, STRING, Reactome
                                    │
                          [Track A] biokg loader
                                    │
                              parquet snapshots
                              │              │
            ┌─────────────────┘              └──────────────────┐
   [Track A] biokg query                       [Track B] embeddings
   (DuckDB / Kuzu)                             (metapath2vec)
            │                                              │
            └──────────────────┐               ┌───────────┘
                               ▼               ▼
                  [Track C] protein staging CLI
                  pulls per-protein slices →
                  uploads to gs://dwm-data/proteins/<UniProt>/...
                               │
                               ▼
                  Phase 1 critic reads from here
```

Tracks A and B can be developed in parallel. Track C consumes Track A's STRING
slice and the existing ChEMBL ingestion — Track C can scaffold against fixtures
while Track A is in flight, then wire to real data once Track A merges.

## What's in this PR (PR #2 — Phase 0.5 plan and stubs)

- `docs/PHASE_0_5_PLAN.md` (this file).
- `ARCHITECTURE.md` updated — Phase 0.5 inserted between Phase 0 and Phase 1.
- `src/dwm/biokg/{loader,query}.py` — stubs with hand-off docstrings.
- `src/dwm/embed/node2vec.py` — stub with hand-off docstring.
- `src/dwm/store/protein_layout.py` — **real** module with unit tests; the
  canonical truth for the per-protein key structure.
- `src/dwm/store/protein_stage.py` — stub with hand-off docstring.
- `src/dwm/cli/main.py` — three new subcommand stubs (`biokg`, `embed`,
  `protein`) that print a hand-off message and exit 2 until an intern claims
  the corresponding issue.
- `tests/test_protein_layout.py` — 13 unit tests for the layout helpers.

## Anti-goals for Phase 0.5

- No model training. The embeddings track ships an inference path, not a
  trained critic.
- No LLM in the hot path. GraphRAG is deferred.
- No new bucket per protein. Single bucket, per-protein prefixes.
- No alternative targets — keep EGFR as the canary while we build the
  infrastructure.
