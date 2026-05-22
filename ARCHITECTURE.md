# Architecture

## Principle

Build the **evaluator / world model before the generator**. The valuable asset is
a model that can predict whether a proposed molecule behaves correctly inside a
protein system. Generation becomes search through that learned landscape.

## Four parts

### 1. Protein Digital Twin
Sequence + structure (PDB / AlphaFold) + pocket geometry + pathway + disease +
known ligands + clinically important mutations.
Source data: UniProt, PDB, AlphaFold DB, OpenTargets, Reactome, STRING, ChEMBL,
BindingDB, PDBbind, LINCS.

### 2. Latent Critic / World Model
Inputs: protein-pocket embedding + partial ligand + desired property vector.
Outputs: latent predictions of pose, interaction fingerprint, affinity bucket,
docking behavior, short-MD stability, safety liabilities, synthesizability class,
novelty / IP distance.

- **v1**: classical multi-task regressor (gradient-boosted + MPNN heads). This
  unblocks the generator loop while the data spine matures.
- **v2**: JEPA-style latent predictor with masked-fragment / masked-pocket /
  masked-assay objectives. Open research bet — not gating the MVP.

### 3. Generator / Planner
Start with existing pocket-conditioned structure-based generators:
Pocket2Mol, TargetDiff, DiffSBDD. Wrap with a multi-objective steering signal
provided by the critic. Hard fails (synthesizability, obvious toxicity, novelty)
reject candidates outright; soft signals (docking, MD surrogate) reorder them.

### 4. Chemist-Facing Optimizer
Output is a ranked dossier per candidate:
- "Likely binds because of these residues."
- "Likely fails because of hERG / CYP / solubility."
- "Edit this substructure to improve X while preserving Y."
- "Plausible synthesis route via these building blocks."
- "Patent-distance summary."

Plus a **gap vector** — the difference between an idealized "right answer" latent
for this target and the actual candidate — to direct chemist edits.

## Phase plan

### Phase 0 — Data spine (current)
- Unified Pydantic schemas: Protein, Ligand, Complex, Assay.
- EGFR-only ingestion from ChEMBL (working), PDBbind (stub), BindingDB (stub).
- AutoDock Vina re-dock baseline (next).
- Local parquet first; GCS once the GCP project lands.
- **Anti-goals**: no models, no generator, no MD, no ADMET prediction, no patent
  corpus, no other targets.
- **Success metric**: ≥500 EGFR complexes with pose, affinity, activity, docking
  score, reproducible via `make data`.

### Phase 1 — v1 critic
Multi-task regressor over the schema. Predicts pIC50, docking pose RMSD class,
synthesizability bucket, basic ADMET (hERG, CYP3A4, solubility) from
(protein-pocket features, ligand graph) pairs. **Anti-goals**: not yet JEPA, not
yet pose-aware beyond docking-score input.

### Phase 2 — Generator integration
Wrap one structure-conditioned generator (start with DiffSBDD or Pocket2Mol).
Apply the Phase 1 critic as a re-ranker over generated batches. Add a
retrosynthesis filter (AiZynthFinder or equivalent).

### Phase 3 — JEPA critic (v2)
Pocket + ligand-fragment latent predictor with masked-region training. Replace
or complement Phase 1 critic.

### Phase 4 — Dossier / gap-vector UX
Bridges into the MFE frontend in `denovo-drug-discovery`.

## Decisions worth recording

- **Single target family for the MVP.** Kinases, starting with EGFR. Data density
  is highest; mutations (L858R, T790M, C797S) give clean test cases.
- **Critic-first.** Generators without good evaluators produce molecules nobody
  trusts.
- **Two-repo split.** Frontend MFE in `denovo-drug-discovery`; Python backend
  here. They communicate via a thin API layer (later).
- **No conda.** uv + Python 3.12 only.
- **Wet-lab in scope eventually.** Dossier output should be wet-lab-ready, but
  no LIMS in the MVP.

## Open questions

- Which docking engine for Phase 0 — AutoDock Vina (fast, classical) or Gnina
  (CNN-based scoring, slower)? Start with Vina, add Gnina as an optional scorer.
- How to track patent distance — SureChEMBL is the obvious starting point.
- Where to host trained checkpoints — GCS for now; consider a model registry
  once we have multiple critic versions in flight.
