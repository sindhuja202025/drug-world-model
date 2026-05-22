# drug-world-model

Backend for the de novo drug discovery platform. The deliberate bet of this repo:
**build the world model / evaluator before the generator.** Generation becomes
search through a learned scoring landscape — not the other way round.

The frontend (Micro-Frontend host) lives in
[`ravimeduri76/denovo-drug-discovery`](https://github.com/ravimeduri76/denovo-drug-discovery).

## Architecture (four parts)

1. **Protein Digital Twin** — sequence, structure, pocket, pathway, off-target priors.
2. **Latent Critic / World Model** — predicts latent consequences of a candidate
   ligand inside a protein system (binding pose, interaction fingerprint, affinity
   bucket, MD stability class, safety liabilities, synthesizability, novelty).
   v1 is a multi-task regressor; v2 is JEPA-style.
3. **Generator / Planner** — pocket-conditioned 3D molecule generator,
   steered by the critic plus retrosynthesis and docking checks.
4. **Chemist-Facing Optimizer** — produces a ranked dossier with explanations,
   gap vectors, and synthesis routes — not just a list of SMILES.

See [ARCHITECTURE.md](ARCHITECTURE.md) for the full picture and the phase plan.

## Phase 0 (this repo, today)

EGFR-only data spine. No model training yet.

```bash
make install
make data        # pulls EGFR bioactivities from ChEMBL → data/raw/egfr_chembl.parquet
make test
```

The Phase 0 success metric is **≥500 EGFR protein–ligand complexes ingested into
the unified schema with pose, affinity, ChEMBL activity, and a docking baseline**.
PDBbind and BindingDB ingestion + AutoDock Vina docking are the next contributions
(tagged `good first issue` once data is staged).

## Contributing

Read [CONTRIBUTING.md](CONTRIBUTING.md) before opening a PR. The short version:

- Branch from `main` as `feature/<scope>` or `fix/<scope>`.
- One concern per PR. Smaller is better.
- `make lint && make typecheck && make test` must pass.
- No data committed. No secrets committed.
- No conda — `uv` only.

## Layout

```
src/dwm/
  schemas/   Protein, Ligand, Complex, Assay (Pydantic v2, frozen, strict)
  targets/   Target-specific constants (start with EGFR)
  ingest/    chembl (working), pdbbind (stub), bindingdb (stub)
  io/        parquet I/O for any schema model
  cli/       `dwm` command (Typer)
tests/       unit tests; VCR cassettes for network-dependent paths
```
