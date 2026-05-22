# Contributing

Welcome — especially if this is your first contribution.

## Setup

```bash
gh repo clone ravimeduri76/drug-world-model
cd drug-world-model
make install
make test
```

Requires Python 3.12+ and [uv](https://github.com/astral-sh/uv) (`brew install uv`).
Do **not** use conda for this repo.

## Branching

- Branch from `main`: `feature/<scope>` or `fix/<scope>`.
- One concern per branch. Smaller PRs get merged faster.
- Keep the branch up to date by rebasing on `main`, not merging.

## Workflow

1. Pick an open issue labeled `good first issue` or `help wanted`.
2. Comment on the issue saying you're picking it up.
3. Open a draft PR early — even one commit is fine — so reviewers see direction.
4. Mark ready for review when `make lint && make typecheck && make test` pass.

## Recording and Refreshing VCR Cassettes

Tests that call external APIs (like ChEMBL) use VCR cassettes to record and replay HTTP interactions. This lets CI run offline.

### To record a new cassette:

1. Add your test with `with vcr.use_cassette("my_cassette_name.yaml"):` (see `tests/test_ingest_chembl_live.py` for an example).
2. Run `uv run pytest tests/your_test.py -v` with network access. VCR will record the HTTP interaction to `tests/cassettes/my_cassette_name.yaml`.
3. Commit the cassette file.

### To refresh an existing cassette:

Delete the cassette file from `tests/cassettes/` and re-run the test with network access.

**Note:** Keep cassettes under 200 KB. If a cassette is too large, reduce the data (e.g., fewer pages or records) or configure VCR to filter headers (see `tests/conftest.py`).

## What we expect in a PR

- **Every changed line traces to the issue.** No drive-by refactors.
- **No comments unless the WHY is non-obvious.** Code first.
- **No new top-level dependency without discussion.** Add it to the issue and ping a
  maintainer.
- **No data committed.** Raw / processed data lives outside the repo. The
  `.gitignore` already blocks `*.parquet`, `*.sdf`, `*.pdb`, etc.
- **Tests.** New behavior gets a test. Network-dependent paths use a VCR cassette
  so CI runs offline.
- **Types.** This codebase is `mypy --strict`. Public functions have annotations.

## Hard rules

- Never commit secrets, tokens, credentials, or `.env` files.
- Never delete or overwrite raw data files. Write new versioned outputs.
- Never run destructive git operations (force-push to `main`, `reset --hard` on
  shared branches).

## How to be a good reviewer

- Distinguish "real gap", "I misread the code", and "spec change" when commenting.
- Approve the smallest correct PR. Save the bigger asks for follow-up issues.
- Block on correctness or safety. Don't block on style — `ruff` already did.

## Where things live

See [README.md](README.md) → Layout and [ARCHITECTURE.md](ARCHITECTURE.md).

## Asking for help

Open a draft PR, link the issue, write the part you're stuck on in the PR
description. A short loop with a maintainer is better than a long solo struggle.
