# PR #1 walkthrough — read alongside the diff

This document is for the joint review of PR #1 (`feat: Phase 0 data spine scaffold (EGFR)`).
It explains the **why** behind each choice in the scaffold — the things that are not obvious
from reading the code alone. Read this with the PR diff open in a second window.

If you are about to claim a `good first issue`, read this first. Most "why won't this lint pass?"
or "why does mypy complain?" questions get answered here.

## Reading order

1. [`ARCHITECTURE.md`](../ARCHITECTURE.md) — 15 min. The four parts and the phase plan.
2. `src/dwm/schemas/*.py` — the contracts that every later module depends on.
3. `src/dwm/targets/egfr.py` — the smallest concrete file. Gets your eyes calibrated to the codebase.
4. `src/dwm/ingest/chembl.py` — the only fully-working ingestion. Everything else is modeled on it.
5. `tests/test_schemas.py` and `tests/test_ingest_chembl.py` — what is actually verified.
6. `Makefile`, `pyproject.toml`, `.github/workflows/ci.yml` — the operational layer.
7. The stubs (`pdbbind.py`, `bindingdb.py`) and `CONTRIBUTING.md` last.

## 1. Schemas: `frozen=True` and `extra="forbid"` on every model

Look at `src/dwm/schemas/protein.py`:

```python
class Protein(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
```

Two settings, two distinct reasons:

- **`frozen=True`** — once a `Protein` is built, it cannot be mutated. Schemas are *values*,
  not *state*. If you find yourself wanting to mutate one, you almost certainly want to build
  a new one. The tradeoff: you cannot do `p.name = "other"` — but the test `test_models_are_frozen`
  asserts exactly that, on purpose.

- **`extra="forbid"`** — if an upstream source sends a field we have not modeled, validation
  fails. The alternative (`extra="ignore"`, the default) silently drops unknown fields. That hides
  schema drift. The first time ChEMBL renames a column, we want to find out immediately, not
  three weeks later when training fails on an empty array.

The cost: when you do want a slightly different shape, you make a new model rather than
subclassing. Names should mean one thing.

## 2. `tuple[int, ...]` instead of `list[int]` for collection fields

`src/dwm/schemas/protein.py`:

```python
pocket_residues: tuple[int, ...] = ()
```

`Protein` is frozen, but Python's `frozen` only prevents reassigning the attribute itself —
not mutating a list stored inside it. `obj.pocket_residues.append(...)` would work at runtime
on a list, even though the model is "frozen." Tuples are immutable, so this footgun is gone.

Pydantic v2 normalizes `tuple[int, ...]` declarations to a `tuple` at construction time —
you can still *pass in* a list, you just get a tuple back.

## 3. The mypy `--strict` budget

`pyproject.toml`:

```toml
[tool.mypy]
python_version = "3.12"
strict = true
```

`--strict` is opt-in maximalism: no implicit `Optional`, no untyped `def`, no untyped call,
no returning `Any` from a typed function. It catches a real class of bugs: forgotten return
types, mis-cast JSON, None-handling mistakes.

It costs: occasional `# type: ignore[...]` comments, having to annotate `Any` explicitly
where you mean it, sometimes casting for narrowing. See `src/dwm/ingest/chembl.py:23` —
`r.json()` returns `Any`, so we have to bind it to a typed local before returning:

```python
data: dict[str, Any] = r.json()
return data
```

Decision: pay this cost upfront on a small codebase. The cost gets dramatically worse the
later you turn `--strict` on, because everything you have already written has to be retrofitted.

If your PR fails mypy: read the error, fix at the source. Reaching for `# type: ignore`
should be rare and always commented with the reason.

## 4. `from __future__ import annotations` + PEP 695 generics

Two related Python-3.12-isms in this codebase:

**`from __future__ import annotations`** (top of every source file) — makes all type
annotations evaluated lazily as strings at runtime. Fixes most forward-reference issues
(you can refer to a class before it's defined), shaves milliseconds off startup, and lets
us use `X | None` syntax everywhere.

**PEP 695 generics** — `src/dwm/io/parquet.py:23`:

```python
def read_models[T: BaseModel](path: Path | str, model: type[T]) -> list[T]:
```

The `[T: BaseModel]` syntax is native Python 3.12 — no `TypeVar` boilerplate, no
`from typing import TypeVar`. Ruff's `UP047` will flag the old style and tell you to switch.

The two features coexist cleanly. Use both.

## 5. Injectable `httpx.Client` in ingestion

`src/dwm/ingest/chembl.py:26`:

```python
def iter_activities_by_target(
    target_chembl_id: str,
    *,
    limit_per_page: int = 1000,
    max_pages: int | None = None,
    client: httpx.Client | None = None,
) -> Iterator[dict[str, Any]]:
    owned = client is None
    if client is None:
        client = httpx.Client(headers={"User-Agent": USER_AGENT})
    try:
        ...
    finally:
        if owned:
            client.close()
```

Two things going on:

- **The function creates its own client if none is given, but accepts one** — so tests can
  pass a VCR-wrapped client, and production callers can pass a configured-once client
  (with custom timeouts, proxies, auth) without rewriting the ingestion logic.
- **The `owned` flag** — only close the client if we created it. If a caller passes one
  in, they own its lifecycle. Closing a client we didn't open would leak surprises into
  the caller's code.

Alternative rejected: `httpx.get(url, params=...)` inline. Looks simpler. Untestable
without monkeypatching `httpx.get`. Avoid.

## 6. Why the unimplemented modules are stubs with hand-off docstrings

Look at `src/dwm/ingest/pdbbind.py`. The functions raise `NotImplementedError` — but the
module docstring tells you exactly:

- where to download the data from,
- the directory layout to extract into,
- which file in that archive has the labels,
- what the function is supposed to return,
- where the matching issue is.

Three options were considered:

1. **Don't write the file at all.** Tells the next person nothing — they have to read the
   architecture doc, infer the module split, and start from scratch.
2. **Write `def parse_tsv(...): raise NotImplementedError` with no map.** Tells them
   *where* to put the code, not *how*.
3. **Stub with a hand-off docstring** (chosen). Tells them where, how, and which issue to
   link the PR to.

This is a small thing that pays dividends in onboarding throughput. When you write a stub
for something a teammate (or future-you) will pick up, write the hand-off.

## 7. `make data` writes locally; `gs://dwm-data` is the next iteration

`src/dwm/cli/main.py` and `src/dwm/io/parquet.py` — `write_models` takes a `Path | str`
and writes to whatever location it's given. Today, `Makefile` points it at
`data/raw/egfr_chembl.parquet` on the local filesystem.

Why not GCS from day one?

- Interns can work without GCP credentials. The mental model "data lives in `data/raw/`"
  is universal; one less setup step before a contribution lands.
- When we move to `gs://dwm-data`, we change the path string and `polars` handles it
  transparently. The change is in **one place** (`io/parquet.py`), not every ingest module —
  because we deliberately put I/O in its own module instead of inlining `df.write_parquet(...)`
  into each ingester.

If `polars.write_parquet` had been called directly inside `chembl.py`, the GCS migration
would touch every ingester. That's why the I/O module exists.

## 8. Phase 0 anti-goals — what they protect

From `ARCHITECTURE.md`:

> Phase 0 — Data spine (current)
> Anti-goals: no models, no generator, no MD, no ADMET prediction, no patent corpus, no
> other targets.

The anti-goals are not laziness. They protect against three failure modes:

- **"No models yet"** forces the data to be clean enough to actually train on later. If we
  started with a model, we would be tuning hyperparameters on garbage.
- **"EGFR only"** keeps the schema honest. Adding KRAS or BTK should change *nothing* in
  the schemas. If it would, we have an abstraction problem to fix before scaling out.
- **"No JEPA yet"** — JEPA is the v2 ambition. A working v1 critic (a simple multi-task
  regressor) comes first, because we need to know what the critic *should* predict before
  designing a JEPA objective.

A PR that crosses an anti-goal line should be a separate conversation, not a quiet inclusion.
The PR checklist (`.github/pull_request_template.md`) makes you tick a box about staying
inside Phase 0 anti-goals for exactly this reason.

## 9. Tests: what's covered vs. what's intentionally not

`tests/test_schemas.py` — 9 tests covering happy-path construction, validation rejection,
and the frozen contract for each schema.

`tests/test_ingest_chembl.py` — 4 tests for the pure functions (`activity_to_assay`,
`_to_p_value`). **Not covered**: the live HTTP path. That is intentional — the live test
needs a VCR cassette, which is exactly issue #5 (`[good first issue] VCR cassette for ChEMBL
ingestion`). Until that lands, `make data` is the only way to exercise the network code,
and that runs locally — not in CI.

If you change `activity_to_assay`, run the existing tests. If you change anything that
changes the HTTP request shape, you also need to re-record the cassette once it exists.

## 10. Common pitfalls when extending this

A starter list. Add to it as you find more.

- **Adding a field to a schema**: update the Pydantic class + the existing tests so they
  still pass. The parquet write does not need an explicit schema (polars infers from the
  dict). If you want to enforce parquet schema across versions, that's a separate, larger
  task.
- **Adding a runtime dependency**: add to `[project.dependencies]` in `pyproject.toml`,
  run `uv sync`. Commit `pyproject.toml`. (We do not commit `uv.lock` yet — see issue if
  this changes.) Don't add a dependency without saying so in the issue.
- **Adding a dev-only dependency**: add to `[project.optional-dependencies].dev`.
- **VCR cassette refresh** (once cassettes exist): delete the cassette file, run the test
  once with network connectivity, recommit. Verify the cassette is < 200 KB.
- **Mypy "unused override" warnings**: leave them if the module they're for will be
  imported soon (e.g., `rdkit`, `Bio`). Otherwise prune.
- **Big PRs**: split them. The `.github/pull_request_template.md` asks you to confirm
  "one concern per PR." A 400-line PR that does two things gets reviewed twice as slowly.

## 11. What's *not* in this PR (deliberately)

- No `data/` content. The data directory does not exist in the repo. Run `make data` to
  create it locally; `.gitignore` blocks committing anything inside.
- No `.env`, no service-account keys, no GCP credentials. Local dev uses Application
  Default Credentials (`gcloud auth application-default login`).
- No docking. No model code. No frontend wiring. Those are later phases. See
  `ARCHITECTURE.md`.

## 12. Where to ask questions during the review

Per `CONTRIBUTING.md`:

> Open a draft PR, link the issue, write the part you're stuck on in the PR description.
> A short loop with a maintainer is better than a long solo struggle.

For PR #1 specifically: leave inline comments on the diff. Group related questions if
you can — that makes the discussion easier to read for everyone.
