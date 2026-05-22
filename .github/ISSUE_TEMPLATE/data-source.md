---
name: Data source integration
about: Add or update a data source (ingestion module).
title: "[data] <source> ingestion"
labels: ["data", "ingestion"]
---

## Source
- **Name:**
- **URL / API:**
- **License / terms of use:**
- **Access (open / registration / paid):**

## Scope
<!-- Which entities does this populate? Protein, Ligand, Complex, Assay? Which target / target family? -->

## Schema mapping
<!-- Field-by-field mapping from source to our Pydantic schemas. -->

## Validation
- [ ] One smoke-test row round-trips through Pydantic → parquet → Pydantic.
- [ ] At least one VCR-cassette unit test (offline-runnable in CI).
- [ ] Deduplication strategy against existing sources documented.

## Anti-goals
<!-- Things this issue intentionally does NOT cover. -->
