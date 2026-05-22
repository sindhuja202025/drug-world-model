.PHONY: help install lint typecheck test data clean

PYTHON := python3.12
UV := uv

help:
	@echo "make install     - install dev environment via uv"
	@echo "make lint        - ruff check"
	@echo "make typecheck   - mypy strict"
	@echo "make test        - pytest"
	@echo "make data        - ingest EGFR ChEMBL bioactivities -> data/raw/"
	@echo "make clean       - remove caches and build artifacts"

install:
	$(UV) sync --extra dev
	$(UV) run pre-commit install

lint:
	$(UV) run ruff check src tests
	$(UV) run ruff format --check src tests

typecheck:
	$(UV) run mypy src

test:
	$(UV) run pytest

data:
	mkdir -p data/raw
	$(UV) run dwm ingest chembl --target P00533 --out data/raw/egfr_chembl.parquet

clean:
	rm -rf .pytest_cache .mypy_cache .ruff_cache build dist *.egg-info
	find . -type d -name __pycache__ -exec rm -rf {} +
