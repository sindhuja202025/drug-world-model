# Production-Grade Structural Docking Environment Setup

The docking execution harness supports cross-platform execution by implementing a **dual-backend engine orchestration strategy**. It leverages high-fidelity biophysical preparation suites alongside robust runtime fallbacks.

## 1. Core Architecture Strategy
- **Primary Engine:** Utilizes native `vina` Python compilation bindings for high-throughput, memory-mapped execution in Linux/macOS clusters.
- **Fallback Engine:** Gracefully falls back to the compiled standalone `vina` or `vina.exe` command-line binary via a background sub-process runner on Windows architectures, eliminating compilation hurdles.
- **Preparation Layer:** Uses `meeko` to assign Gasteiger charges, handle flexible rotatable ligand bonds, strip crystallographic waters, and assign polar hydrogens rather than relying on un-parameterized raw file translations.

## 2. Platform Runtime Requirements

### macOS (Local Development Setup)
Install the runtime conversion layer and C++ framework libraries via Homebrew:
```bash
brew install open-babel boost
uv sync --extra docking --extra dev
```

### Ubuntu / Debian (Local Development Setup)
Install the same runtime dependencies via apt:
```bash
sudo apt-get install -y openbabel libboost-all-dev
uv sync --extra docking --extra dev
```

### Windows (Local Development Setup)
Install Open Babel from https://openbabel.org and ensure `obabel.exe` is on `PATH`. Then:
```powershell
uv sync --extra docking --extra dev
```
The Vina engine falls back to the `vina.exe` standalone binary on Windows when the
Python bindings can't be compiled — see the Core Architecture Strategy above.

## 3. Continuous Integration

GitHub Actions installs both the system and Python dependencies in `.github/workflows/ci.yml`:

```yaml
- name: Install System Prerequisites
  run: |
    sudo apt-get update
    sudo apt-get install -y openbabel libboost-all-dev

- name: Install Complete Project Environment
  run: uv sync --extra docking --extra dev
```

This matches the local `Ubuntu / Debian` flow above. To reproduce a CI run locally
from a clean checkout, run those two commands and then `make lint && make typecheck && make test`.

## 4. Verifying the install

```bash
which obabel                  # should print a path
uv run python -c "from vina import Vina; print(Vina)"   # imports OK
uv run dwm dock vina --help    # CLI surface is reachable
```

If `vina` import fails on macOS, confirm Boost is installed (`brew list boost`) and
re-run `uv sync --extra docking --extra dev`. On Linux, confirm `libboost-all-dev`
is installed.
