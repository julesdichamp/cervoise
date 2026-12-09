# CERVOISE

CERVOISE = Covid19 : Estimation of Regional Virus Organization Infered using Stochastic Equation

The repository presents an approach to model epidemics as a stochastic reaction networks to solve the system exactly using Gillespie's direct method. 

## ⚠️ Important Notice

The code is currently under a complete **refactor**. 

The previous prototype (`cervoise.py`, configuration files, plotting scripts) is kept
in release `v1.0.0`: `git checkout v1.0.0`.

## Contents

- `src/cervoise/`: the library
- `tests/`: unit and integration tests
- `docs/`: Sphinx documentation
- `examples/`: example gallery, rendered in the documentation
- `data/`: French regions and departments data
- `getFranceGeom.py`: geography of the French regions and departments (to be ported)
- `Meetings.txt`: past meeting notes

## Install

With [uv](https://docs.astral.sh/uv/):

```bash
uv sync
```

Or with pip (25.1 or later):

```bash
python3 -m venv .venv
.venv/bin/pip install -e . --group dev --group docs
```

## Test and build the documentation

```bash
uv run pytest --cov --cov-branch
uv run sphinx-build -W -b html docs docs/_build/html
```

Without uv, use `.venv/bin/python -m pytest` and `.venv/bin/sphinx-build`.
