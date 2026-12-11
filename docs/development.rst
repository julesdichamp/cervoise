Development
===========

Tests
-----

Unit tests (``tests/unit``) check each module against values computed by hand.
Integration tests (``tests/integration``) check exact simulations against closed
forms, in three files:

- ``test_compartments.py``: reactions in one well-mixed population (binomial decay,
  exponential waiting times, the mean-field limit, the SIR final size and the early
  extinction probability :math:`1/R_0`);
- ``test_hopping.py``: hopping only (binomial counts on two nodes, a hexagon of
  unequal nodes evening out, diffusion on a line);
- ``test_compartments_with_hopping.py``: SIR on identical nodes, which follows the
  SIR of one node.

They use fixed seeds, so they are deterministic.

.. code-block:: bash

    uv run pytest --cov --cov-branch

The coverage target is 100 % of lines and branches; the run fails below it.

Formatting and linting
----------------------

.. code-block:: bash

    uv run ruff format src tests examples docs/conf.py
    uv run ruff check src tests examples docs/conf.py

Documentation
-------------

.. code-block:: bash

    uv run sphinx-build -W -b html docs docs/_build/html

Warnings are errors. The examples gallery is generated from the scripts in
``examples/``: the first line of a script docstring is the page title and the rest
its description. Each script takes the figure file to write as its only argument
(``python examples/sir_basic.py figure.svg``); the build runs it that way, with an
SVG file, and shows the figure and the source. Adding an example is adding a script
with this command-line interface; a script that fails makes the build fail.

Continuous integration
----------------------

GitHub Actions (``.github/workflows/ci.yml``) runs on every pull request and on
every push to ``master``. The jobs mirror the commands above:

- **Build**: ``uv build`` (source and wheel distributions).
- **Format and lint**: ``ruff format --check`` and ``ruff check``.
- **Unit tests**: ``pytest tests/unit`` with 100 % line and branch coverage.
- **Integration tests**: ``pytest tests/integration``, only once the unit tests pass.
- **Documentation**: ``sphinx-build -W``.

Every job runs ``uv run --locked``, so it fails if ``uv.lock`` is out of date with
``pyproject.toml``: run ``uv lock`` and commit the lock file after changing
dependencies.
