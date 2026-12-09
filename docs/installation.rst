Installation
============

CERVOISE needs Python 3.11 or later, numpy and scipy. From the repository root,
with `uv <https://docs.astral.sh/uv/>`_:

.. code-block:: bash

    uv sync
    uv run pytest

``uv sync`` creates ``.venv`` with the versions pinned in ``uv.lock``, the package
in editable mode and the ``dev`` and ``docs`` dependency groups; ``uv run`` runs a
command in it. Or with pip (25.1 or later, for ``--group``):

.. code-block:: bash

    python3 -m venv .venv
    .venv/bin/pip install -e . --group dev --group docs

The ``dev`` group adds pytest, pytest-cov, ruff and matplotlib (for the examples);
the ``docs`` group adds Sphinx, its Read the Docs theme and matplotlib.

.. note::

    The previous prototype (configuration files, ``cervoise.py`` and its plotting
    scripts) is kept in the release ``v1.0.0`` of the repository:
    ``git checkout v1.0.0``.
