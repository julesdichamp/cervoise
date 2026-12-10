"""Sphinx configuration of the CERVOISE documentation."""

import ast
import os
import subprocess
import sys
from pathlib import Path

DOCS_DIR = Path(__file__).resolve().parent
REPOSITORY_DIR = DOCS_DIR.parent
SOURCE_DIR = REPOSITORY_DIR / "src"
EXAMPLES_DIR = REPOSITORY_DIR / "examples"
GALLERY_DIR = DOCS_DIR / "examples"

# document the package from src, installed or not
sys.path.insert(0, str(SOURCE_DIR))

project = "CERVOISE"
author = "Jules Dichamp"
copyright = "2026, Jules Dichamp"

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
]

html_theme = "sphinx_rtd_theme"
exclude_patterns = ["_build"]

autodoc_member_order = "bysource"
napoleon_google_docstring = True
napoleon_numpy_docstring = False


def run_example(script: Path, figure: Path) -> None:
    """Run an example script, which saves its figure to the given file.

    The script runs in a separate process, exactly as from the command line, with
    ``src`` on its path so that the package is found even when not installed.

    Args:
        script: Path of the example script.
        figure: File the script writes its figure to.

    Raises:
        subprocess.CalledProcessError: If the script fails, which fails the build.
    """
    environment = dict(os.environ)
    environment["PYTHONPATH"] = os.pathsep.join(
        filter(None, [str(SOURCE_DIR), environment.get("PYTHONPATH")])
    )

    subprocess.run(
        [sys.executable, str(script), str(figure)], check=True, env=environment
    )


def write_example_page(script: Path) -> str:
    """Run one example script and write its gallery page.

    The title is the first line of the script docstring and the description the
    rest of it; the page then shows the figure and the source of the script.

    Args:
        script: Path of the example script.

    Returns:
        The name of the written page, relative to the gallery directory.
    """
    docstring = ast.get_docstring(ast.parse(script.read_text())) or script.stem
    title, _, description = docstring.partition("\n")
    page_name = script.stem
    figure_name = f"{page_name}.svg"

    run_example(script, GALLERY_DIR / figure_name)

    page = "\n".join(
        [
            title,
            "=" * len(title),
            "",
            description.strip(),
            "",
            f".. image:: {figure_name}",
            f"   :alt: {title}",
            "",
            ".. literalinclude:: " + os.path.relpath(script, GALLERY_DIR),
            "   :language: python",
            "",
        ]
    )
    (GALLERY_DIR / f"{page_name}.rst").write_text(page)

    return page_name


def write_gallery() -> None:
    """Run every script in examples/ and write its page and the gallery index."""
    GALLERY_DIR.mkdir(exist_ok=True)
    page_names = [
        write_example_page(script) for script in sorted(EXAMPLES_DIR.glob("*.py"))
    ]

    index = "\n".join(
        [
            "Examples",
            "========",
            "",
            "Each example is a script in the ``examples/`` directory of the "
            "repository. It takes the figure file to write as argument, for "
            "example ``python examples/sir_basic.py figure.svg``. The figures "
            "below are produced by running it.",
            "",
            ".. toctree::",
            "   :maxdepth: 1",
            "",
            *[f"   {name}" for name in page_names],
            "",
        ]
    )
    (GALLERY_DIR / "index.rst").write_text(index)


write_gallery()
