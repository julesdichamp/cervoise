"""Sphinx configuration of the CERVOISE documentation."""

import ast
import sys
from pathlib import Path

DOCS_DIR = Path(__file__).resolve().parent
REPOSITORY_DIR = DOCS_DIR.parent
EXAMPLES_DIR = REPOSITORY_DIR / "examples"
GALLERY_DIR = DOCS_DIR / "examples"

# document the package from src, installed or not
sys.path.insert(0, str(REPOSITORY_DIR / "src"))

project = "CERVOISE"
author = "Jules Dichamp"
copyright = "2026, Jules Dichamp"

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "matplotlib.sphinxext.plot_directive",
]

html_theme = "sphinx_rtd_theme"
exclude_patterns = ["_build"]

autodoc_member_order = "bysource"
napoleon_google_docstring = True
napoleon_numpy_docstring = False

# examples: show the source next to the figures, PNG only
plot_basedir = str(EXAMPLES_DIR)
plot_include_source = True
plot_html_show_source_link = False
plot_html_show_formats = False
plot_formats = [("png", 110)]


def write_example_page(script: Path) -> str:
    """Write the gallery page of one example script.

    The title is the first line of the script docstring, the description the rest
    of it; the plot directive runs the script and shows its source and figures.

    Args:
        script: Path of the example script.

    Returns:
        The name of the written page, relative to the gallery directory.
    """
    docstring = ast.get_docstring(ast.parse(script.read_text())) or script.stem
    title, _, description = docstring.partition("\n")
    page_name = script.stem

    page = "\n".join(
        [
            title,
            "=" * len(title),
            "",
            description.strip(),
            "",
            f".. plot:: {script.name}",
            "",
        ]
    )
    (GALLERY_DIR / f"{page_name}.rst").write_text(page)

    return page_name


def write_gallery() -> None:
    """Write one page per script in examples/ and the gallery index."""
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
            "repository. The figures below are produced by running it.",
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
