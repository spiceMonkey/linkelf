"""Sphinx configuration for the LinkElf function reference.

Build (from the repo root):
    uv run --no-sync --group docs sphinx-build -b html docs/reference docs/reference/_build/html

Pages come from the numpydoc docstrings in packages/linkelf/src/linkelf; examples in
docs/reference/examples are executed at build time (sphinx-gallery), so their numbers and plots are
always current, and each function page lists the examples that use it.
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "packages" / "linkelf" / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))          # _gallery_order, the examples' order in each gallery folder

project = "LinkElf"
author = "LinkElf team"
extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.mathjax",
    "numpydoc",
    "sphinx_gallery.gen_gallery",
]
autosummary_generate = True
autodoc_typehints = "none"
numpydoc_show_class_members = False
numpydoc_class_members_toctree = False
templates_path = ["_templates"]
exclude_patterns = ["_build", "examples"]
html_theme = "pydata_sphinx_theme"
html_title = "LinkElf reference"
# The logo, a symbol with no name in it: the icon on a light and on a dark ground for the theme's two modes, the name beside it in
# text, and the favicon (_static/brand/, which the README's header reads too)
html_logo = "_static/brand/linkelf-icon-light.svg"
html_favicon = "_static/brand/favicon.ico"
html_theme_options = {"navigation_depth": 3, "show_toc_level": 2,
                      "logo": {"image_light": "_static/brand/linkelf-icon-light.svg",
                               "image_dark": "_static/brand/linkelf-icon-dark.svg", "text": "LinkElf"}}
# Mermaid diagrams (<pre class="mermaid"> in a raw HTML block, as the user guide's): the docs' vendored copy of Mermaid
# (docs/assets/vendor, MIT, its licence beside it) is copied into _static, and _static/mermaid-init.js loads it on a page that has one
html_static_path = ["_static", "../assets/vendor"]
html_js_files = ["mermaid-init.js"]

sphinx_gallery_conf = {
    "examples_dirs": ["examples"],
    "gallery_dirs": ["auto_examples"],
    "doc_module": ("linkelf",),
    "backreferences_dir": "gen_modules/backreferences",
    "reference_url": {"linkelf": None},
    "filename_pattern": r"[\\/]plot_",
    "within_subsection_order": "_gallery_order.TutorialsInOrder",    # the tutorials by file name, the rest by code lines
    "download_all_examples": False,
    "remove_config_comments": True,
}


def _escape_bars(app, what, name, obj, options, lines):
    """Docstrings write absolute values as |x|; reStructuredText would read |...| as a substitution.
    Escape bars outside inline code (``...``) so the text renders as written."""
    for i, line in enumerate(lines):
        parts = line.split("``")
        for j in range(0, len(parts), 2):
            parts[j] = parts[j].replace("\\|", "|").replace("|", "\\|")
        lines[i] = "``".join(parts)


def setup(app):
    app.connect("autodoc-process-docstring", _escape_bars, priority=400)
