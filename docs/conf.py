# Sphinx configuration for the user documentation of CRONOS's Python module (cronos).
#
# Local build:
#   pip install -r docs/requirements.txt && sphinx-build docs docs/_build
# cronos must be importable for the API reference.  Read the Docs installs the release pinned in docs/requirements.txt
# (see .readthedocs.yaml): the reference is that of the release, not of this checkout.  A local build documents the
# cronos module it finds on the Python path.

import os
import re
import shutil
from pathlib import Path

from docutils import nodes

# Make autodoc import the compiled cronos module (real docstrings) instead of executing the installed .pyi stub, which
# is not runnable Python.
os.environ["SPHINX_AUTODOC_IGNORE_NATIVE_MODULE_TYPE_STUBS"] = "1"

import cronos  # noqa: E402  (after the line above; a missing module stops the build here, with its own message)

project = "CRONOS"
author = "OMEGA Research Group, Imperial College London"
release = cronos.build_info()["version"]  # of the module the API reference is generated from
version = release

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "myst_nb",
    "sphinx_copybutton",
]

# The tutorial notebooks live in notebook/ at the repository root.  Sphinx requires all its sources under its root
# directory, so those that tutorials.rst lists are copied to docs/notebooks before each build; that directory is not
# tracked.  Copies rather than a symbolic link to notebook/: the links from one notebook to another are resolved from
# the target of a link, outside of the sources, and are lost.  Only the listed ones: notebook/ may hold others, which
# would be pages that no table of contents reaches.
_docs = Path(__file__).resolve().parent
_listed = re.findall(r"^\s+notebooks/(\S+)\s*$", (_docs / "tutorials.rst").read_text(encoding="utf-8"), flags=re.M)
_copies = _docs / "notebooks"
if _copies.is_symlink():
    _copies.unlink()
_copies.mkdir(exist_ok=True)
for _copy in _copies.glob("*.ipynb"):
    if _copy.stem not in _listed:
        _copy.unlink()  # removed from tutorials.rst, or renamed, since the last build
for _name in _listed:
    _nb = _docs.parent / "notebook" / f"{_name}.ipynb"  # a listed notebook that is missing stops the build here
    _copy = _copies / _nb.name
    if not _copy.exists() or _copy.stat().st_mtime < _nb.stat().st_mtime:
        shutil.copy2(_nb, _copy)

# Render the outputs stored in the notebooks; never execute them (no solver runs in a documentation build, and the
# notebooks of the checkout may use calls that the pinned release does not have yet).
nb_execution_mode = "off"

# Render $...$ / $$...$$ LaTeX in the notebooks' markdown cells, and bare \begin{align} environments.  The notebooks
# write a displayed equation as $$...$$ on the lines that follow its sentence, with no blank line between: without
# myst_dmath_double_inline that is read as inline math between the wrong pairs of dollars.
myst_enable_extensions = ["dollarmath", "amsmath"]
myst_dmath_double_inline = True


def _environments_unwrapped(app, doctree):
    # A displayed formula that is itself an environment ($$\begin{align*} ... \end{align*}$$ in the notebooks) is
    # written as it is: Sphinx wraps a display with several lines in a split environment, which MathJax refuses around
    # another ("Erroneous nesting of equation structures").
    for node in doctree.findall(nodes.math_block):
        if node.astext().lstrip().startswith(r"\begin{"):
            node["nowrap"] = True


def setup(app):
    app.connect("doctree-read", _environments_unwrapped)


autosummary_generate = True

autodoc_default_options = {
    "members": True,
    "undoc-members": True,
}

# An "Attributes" section of a class docstring becomes a list of fields, not attribute entries: autodoc documents the
# attributes as members already, and two entries of one name are a duplicate description.
napoleon_use_ivar = True

# Not sources: what a local build writes under docs/ (sphinx-build docs docs/_build puts the pages in _build and
# myst-nb its copies of the notebooks in jupyter_execute).
exclude_patterns = ["_build", "jupyter_execute"]

html_theme = "pydata_sphinx_theme"
html_title = f"CRONOS {release}"
