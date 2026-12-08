# Sphinx configuration for the user documentation of CRONOS's Python module (cronos).
#
# Local build:
#   pip install -r docs/requirements.txt && sphinx-build docs docs/_build
# cronos must be importable for the API reference.  Read the Docs installs the release pinned in docs/requirements.txt
# (see .readthedocs.yaml): the reference is that of the release, not of this checkout.  A local build documents the
# cronos module it finds on the Python path.

import os
import pydoc
import re
import shutil
from pathlib import Path

from docutils import nodes
from sphinx.ext import intersphinx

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
    "sphinx.ext.intersphinx",
]

# The classes of pymcpp (FFGraph, FFVar, the operators along the domains, FFOp that the DAG operations derive from) are
# documented by PyMC++: a reference to one of them, or to one of their members, links to its entry there.
intersphinx_mapping = {"pymcpp": ("https://pymcpp.readthedocs.io/en/latest/", None)}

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


# pybind11 documents a function with several signatures as "name(*args, **kwargs)", the line "Overloaded function.",
# then a numbered list: "1. name(self: ..., x: ...) -> ...", its text, "2. name(...)", its text.  Left as it is, every
# summary table says "name(*args, **kwargs)  Overloaded function." and the signatures are plain paragraphs.  Here the
# docstring opens with the first paragraph of the first overload (the tables show its first sentence), and each
# overload becomes an entry of its own, with its signature and its text.
_OVERLOAD = re.compile(r"^\d+\. (\w+)\((?:self: [\w.]+(?:, )?)?(.*)\)(?: -> (.*))?$")


def _overloads_signature(app, what, name, obj, options, signature, return_annotation):
    if signature == "(*args, **kwargs)" and "\nOverloaded function.\n" in (getattr(obj, "__doc__", None) or ""):
        return "(...)", None


def _overloads_entries(app, what, name, obj, options, lines):
    if not lines or lines[0].strip() != "Overloaded function.":
        return
    kind = "method" if what in ("method", "class") else "function"
    entries = []
    for line in lines[1:]:
        m = _OVERLOAD.match(line)
        if m:
            ret = f" -> {m.group(3)}" if m.group(3) else ""
            entries += ["", f".. py:{kind}:: {m.group(1)}({m.group(2)}){ret}", "   :no-index:", ""]
        else:
            entries.append(f"   {line}" if line.strip() else "")
    lead = []  # the first paragraph of the first overload, which follows the four lines of its entry
    for line in entries[4:]:
        if line.startswith(".. py:") or (lead and not line.strip()):
            break
        if line.strip():
            lead.append(line.strip())
    lines[:] = lead + entries + [""]


def _inherited_member(app, env, node, contnode):
    # A reference to a member that a class inherits resolves to the entry of the class that defines it.  The tables of
    # a class list its inherited members too, under the class's own name (cronos.ODESLV.add_domain), while the entry
    # is on the page of the base (cronos.FFModel.add_domain): without this the name in the table is not a link.  A
    # base of another project (pymcpp.FFOp, for the DAG operations) has its entry in that project's documentation.
    if node.get("refdomain") != "py":
        return None
    owner, _, member = node["reftarget"].rpartition(".")
    cls = pydoc.locate(owner)
    if not isinstance(cls, type):
        return None
    for base in cls.__mro__[1:]:
        if member in vars(base):
            target = f"{base.__module__}.{base.__qualname__}.{member}"
            found = env.get_domain("py").resolve_xref(
                env, node["refdoc"], app.builder, node["reftype"], target, node, contnode
            )
            if found is None:
                external = node.deepcopy()
                external["reftarget"] = target
                found = intersphinx.missing_reference(app, env, external, contnode)
            return found
    return None


def setup(app):
    app.connect("doctree-read", _environments_unwrapped)
    app.connect("autodoc-process-signature", _overloads_signature)
    app.connect("autodoc-process-docstring", _overloads_entries)
    app.connect("missing-reference", _inherited_member)


autosummary_generate = True

# __call__: how an operation of a DAG (FFODESLV, FFDAESLV, FFOCFESLV, FFOCFERES) is inserted
autodoc_default_options = {
    "members": True,
    "undoc-members": True,
    "special-members": "__call__",
}

# An "Attributes" section of a class docstring becomes a list of fields, not attribute entries: autodoc documents the
# attributes as members already, and two entries of one name are a duplicate description.
napoleon_use_ivar = True

# Not sources: what a local build writes under docs/ (sphinx-build docs docs/_build puts the pages in _build and
# myst-nb its copies of the notebooks in jupyter_execute).
exclude_patterns = ["_build", "jupyter_execute"]

html_theme = "pydata_sphinx_theme"
html_title = f"CRONOS {release}"
