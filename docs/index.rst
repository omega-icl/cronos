CRONOS
======

CRONOS simulates models described by algebraic, ordinary differential, differential-algebraic and
partial-differential equations, computes the sensitivities of their outputs -- forward and adjoint -- and turns a
simulation into a differentiable function that can be composed with others, for optimisation and optimal control.
This is the documentation of its Python module, ``cronos``, distributed as ``cronos-mcpp``.

Models are declared on the factorable-function graphs of `pymcpp <https://pymcpp.readthedocs.io>`_, the Python
library of `MC++ <https://github.com/omega-icl/mcpp>`_, which supplies the symbolic representation and the automatic
differentiation. The solvers are SUNDIALS CVODES, IDAS and KINSOL, and orthogonal collocation on finite elements,
all compiled in C++. It provides:

- **Model declaration** (``FFModel``): states, inputs and constants on a pymcpp graph; one or several domains --
  time and space -- discretised into finite elements; equations with their role (interior, initial, boundary, ...);
  point, distributed and integral outputs; transitions at given times; automatic order reduction of PDEs and index
  reduction of DAEs.
- **ODE integration** (``ODESLV``), with SUNDIALS CVODES.
- **DAE integration** (``DAESLV``), with SUNDIALS IDAS: implicit or singular mass matrices, consistent
  initialisation including the hidden constraints of high-index models, so only the free initial data are declared.
- **PDE models by the method of lines** (``DAESLV``): a model distributed in space is collocated in space and the
  resulting DAE integrated in time -- from the same declaration as ``OCFESLV`` takes.
- **PDE and DAE models by space-time collocation** (``OCFESLV``): orthogonal collocation on finite elements, solved
  as one system or by marching through the time elements.
- **Moving meshes** (``set_moving_mesh``): element boundaries that follow the solution, from the same declaration,
  on both PDE solvers.
- **Sensitivities**, forward and adjoint, of the outputs with respect to the inputs, set and read by name.
- **Embedding** (``FFODESLV``, ``FFDAESLV``, ``FFOCFESLV``): a solver as an operation of a pymcpp graph, to
  compose, evaluate in parallel and differentiate.

Results come back as NumPy arrays, and every solver's options carry their documentation.

Installation
------------

.. code-block:: bash

   pip install cronos-mcpp

Wheels are built for Linux (x86_64), macOS (arm64) and Windows (x86_64), CPython 3.10 and later. ``pymcpp`` and
NumPy are installed with it; ``pymcpp`` must be of the same release line, which the dependency enforces.

This is the **EPL build**, which links no GPL component. A **GPL build**, with the UMFPACK and SPQR sparse backends,
is attached to each `GitHub release <https://github.com/omega-icl/cronos/releases>`_ under the same name; giving pip
the release page selects it:

.. code-block:: bash

   pip install cronos-mcpp -f https://github.com/omega-icl/cronos/releases/expanded_assets/<tag>

``cronos.build_info()`` tells which build is installed. See `INSTALL.md
<https://github.com/omega-icl/cronos/blob/5.x/INSTALL.md>`_ for the differences between the two and for building
from source.

Source and release notes
------------------------

CRONOS is also a header-only C++ library, whose reference is published with these pages: see :doc:`cpp`. The
source, the release notes (`CHANGES.md <https://github.com/omega-icl/cronos/blob/5.x/CHANGES.md>`_) and the issue
tracker are on `GitHub <https://github.com/omega-icl/cronos>`_.

Contents
--------

.. toctree::
   :maxdepth: 1

   quickstart
   tutorials
   api
   cpp
