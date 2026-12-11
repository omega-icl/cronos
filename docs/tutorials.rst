Tutorials
=========

The notebooks are rendered with their stored outputs; to run them yourself, grab them from the `notebook/
<https://github.com/omega-icl/cronos/tree/5.x/notebook>`_ folder of the repository, whose README tells how to run
them and which release each of them needs.

One class each
--------------

.. toctree::
   :maxdepth: 1

   notebooks/FFModel_tutorial
   notebooks/ODESLV_tutorial
   notebooks/DAESLV_tutorial
   notebooks/OCFESLV_tutorial

One model by several routes
---------------------------

Each notebook solves one model by several routes: the method of lines and space-time collocation, a fixed and a
moving mesh.

.. toctree::
   :maxdepth: 1

   notebooks/MOL_tutorial
   notebooks/PSA_tutorial
   notebooks/MovingMesh_tutorial

A model learnt from data
------------------------

A neural ODE, whose right-hand side is a Kolmogorov-Arnold network, trained on the adjoint gradient of its misfit.

.. toctree::
   :maxdepth: 1

   notebooks/NeuralODE_tutorial
