API reference
=============

Generated from the docstrings of the compiled ``cronos`` module. The variables of a model and the operators along
its domains -- :class:`~pymcpp.FFGraph`, :class:`~pymcpp.FFVar`, :class:`~pymcpp.FFPartial`,
:class:`~pymcpp.FFIntegral`, :class:`~pymcpp.FFEval` -- are those of `pymcpp <https://pymcpp.readthedocs.io>`_.

Models
------

.. currentmodule:: cronos

.. autosummary::
   :toctree: generated
   :nosignatures:

   FFModel
   FFDom

Solvers
-------

A solver is an ``FFModel``: the model is declared on it, with the calls of ``FFModel``.

.. autosummary::
   :toctree: generated
   :nosignatures:

   ODESLV
   DAESLV
   OCFESLV

Solvers as operations of a DAG
------------------------------

Each operation comes with the operation of its derivatives, which the DAG creates when an output of the first is
differentiated.

.. autosummary::
   :toctree: generated
   :nosignatures:

   FFODESLV
   FFGradODESLV
   FFDAESLV
   FFGradDAESLV
   FFOCFESLV
   FFGradOCFESLV
   FFOCFERES
   FFGradOCFERES

Options and reports
-------------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   CollocationOptions
   ICDecomposition
   KINSOLKnobs
   KINSOLReport
   KINSOLStatus

The values of ``KINSOLStatus`` -- ``OK``, ``AT_ROOT``, ``RANK_DEFICIENT``, ``FAILED`` -- are also attributes of the
module.

Functions
---------

.. autosummary::
   :toctree: generated
   :nosignatures:

   build_info
