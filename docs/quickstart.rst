Quickstart
==========

The example is heat conduction in a rod, :math:`u_t = 0.1\,u_{zz}` on :math:`0 < z < 1`, held at a value :math:`p`
at :math:`z = 0` and insulated at :math:`z = 1`, with the mean temperature at :math:`t = 1` as output. The model is
declared once and solved by two solvers.

Declaring a model
-----------------

The variables of a model -- its independent variables, states and inputs -- are variables of a pymcpp graph
(``FFGraph``). The operators ``FFPartial`` and ``FFIntegral`` of pymcpp write the derivative and the integral along
a domain. A solver is itself a model (``FFModel``), so the model is declared on it:

.. code-block:: python

   from pymcpp import FFGraph, FFPartial, FFIntegral
   from cronos import FFDom, FFModel, DAESLV, OCFESLV

   OpP, OpI = FFPartial(), FFIntegral()
   Role = FFModel.EqnRole
   io = FFModel.EqnOptions(Role.INTERIOR)
   ib = FFModel.EqnOptions(Role.BOUNDARY)
   ii = FFModel.EqnOptions(Role.INITIAL)
   TI = FFDom.ALL - FFDom.LB                    # t > 0
   ZI = FFDom.ALL - FFDom.LB - FFDom.UB         # 0 < z < 1

   def rod(Solver):
       G = FFGraph()
       t, z, u, p = G.add_var("t"), G.add_var("z"), G.add_var("u"), G.add_var("p")
       S = Solver(G)
       S.add_domain(t, FFDom(0., 1., 2, FFDom.LGR, 3))    # in t: 2 elements
       S.add_domain(z, FFDom(0., 1., 3, FFDom.LGL, 5))    # in z: 3 elements of 5 nodes
       S.set_evolution_domain(t)
       S.add_state(u, [t, z], ref=0.5)
       S.add_input(p, ref=1.)
       S.add_equation(OpP(u, t) - OpP(0.1 * OpP(u, z), z), [t, z], [TI, ZI], io)
       S.add_equation(u - p,     [t, z], [TI, FFDom.LB], ib)
       S.add_equation(OpP(u, z), [t, z], [TI, FFDom.UB], ib)
       S.add_equation(u - p * (1. - z) * (1. - z), [t, z], [FFDom.LB, FFDom.ALL], ii)
       S.add_output(OpI(u, z), [t], point=[1.])          # the mean of u(1, z)
       return S, p

Each equation is given with the part of each domain it holds on and with its role: the heat equation in the
interior, the two boundary conditions, the initial profile.

Solving it
----------

``setup`` analyses the model and builds the discretisation; ``solve`` takes the values of the inputs by name:

.. code-block:: python

   S, p = rod(OCFESLV)                  # space-time collocation
   S.setup()
   S.solve({p: 0.7})
   print(S.val_function())              # [0.33999630545975956]

Sensitivities
-------------

The derivatives of the outputs with respect to the inputs are computed forward (``solve_fsens``) or by the adjoint
(``solve_asens``), and read the same way:

.. code-block:: python

   S.solve_fsens({p: 0.7})
   print(S.val_function_gradient())     # [[0.48570900779965664]]
   S.solve_asens({p: 0.7})
   print(S.val_function_gradient())     # [[0.48570900779965664]]

The same declaration on another solver
--------------------------------------

``DAESLV`` takes the same declaration and solves it by the method of lines: the model is collocated in space and
the resulting differential-algebraic system integrated in time by IDAS.

.. code-block:: python

   S, p = rod(DAESLV)
   S.setup()
   S.solve_fsens({p: 0.7})
   print(S.val_function())              # [0.34003708437826713]
   print(S.val_function_gradient())     # [[0.4857672632969213]]

The two discretisations agree within 2e-4 on this mesh.

Where to go next
----------------

The notebooks in :doc:`tutorials` introduce one class each, then solve one model by several routes. The classes and
their options are listed in the :doc:`api`.
