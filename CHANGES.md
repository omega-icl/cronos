# Changes

## Unreleased

### A row that reads an input on its own nodes is written on the row's nodes

* **A row's residual came back on an INPUT's nodes, and the rows were written from it as it stood.** The arithmetic on
  collocated values keeps, along a direction two operands share, the grid with more nodes. So a row that reads an input
  with MORE nodes than the states along a direction did not set up, whatever else it reads, on OCFESLV and under the
  method of lines alike (`x' = -x + w(t)`, w on 7 nodes, x on 5: "attempted to emit more residual rows than
  _nCollEqn"); and under the method of lines, where `u_t` goes to the mass matrix, a remainder that reads ONLY an input
  on FEWER nodes did not either (`u_t = w(z)`, `u_t = OpP( w, z )`: "row-count imbalance", 6 values for 15 rows). Both
  loud.
* **Silent:** an input on AS MANY nodes as the states, of another family (states Radau, input Lobatto). The grid of the
  first operand is kept, so a row written with the input first was collocated at the input's nodes: `w - x - x' = 0`
  gave `x(1) = 0.2642407515` and `x' + x - w = 0` gave `0.2642409521`, w = t^2 on 5 nodes each (2e-7, the size of the
  discretisation error here; 5e-7 with Gauss nodes).
* **Now the residual of every row is brought onto the nodes of the equations' collocation** after it is evaluated
  (`OCFEBASE::_on_row_nodes`): its interpolant on each element is evaluated at those nodes, direction by direction --
  interpolated up from fewer nodes, sampled from more. A residual already on them is not touched. The three cases
  above set up and equal the same row with the input declared on the states' nodes (to 1e-12 where both grids hold the
  input exactly), and the order a row is written in no longer matters.
* What this means for an input FINER than the states: the row is the collocation, at the states' nodes, of the
  expression with the input's own interpolant in it. Nothing is gained on the row's order by the extra nodes; the
  input's values between the states' nodes are seen through that interpolant only.
* The entry below says "Not changed, found on the way: under the method of lines a row whose remainder reads ONLY an
  input on its own nodes ... does not set up": it does now.
* Not changed: under the method of lines `u_t = p` (a parameter) and `u_t = 1` are refused by the model's check ("DOMAIN
  VARIABLE z DECLARED BUT NOT USED IN EQUATION"): the remainder reads nothing over z.
* No other driver of the corpora has such a row: a census over 105 drivers of OCFESLV and of the method of lines, the
  24 that give an input its own nodes among them, found every residual on its row's nodes; their outputs are unchanged.
* **Gates:** `OCFE_inpcolloc` (f), 7 checks, 7 failing before; `DAESLV_inputs` G, 6 checks, 5 failing before.


### The derivative of an input in a row

* **A derivative of an INPUT in a row was zero, silently.** The order reduction's chain rule on a first derivative took
  the coordinate and the STATES for its leaves, so a bare `OpP( g, z )` of an input `g(z)` was differentiated as a
  constant, and a product lost the input's part. Measured on OCFESLV: `( g u )' = 0`, `u(0) = 1`, `g = 1 + z` gave
  `u(1) = 1` for 1/2, written `OpP( g*u, z )` or `g*OpP( u, z ) + u*OpP( g, z )`; a row `u - OpP( g, z ) = 0` gave 0; an
  output `OpE( OpP( g, z ), z, .5 )` gave 0 (its auxiliary's row is such a row); `x' = OpP( g, t )` integrated to
  `x(0)`, on OCFESLV (monolithic and marching), ODESLV and DAESLV alike. Under an integral in an output it was right.
* **Now the input is a leaf of that chain rule like a state**, and its bare partial is kept: an ordinary partial of a
  collocated variable, evaluated from the input's own values, on the states' nodes or on its own. The meaning is the
  derivative of the input's interpolant ON EACH ELEMENT: a jump of the input between two elements contributes nothing,
  and an input held piecewise constant along the direction (one value per element) has a zero derivative, for every
  solver (`FFModel::_input_piecewise_constant`).
* **The high-index reduction** differentiated a constraint the same way: `x' = v`, `0 = x - g(t)` gave `x(1) = 0` for
  `g(1)` and `v = 0` on DAESLV, silently. The total derivative now takes the rate of an input that varies along t
  within an element. On OCFESLV that model did not set up, for another reason: the audit of a reduced system counted
  the Jacobian pattern's INPUT columns as unknowns ("not square", one column per input value read). It counts the
  state columns; the model then gives `x = g` and `v = g'` (the derivative of g's interpolant: 5e-4 on 4 x 5 nodes).
* **Refused by name where it cannot be evaluated:** a derivative along t of an input with more than one value per
  element on an INTEGRATOR -- ODESLV, DAESLV, the method of lines -- which hold the input as its interpolant on each
  element and have no rule for that interpolant's derivative ("a row differentiates the input g along t ..."):
  declare the rate as an input of its own, or solve with OCFESLV. This includes the row the reduction derives from a
  constraint that reads such an input. Along a SPACE direction the method of lines evaluates the derivative
  (`u_t = OpP( w, z )`: the model did not set up before).
* Not changed, found on the way: under the method of lines a row whose remainder reads ONLY an input on its own nodes
  (`u_t = w(z)`, with or without a derivative) does not set up -- the row is emitted on the input's nodes.
* **Gates:** `OCFE_inpcolloc` (e), 14 checks, 13 failing before; `DAESLV_inputs` F, 9 checks, 6 failing before.

### Reads after a march: `eval_colloc` reads the arrays it is given

* **After a marching solve `OCFESLV::eval_colloc`, `eval_colloc_deriv` and `terminal_value` read the stored windows of
  that solve, whatever arrays they were given** (a switch the last solve set): twice the states read as the states
  (0.77 off on `x' = -p x`), `terminal_value` of other states the solution's -- and the solver's own steps went through
  the same read (the deferred values, the terminals), which the horizon map of `FFOCFERES` had to switch off around
  its sweep. **An input with its own partition of the evolution direction** (a control on its own nodes) was read in
  its FIRST element at every time (0.02 for 0.22 at t = 0.3). All silent.
* The read of the arrays given is now one function (`_eval_colloc`, `_eval_colloc_deriv`), which the solver's steps
  call, and `eval_colloc` is that read wherever the arrays hold the point: a marching solver holds its evolution
  direction as one window -- after a march the last -- and a point of that window is read from the arrays. A point in
  ANOTHER window of the last march is read from the march's stored windows (`OUTPUT.MARCH_STORE`) when the arrays are
  the march's own -- the last window's as the solve left them (how drivers written before `eval_solution` read the
  whole field: `OCFE_Burger_fixed`, `OCFE_DAE5`), or the stored window's that holds the point -- and is **refused**
  otherwise, by name: other arrays hold no value there. Every read of a march's own result is unchanged, to the bit.
  An input with its own partition is located in it.
* **`eval_solution` after `solve_fsens` / `solve_asens` on a marching solver** threw "No stored solution": the
  sensitivities' march kept no window, and dropped the ones a `solve` had kept. It keeps its own
  (`march_trajectory()` is then that march's).
* The entry below says the horizon map "reads the operands, not the stored trajectory of the last marching solve that
  `eval_colloc` otherwise reads": it no longer needs to (its three switches are gone).
* **Gate:** `OCFE_marching`, "reads after a march" (13 checks; 8 fail before).

### FFOCFERES on a marching solver: the map of the whole horizon; a second setup with a transition

* **`FFOCFERES` on a solver that marches** (`SOLVE.MARCHING`, the default) was the map of ONE window: the template the
  march slides, at whatever position the last solve had left it, with the model's own initial rows -- not the model's
  map, and nothing refused it. Measured: the march IS the full-horizon system solved window by window (the windows'
  states = the monolithic solution to 3e-16 on an ODE, 1.4e-14 on a PDE), and with `OUTPUT.MARCH_STORE` the solver keeps
  every window's states and inputs; but the continuity of window k > 0 is not in `eval()` -- the march imposes it after
  it (`_residual_core`'s override of the initial rows by the previous window's terminals, transitions through the same
  terminals). `eval()` at the march's own solution: residuals 0.27 and 0.67 on a PDE's windows 1 and 2.
* **The map of the whole horizon** (`OCFESLV::n_horizon_sta/inp/eqn/fct`, `n_horizon_eqn_nnz/fct_nnz`, `eval_horizon`
  in double and `FFDep`, `deriv_horizon` pattern and values), which `FFOCFERES` and `FFGradOCFERES` embed. Monolithic:
  the collocation's own (`n_colloc_*`, `eval`, `deriv`), unchanged. Marching: the windows' states and residuals stacked
  as `march_trajectory()` lays them out (`n_march_steps()` blocks); window k's residuals are those the march solves, its
  start taken from window k-1's states through the march's own seam; the outputs accumulated as the march accumulates
  them, the deferred values written from the states. At the march's solution the residuals vanish (1e-15) and the
  outputs are `val_function()`, bit for bit, and equal the monolithic solver's. The inputs are the collocated vector;
  those the march re-samples from their reference at every window are not read from it.
* **The derivative is sparse**: as on a monolithic solver (`FFOCFERES` is a sparse operation: FFGraph's sparse
  external derivative, `FFGradOCFERES` returns the nonzeros), block lower-bidiagonal on the states -- each window's own
  pattern, and its continuity rows on the previous window's states through the terminal weights and a transition's
  linearisation; the outputs on every window they read, directly or through a deferred value. Its pattern is that of
  the finite differences, entry for entry, and its values agree with them to 1e-9.
* The seam step of the march, which `_solve_marching` and `_march_fsens_setup` repeated, is one member
  (`_march_seam`), shared with the horizon map; likewise the LATCH schedule of the deferred values
  (`_march_cap_windows`, four copies) and the terminal weights (`_terminal_weights`, which `terminal_profile` now
  applies). The horizon map reads the operands, not the stored trajectory of the last marching solve that
  `eval_colloc` otherwise reads.
* **A marching solver with a transition, set up a second time** (`setup()` again, or `set_model`), crashed at its next
  solve (a segmentation fault): the transitions' marching maps were built once, on the working DAG that a setup
  replaces. They are rebuilt after every setup.
* Python: `OCFESLV.n_horizon_sta/inp/eqn/fct`; `FFOCFERES` checks its operands against them.
* **Gates:** `OCFE_ffocfe`, its marching section (37 checks: an ODE with outputs along t, a PDE with a transition, both
  policies; the second setup), failing before -- the operation had one window's rows, and the second setup
  crashed; `check_ffocfe.py` C.

### Python: FFModel.set_model

* **`FFModel.set_model(model)`** (new in Python; the C++ call was there): replaces a model by a copy of the DECLARED
  model of another -- a model or a solver (`ODESLV`, `DAESLV`, `OCFESLV`), set up or not: constants and their values,
  domains, states, inputs with their collocation and continuity, equations, outputs and the evolution domain. The
  options are not copied and the copy is not set up. On the same DAG the copy holds the user's own variables; on
  another DAG, copies of them (read them from `var_state`, `var_declared_input`, ...). A model declared once is
  handed to another solver: `OCFE = OCFESLV(G); OCFE.set_model(IVP)`; a declaration made afterwards (`add_domain`
  with another node family or number of nodes) replaces the copied one. A copy that fails raises `RuntimeError`.
  Gate: `check_ffmodel.py` (6 checks).

### FFModel::set_model carries every declaration

* `set_model` copied the declarations member by member and left out transitions, fixed inputs (`fix_input`), the
  side of a point output, coordinate maps, moving meshes and the control registry; the equations' options were
  shared with the source, with `EqnOptions::defines` naming the source's variable. Measured, a copy solved another
  model, silently but for one: a transition lost (2/e became 1/e), an output read on the left of its point
  (7.61 became 3.61), four gradient rows for one control, an integral over the reference coordinate in place of the
  physical one (4 became 1.5), a fixed mesh in place of a moving one -- or, on `OCFESLV`, the rows and states the
  source's setup wrote for its mesh, without the map -- and a role the copy re-resolved changed in the source too.
  A fixed input was refused at the solve ("missing: k").
* **One traversal of every variable the declarations hold** (`FFModel::_usr_remap`), which `set_model` goes
  through twice: to collect the variables imported into the copy's user DAG, then to rebind them. The copy is the
  source's declarations, its control registry, and options of its own; what the source's setup wrote for its moving
  meshes is taken out, as its own next setup would -- from Python too (`FFModel.set_model`, above).
  `UsrData::clear_model` clears the fixed inputs and the input collocation, which it kept.
* **Gate:** `DAESLV_setmodel` (new, 9 checks; none passes without the change): A-D on `ODESLV`, E-F on `DAESLV`,
  F2 on `OCFESLV`, G the options. `OCFE_setmodel` and `OCFE_ffmodel` are unchanged.

### Python: FFDom defaults to Legendre-Gauss-Radau nodes, as MC++

* `FFDom( lo, up, n_elem )` and the two other constructors take Legendre-Gauss-Radau nodes (`FFDom.LGR`) when no type
  is given, as MC++'s constructors do from the same date (they took `LG`, while a default-constructed domain has
  `LGR`). **Source change** for a domain declared without a type that is collocated (`OCFESLV`, an input's own
  collocation): give `FFDom.LG` to keep Gauss nodes. Measured: nothing in the drivers, the checks or the tutorials
  moves -- every domain declared without a type there is an integrator's (`ODESLV`, `DAESLV`).
* **Requires** the MC++ change (`FFDom`'s constructors default to `LGR`); without it C++ and Python differ.

### MC++ 5.2.0

* CRONOS is built against MC++ 5.2.0 and requires `pymcpp~=5.2.0` (`MCPP_REF` in the wheel workflow, the three
  `pymcpp` pins in `pyproject.toml`). 5.2.0 is a minor release of MC++: `FFOp` has four more virtual functions,
  and the `cronos` module must be rebuilt against it; it refuses to import next to a `pymcpp` 5.1. No source
  change in CRONOS: the Python checks and the DAESLV and OCFESLV drivers give the same results as against 5.1.1.

### Block decompositions: ffblock.hpp, HSL optional

* **New header `ffblock.hpp`** (`mc::FFBLOCK`), formerly MC++'s `mchsl.hpp` (`mc::FFHSL`), which MC++ no longer
  ships. It computes the block lower-triangular form of a square system (`block_triangular`) and a bordered
  lower-triangular form of a rectangular one (`bordered_triangular`), from the sparsity of an `FFGraph`.
* **Backends:** HSL MC21/MC13 and MC33 under `CRONOS__WITH_HSL` (licensed); otherwise SuiteSparse BTF
  (LGPL-2.1-or-later), so a build without HSL -- the Python wheels -- has them too. The MC33 call skips null rows and
  columns, which MC33 could place among the non-null ones.
* **Build:** the CMake option `ENABLE_HSL` becomes `CRONOS_WITH_HSL` (the old name is still accepted, with a warning)
  and defines `CRONOS__WITH_HSL` instead of `MC__USE_HSL`; `HSL_ROOT` is searched for MC13/MC21/MC33. Without HSL,
  SuiteSparse BTF is found and linked (`-lbtf` in `makeoptions.mk`). `ffblock.hpp` is installed, and `test/BLOCK`
  is built and registered with CTest under `ENABLE_EXAMPLES`.

### CMake: a relative CUSTOM_PYTHON_PATH

* **`CUSTOM_PYTHON_PATH` is a cache entry of type PATH** (it was STRING): a relative path given on the command line
  (`-DCUSTOM_PYTHON_PATH=../.venv`) is stored absolute. Left relative, it was read from the build directory when the
  build regenerated its files after a change of `CMakeLists.txt`, and the build stopped with
  "CUSTOM_PYTHON_PATH='...' does not exist". A build directory configured before this change recovers at its next
  regeneration: the relative value is resolved against the source directory, then the build directory.

### FFODESLV / FFDAESLV on mc::FFHOME: one solver per DAG, options per operation, pSolver()

* **`FFDE<SOLVER>` and `FFGradDE<SOLVER>` derive from `mc::FFHOME<SOLVER, FFDE_OPTIONS<SOLVER>>`** (MC++ 5.2.0,
  `ffhome.hpp`): the solver has one home per DAG -- the copy made for that DAG (`COPY`) or the solver given
  (`SHALLOW`, `TRANSFER`) -- shared by every operation on it there. The gradient operation joins the home of the
  operation it differentiates: it integrates with the same solver, where it held a copy of its own, set up again at
  each differentiation (three set-ups for an insertion, a forward and a backward differentiation; now one).
* **Options per operation, not per class** (source change). `FFODESLV::options` / `FFDAESLV::options` were static;
  `options` is now a member of the handle: `FFODESLV Op; ... Op( maps, &IVP ); Op.options.SYMDIFF = ...;`. They are
  the options of the solver's home in the DAG: changed after the insertion, they change every operation on that
  solver in that DAG, the gradient included, from the next evaluation or differentiation; two operations in one DAG
  may have different ones. A handle that inserts a solver which another handle inserted first reaches its options
  with `home_options()`. In Python: `op.options` on the handle (`op = FFODESLV()`), no longer `FFODESLV.options`.
* **`pSolver()`** replaces `pODESLV()`, on `FFDE` and `FFGradDE`: the solver of the operation in the DAG -- under
  `COPY`, the copy. `FFOCFERES`, `FFGradOCFERES` and `FFOCFESLV` have `pSolver()` for `pOCFESLV()` (a rename only:
  these operations are otherwise as they were).
* **`BASE_DE::uid()`**: the stamp of the content of a solver -- its model as set up and the sensitivity directions of
  its registered controls -- by which a DAG that holds a copy finds it again. An embedding repeated with the same
  solver and the same map 1 is the same operation on the same copy; a one-map and a two-map embedding, or a `COPY`
  and a `SHALLOW` one, of the same solver stay different operations.
* **`FFODESLV::dag_options( &DAG )`** (`FFDAESLV` likewise; Python: `FFODESLV.dag_options(dag)`): the options of the
  operations of the class in a DAG, one entry per set of options -- for a library that receives a DAG and does not
  hold the handles that built it. The call is `mc::FFHOME`'s (MC++, `ffhome.hpp`: `FFHOME<O, OPT>::dag_options`),
  inherited: CRONOS needs an MC++ that has it. A DAG made by `FFGraph::insert` has its own options, copies of the source's, so such
  a library sets `SYMDIFF` there for a first, symbolic differentiation and clears it for the next without touching
  the user's operations (where the static options were shared by every DAG).
* **Another DAG** (`FFGraph::insert`, the per-thread copies of `veval`): each DAG has its own copy of the solver, one
  for the value and the gradient operation (two before). A `SHALLOW` solver is copied there as before.
* **Gates:** `ODESLV_test10` (the gradient operation's solver is the value operation's; a second handle finds the
  same operation and copy; two operations in one DAG, one differentiated numerically and one symbolically by the
  options of their own handles, set after the insertion; a library's DAG: options reached with `dag_options`, first
  derivative symbolic, second numeric), `check_ffodeslv.py`, `check_ffdaeslv.py` (G).

### FFOCFESLV / FFOCFERES on mc::FFHOME: one solver per DAG, options per operation

* **`FFOCFESLV`, `FFGradOCFESLV`, `FFOCFERES` and `FFGradOCFERES` derive from `mc::FFHOME<OCFESLV, FFOCFE_OPTIONS>`**,
  as `FFODESLV` / `FFDAESLV` do: the solver has one home per DAG -- the copy made for that DAG (`COPY`) or the solver
  given (`SHALLOW`, `TRANSFER`) -- shared by every operation on it there. The Jacobian operations join the home of
  the operation they differentiate: they solve with the same solver, where under `COPY` each held a deep copy of its
  own. The operation of a symbolic differentiation (`SYMDIFF`, `FFOCFESLV`) has a home derived from its parent's.
* **Options per operation, not per class** (source change). `FFBaseOCFE::options` (`FFOCFESLV::options`,
  `FFOCFERES::options`) was static; `options` is now a member of the handle: `FFOCFESLV Op; ... Op( maps, &OC );
  Op.options.GRADIENT = ...;`, changed after the insertion too. In Python: `op.options` on the handle
  (`op = FFOCFESLV()` or `FFOCFERES()`), no longer `FFOCFESLV.options`. `FFOCFESLV::dag_options( &DAG )` (`mc::FFHOME`'s;
  Python `FFOCFESLV.dag_options(dag)`) gives the options of the collocation operations of a DAG without a handle.
* **`pSolver()`** is the solver of the home, for the four operations. `FFOp::data` is that solver too -- under
  `COPY` the DAG's copy, no longer the address of the solver given (source change for code that compared `data`
  across DAGs: compare `pSolver()->uid()`).
* **`OCFESLV::uid()`**: the stamp of the content of a solver -- its model as set up and its registered controls --
  kept by `deep_copy_from`, by which a DAG that holds a copy finds it again: an embedding repeated with the same
  solver and maps is the same operation on the same copy; another split of the maps, or `SHALLOW`, is another one.
* **Another DAG** (`FFGraph::insert`, the per-thread copies of `veval`): each DAG has its own copy of the solver, one
  for an operation and its Jacobian. A `SHALLOW` solver is copied there as before. A copy that fails (a solver that
  is not set up) is refused with an error, where it gave an empty solver.
* **`FFOCFERES` does not read `options.SYMDIFF`**: its derivative is the numeric one, through `FFGradOCFERES`,
  whatever the option holds (it threw "Symbolic differentiation not yet implemented"; the option belongs to the home
  and is `FFOCFESLV`'s). Gate: `OCFE_ffocfe`.
* **Gates:** `OCFE_parallel` (in the source DAG the Jacobian operation's solver is the residual operation's, a copy
  under `COPY`, the user's under `SHALLOW`; every copied DAG its own solver with the stamp of the source),
  `OCFE_symdiff1` (4) (`FFOCFESLV`: the same for the reduced Jacobian; a second handle finds the same operation and
  copy; two operations in one DAG, one differentiated symbolically and one numerically by the options of their own
  handles; `dag_options`), `check_ffocfe.py`.

### FFMOLRES on mc::FFHOME: one solver per DAG, a COPY that copies

* **`FFMOLRES`, `FFGradMOLRES` and `FFTanMOLRES` derive from `mc::FFHOME<OCFEMOL>`** through a base `FFBaseMOL`
  (`ffocfemol.hpp`), as the integrators' and the collocation operations do: the solver has one home per DAG, shared
  by the residual and the outputs on whichever operands and by the gradient and tangent operations, which join the
  home of the operation they differentiate. The operations have no options.
* **`pSolver()`** replaces `solver()` (source change). `FFMOLRES::Policy` is `FFBaseMOL::POLICY_TYPE`; the
  enumerators (`FFMOLRES::SHALLOW`, `COPY`, `TRANSFER`, `RESIDUAL`, `OUTPUTS`) are unchanged.
* **`COPY` copies** (it took the pointer given, and deleted it with the operation -- what `TRANSFER` does). The DAG
  holds a solver of its own, made by **`OCFEMOL::copy_from( src )`**: a new solver on the DAG of `src`, with its
  options and declarations, set up -- the same semi-discrete system, the residual equal to the bit, at the cost of
  one setup. **`OCFEMOL::uid()`** is the stamp of a solver's content, drawn by each `setup()` and kept by a copy:
  a `COPY` insertion repeated with the same content finds the solver the DAG holds; a solver set up again is another.
* **Another DAG** (`FFGraph::insert`): a solver that its home owns (`COPY`, `TRANSFER`) is copied for that DAG, where
  the operation referred to the solver the first DAG owned; a `SHALLOW` solver is shared with it, as before.
* **Gate:** `DAESLV_molsetup` L (113 checks, was 102). The method of lines of `DAESLV` (`declare_semidiscrete`,
  `SHALLOW` on the integrator's own solver) is unchanged.

### OCFESLV: an output that is not a sum of integrals of one kind

* `OCFESLV` evaluates an output's whole expression on each element of the directions it integrates and sums the
  values. That is exact for a sum of integrals of one kind (the same directions, under the same reductions along
  the evolution direction), up to constants and parameters -- and for nothing else. Measured, all silent:
  a remainder is added on every element (`2 * OpI( OpI( u, t ), z ) + 1` = the right value + 3 on four elements;
  `OpE( 2 * OpI( u, z ) + 1, t, 1 )`; a steady `2 * OpI( u, z ) + 1`; an evaluation beside an integral,
  `OpI( u, z ) + OpE( u, z, 0.3 )`); a function is taken of each element's integral (`sqr( OpI( OpI( u, t ), z ) )`:
  0.106, 0.053, 0.027 at 2, 4, 8 elements for 0.370); integrals of two kinds lose one
  (`OpE( OpI( u, z ), t, 1 ) + OpI( OpI( u, t ), z )`); under marching an integral over the evolution direction and
  space times a value reduced along it is summed window by window with that value as it then stands. The lift of
  9 Nov made a hidden state of a spatial reduction the output is not AFFINE in; it left the affine cases, did not
  see an integral over the evolution direction and space, and lifted a spatial integral of values reduced along
  the evolution direction into a row that held them -- refused as "equation #5", a row the user did not write.
* **The lift's test is what the assembly sums exactly** (`OCFEBASE::_sums_exactly`), not affinity alone: anything
  else in-solve is lifted. **An integral over the evolution direction and space** is a candidate: where the output is
  not such a sum it becomes `OpI( J, t )`, J the hidden state of its spatial integral at every time, which
  `FFModel` defers -- the output is then a function of values reduced along the evolution direction, in a monolithic
  and in a marching solve alike. A reduction in space of an expression that holds a reduction along the evolution
  direction is never lifted: it exists after the solve only.
* **An output composed over its reductions** (`OCFEBASE::t_FctCompose`): an output that is not such a sum, whose
  reductions do not involve the evolution direction and which reads nothing else distributed -- the integral over
  space of a function of a profile reduced along the evolution direction, plus or inside anything -- is evaluated
  in two steps: each outermost reduction a part of its own, summed over ITS elements; then the output's function
  once over the parts' values. In every arithmetic the outputs are evaluated in, so the Jacobians, the
  sensitivities and the dependencies follow. `C + K`, `exp( C )`, `C / B`, `C * K` with
  `C = OpI( sqr( OpI( u, t ) ), z )` are now the sum, the function, the ratio and the product of their parts'
  values, monolithic = marching; forward = adjoint = central differences.
* Unchanged, to the last digit: an output that is an integral, a constant or a parameter times one, a sum of
  integrals of one kind, and everything the lift already took.
* **A value reduced along the evolution direction and distributed over space is written, at a node two elements
  share, from each copy's own element** (`OCFESLV::_fill_captures`, `_fill_capture_sens`, by `sample_input`'s
  own-element rule). Written from one element for both copies, the value was the same on a continuous state, but
  it was not the map whose transpose the adjoint applies: the derivative of an output over such a value through
  `deferred_value_weights()` -- `FFOCFERES`'s output rows since the entry "FFOCFERES: the derivative of an output
  with a reduction along the evolution direction" below -- had HALF the weight on each copy of the shared node where
  finite differences have it all on one (`OpI( sqr( OpI( u, t ) ), z )`: 1.5e-2 from central differences; a value
  not distributed over space was right, and so were the solver's own gradients). That entry's claim did not hold
  for such outputs; it does now (2e-10).
* **`DAESLV` (method of lines): a spatial part may read more than its reductions.** The function of a nested
  reduction in space times a parameter, plus the state `FFModel` makes of an evaluation in space, or with the
  evolution variable -- `OpE( sqr( OpI( u, z ) ) * p, t, T )`, `OpE( OpI( u, z ) + OpE( u, z, 0.3 ), t, T )`,
  `OpE( OpI( u, z ) * exp( -t ) + t, t, T )` -- threw from setup ("Subgraph evaluation failed -- missing variable
  p / Evz_u / t"). Each such leaf is a scalar part of its own (`OCFEMOL::_split_output_time`).
* **Gates:** `OCFE_capture_nested` [7], [8] (52 checks, was 25; 21 failed before): on `x = z t`, marching and
  monolithic, the function, the affine remainder and the product of the integral over t and space, the remainder
  and the sum of two kinds under an evaluation at a time, and the outputs composed over the spatial integral of a
  squared profile; a steady remainder and an evaluation beside an integral. `OCFE_ffocfe` (7 more checks): the
  output rows over a profile (2 failed before: 1e-2 from central differences) and the composed rows (their model
  did not set up), forward and reverse.
  `DAESLV_moltime` (J) (54 checks, was 50; 4 failed before: setup threw). `check_ocfeslv.py` (60 checks, was 56),
  `check_daeslv_mol.py` (85, was 84).

### Outputs: an operation in space of a reduction along the evolution direction (FFModel, OCFESLV, DAESLV)

* An output's integral over the evolution direction, or its value at a time, is a value written AFTER the solve (a
  deferred value). An operation in space applied to it -- `OpE( OpI( u, t ), z, 0.3 )`, the evaluation at a point
  of a profile integrated over time -- was made a row of the solve reading that value. `OCFESLV` returned 0 from a
  monolithic solve, and under marching the integral over every window but the last (0.230 for 0.459 on two windows,
  first order in the window), with a zero gradient in both; `OpE( exp( OpE( u, t, 0.4 ) ), z, 0.3 )` gave
  `exp( 0 )`; a derivative in space of such a value failed in setup with a message on an auxiliary's domain. `DAESLV`
  refused them ("it gives no time"). The forms with the operation in space written inside were right.
* **The operation in space is moved inside the reduction** by `FFModel::setup`, before the outputs are reduced. An
  evaluation at a point commutes with the integral over the evolution direction, with the evaluation at a time and
  with pointwise algebra: `OpE( f( R_t[a], q(z), z ), z, z0 ) = f( R_t[ OpE( a, z, z0 ) ], q(z0), z0 )`. A derivative
  in space applied directly to such a reduction commutes with it: `OpP( R_t[a], z ) = R_t[ OpP( a, z ) ]`. The model
  set up is the one of the commuted form, on every solver: the same value to the last digit, the same gradients.
* **What cannot be moved is refused by name**: no row may read a deferred value -- the rule the user's equations
  already met (`_check_equation_reductions`), now checked on the rows setup writes for an output too. A derivative in
  space of an EXPRESSION of such a value, `OpP( sqr( OpI( u, t ) ), z )`, is the case left; the message names the
  value and the remedy, the status is `CAPTURE_NESTED_REFUSED` (its text covers both cases).
* An integral over space of an expression of such values, `OpI( sqr( OpI( u, t ) ), z )`, is not moved: it is
  evaluated after the solve, once they are written -- as `OCFESLV` did. **`DAESLV` (method of lines) now takes it**:
  it failed in setup (a profile's source declared as a scalar part: "VARIABLE DOMAIN u INCONSISTENT WITH OUTPUT
  DOMAINS ()"). A value reduced in t and distributed over space is one scalar reduction in t per degree of freedom of
  its input (`OCFEMOL::deferred_parts()`, the source evaluated at that node), and each reduction in space of such
  values is an output row read AT them (`OCFEMOL::t_OutputTime::dsp`, `deferred_layout()`): the outputs' operation
  applied to the deferred values in their slots, a function of reductions and parameters that the integrator
  evaluates and differentiates after the horizon. Several profiles, the coordinate, a scalar reduction and a
  parameter may stand under the integral.
* **`DAESLV`: a function of reductions may read a parameter** (`p * OpI( OpE( u, z, 0.3 ), t )`): a declared input
  with no time. It was refused under the method of lines ("also reads p directly") where `ODESLV` and a pointwise
  `DAESLV` took it.
* On `OCFESLV` an output is assembled element by element at its root, so an integral over space -- or over space
  and the evolution direction -- was right as the output itself or times a constant, and wrong inside anything
  else; `DAESLV` was right on these. Closed by the entry above ("an output that is not a sum of integrals of one
  kind").
* **Gates:** `OCFE_capture_nested` [5], [6] (25 checks, was 11; 7 failed before): on `x = z t`, marching and
  monolithic, the evaluation in space of an integral over t and of a function of a value at a time, the derivative in
  space of an integral over t, the integral over space of a squared profile, and the refusal with its status.
  `DAESLV_moltime` (I) (50 checks, was 46; 4 failed before: no output set up): six outputs on a manufactured field
  exact on the mesh -- values and forward gradients against closed forms to 1e-10, adjoint to 1e-7.
  `check_daeslv_mol.py` (K) (84 checks, was 80).

### FFOCFERES: the derivative of an output with a reduction along the evolution direction

* An output's evaluation at a time, or its integral over the evolution direction, is held in an input that setup
  creates (`Evt_x_L`, `Intt_x_Q`) and that a monolithic `OCFESLV::eval` writes from the states before it evaluates
  the outputs. The VALUE of such an output row of `FFOCFERES` was a function of the states; its DERIVATIVE was
  d f/d(that input) in the input's column and nothing on the states. For `x(1)`: 1 on `Evt_x_L` where finite
  differences have 1 on the last state; for an integral over time: 1 on `Intt_x_Q` where they have the quadrature
  weights on every state -- in every mode (forward, reverse, the Jacobian operation `FFGradOCFERES`), and in the
  dependencies. The residual rows were right, and so were the solver's own gradients (`solve_fsens`, `solve_asens`,
  `FFOCFESLV`), which add that chain themselves.
* **`OCFESLV::deriv( nnz, colnz )`, `OCFESLV::deriv( gradeqn, gradfct, var, inp, cst )` and `n_colloc_fct_nnz()`**
  are the derivative of what `eval( eqn, fct, var, inp, cst )` computes -- what `FFOCFERES` reads. Where `eval`
  writes such values from the states (a monolithic solver), the output rows now carry d f/d(value) to the states'
  columns through the value's weights (the interpolation at the time, the quadrature of the integral: constants),
  and the created input has no column. `OCFESLV::eval` in `FFDep` arithmetic gives the same dependencies. The split
  `deriv` (11 arguments) is not changed: it returns d f/d(value) in the input's column, as the solver's own
  sensitivities read it. `FFOCFERES` and `FFGradOCFERES` themselves are not changed.
* **`OCFESLV::deferred_value_weights()`** (new): for each DOF of such an input, the states it is written from and
  their weights.
* **Source change** for a caller of the two all-row entries on a model with such outputs: the output rows have other
  columns, and another count.
* `FFOCFERES` on a solver set up with `SOLVE.MARCHING` on is not this map: the solver's layout is then one element of
  the evolution direction, whose position the last solve leaves behind, and the output rows return the created
  inputs as given. Set `SOLVE.MARCHING = false` before `setup()`; nothing refuses it yet.
* **Gates:** `OCFE_ffocfe` (21 checks, was 15: outputs x(1), x(0.25), int x dt, p x(1)^2 -- the forward and
  the reverse derivative of every row against central differences, no derivative with respect to the created inputs,
  the dependencies; 4 failed before); `check_ffocfe.py` (25 checks, was 22: the whole Jacobian against central
  differences, where one column the output does not read was compared).

### OCFESLV: Gauss nodes along the evolution direction in a monolithic solve

* On Gauss nodes (`FFDom::LG`, the family `FFDom`'s constructors default to) an element has no node at its start. The
  row that ties each element to the previous one along the evolution direction -- the element-start row of the causal
  time discretisation, and its form at a transition -- set the element's FIRST NODE to the previous element's end
  value, where it is the state AT the element start that is continuous. Every interior element boundary lost the
  offset of that node, and a monolithic solve did not converge as elements were added: `x' = -x` on 4 nodes, the error
  of x(1) from 2 to 32 elements 1.3e-2, 2.0e-2, 2.3e-2, 2.5e-2, 2.6e-2. The row is now written on the trace at the
  element start where the family has no node there: 1.4e-4, 1.9e-5, 2.6e-6, 3.4e-7, 4.3e-8, the marching solve's
  values, which were right. Radau, Lobatto and Chebyshev-Lobatto elements have that node, and their rows are the same
  to the last digit. `FFOCFERES` on such a solver follows.
* **Gate:** `OCFE_causal` section 8 (12 checks, was 7; 4 failed before): monolithic = marching on Gauss nodes for
  `x' = -x`, across a transition at an element start, and for the driver's diffusion model.

### The preflight of a model is linear in the operations of a row (FFModel)

* `FFModel::_check_model` -- the check of the declared model that every `setup()` runs first: OCFESLV, ODESLV, DAESLV,
  and under the method of lines the semi-discrete model DAESLV integrates -- searched, for EACH variable a row reads,
  every later operation of the row for the integrals and evaluations that consume the variable's directions. A row
  of a semi-discrete model reads all n states through the one collocated residual: n^3 type comparisons for the model
  (8.6e9 at 2048 unknowns), which was most of the time of a setup in two or three space directions. The directions
  consumed after each operation are now accumulated in ONE backward pass over the row; the sets are the same, and so
  are the verdicts and the messages.
* Measured on one pinned core: `DAESLV_molnatural` 394 -> 110 s, its output identical line by line (its 3-D section
  186 -> 31 s), `DAESLV_molgate` 40 -> 18 s, `DAESLV_molburger_move` 72 -> 35 s; the 23 method-of-lines drivers
  together 1374 -> 958 s. What is left of such a setup is spread over the structural analyses of the semi-discrete
  model; the integration is about an eighth of `DAESLV_molnatural`.
* **Gate:** `DAESLV_molsetup` M (116 checks, was 113): an operation defined in the driver counts how often the
  preflight asks it its type (`FFOp::sameid`), on rows that each read all n states through it -- 4 times per row for
  20 and for 80 states; it was 42 and 162 (2 of the 3 checks failed before).

### DAESLV: the sensitivities run over the registered controls

* **`DAESLV::val_function_gradient()` has one row per sensitivity direction** -- `sensitivity_index()`: the registered
  controls' DOFs in the control vector's order, `n_control_dof()` rows; every parameter where none is registered --
  after `solve_fsens` and after `solve_asens`, as ODESLV's and as documented. It returned one row per parameter, in
  parameter order, whatever was registered (results change with a strict subset registered). What read it in the
  control vector's layout then took another parameter's derivatives where the registered set was not a leading block
  of the parameters: `val_function_gradient( control )`, and the DAG operation `FFDAESLV` with two maps under `COPY`
  (map 1 = `{x10}` or `{TF, u}` on the gate's model: relative errors 0.9 and 8.8, no error raised).
* **The forward pass integrates one sensitivity system per direction**, not per parameter: `val_state_sensitivity()`,
  the quadrature sensitivities and `results_fsens` are per direction. One direction registered of 24 parameters:
  33 -> 6 ms on a 40-state DAE, what the same solve costs with that input alone declared; nothing registered:
  unchanged, in cost and in every digit. The adjoint's backward pass is unchanged; its columns are selected.
* With no control registered and a model distributed in space, `sensitivity_index()` is the declared DOFs' order (the
  rows' order, as before), no longer the working parameters' (`BASE_DE::_sensitivity_default`).
* **Gates:** `DAESLV_registry` (new, 21 checks: `{TF, x10}`, `{TF, u}`, `{x10}`, `{u}` against the all-parameter
  reference, forward, adjoint, by control, the number of systems integrated; `FFDAESLV` with map 1 a subset; 15 failed
  before), `check_daeslv` (65, was 61).

### ODESLV: the adjoint with an input over time and explicit initial conditions

* `ODESLV::solve_asens` returned `NORMAL` with a NaN gradient for a model with an input declared over the evolution
  direction, explicit initial conditions and a right-hand side not finite at a zero state (`x' = u(t)/x`): the
  adjoint took its initial chain from the start system (`ic_sens`), which the forward pass does not solve -- nor bind
  -- for explicit initial conditions (`INITIAL.BYPASS_EXPLICIT`), and read it at a zero state. Right-hand sides finite
  there were unaffected (the chain is zero from any finite point). The chain now follows what the forward pass did
  (`ODESLV_BASE::_ic_start_solved`): the divided form's own derivative where the start system was not solved.
  `GRADIENT = AUTO` on `FFODESLV` is safe again on such models. DAESLV, which always solves its start, was right.
* **Gate:** `ODESLV_icsens` (22 checks, was 10: `x' = u(t)/x` on one and two elements, the start system bypassed and
  solved, forward and adjoint against the closed form; 3 failed before).

### The solution read at a point: eval_solution on DAESLV, the physical coordinate on a moving mesh

* **`DAESLV_IDAS::eval_solution( state, pt [, side, reference_frame] )`**, the call `OCFESLV` has. `pt` holds the time
  -- one the solve kept: a stage time, or a record (`OUTPUT.RESRECORD`) -- and, for a state distributed in space
  (the method of lines), its spatial coordinates: the field is interpolated on its element, as the collocation
  defines it there. A lumped state (an element boundary of a moving mesh, from `moving_mesh( x )`) takes the time
  alone. `side`, per direction: along the evolution direction the state before (`FFDom::MINUS`, the default) or
  after a stop -- a transition, a restart; in space the element at an element boundary. A pointwise model is read
  the same way. Until now a solution under the method of lines was read from `val_state()` through
  `semidiscrete_nodes()` / `OCFEMOL::field_columns()`, at the nodes only.
* **Along a direction that has a map** (`set_moving_mesh`, `set_coordinate_map`) **the coordinate is the physical
  one**, on both solvers: the point is where the solution is asked, as on a fixed mesh. The reference coordinate is
  found by inverting the map at that time (`OCFEBASE::_map_invert`): the element by bisection over the images of the
  element boundaries, the point inside it by a bracketed secant -- exact in one step for a moving mesh's map, which is
  affine in an element; a map that is an expression or a field is evaluated through the solution it reads.
  `reference_frame = true` reads the coordinate as the reference one instead: the declared one, where the nodes stay.
  **`OCFESLV::eval_solution` read the coordinate as the reference one, silently**: on Burgers at `eps = 1e-2` with a
  moving mesh that is 0.5 to 0.9 away from the solution at a given `x`. No driver or check read a mapped direction
  through it (they use `eval_colloc`, which stays the collocation's own read, in its own coordinates).
* **`eval_coordinate_map( x, pt )`** (both solvers): where the reference point `pt` of the moving direction `x` is --
  the position of a node declared at `pt[x]`. **`val_time()`** (DAESLV, ODESLV): the stage times as `setup()` made them from
  the model, one per row of `val_state()` after a solve that reached the end (a solve that stopped early has fewer
  rows; `eval_solution` at a stage time it did not reach is refused by name). The records between them
  (`OUTPUT.RESRECORD`) keep their place: `results_solve`, with their times.
* **Refused by name** (`std::invalid_argument`; `ValueError` in Python): a time the solve did not keep -- the message
  gives the two nearest; the solution between them is the integrator's and is not stored: record it --, a variable
  that is not a state, a point outside the direction or outside its image by the map. Under the method of lines an
  input is not read (its values are the solve's), so a map that reads an input is not inverted by DAESLV; OCFESLV
  reads inputs as before.
* **Python:** `DAESLV.eval_solution`, `eval_coordinate_map`, `val_time`; `OCFESLV.eval_solution( ...,
  reference_frame )`, `eval_coordinate_map`; `ODESLV.val_time`. The retrieval of the `MovingMesh_tutorial` notebook
  (`val_state`, `semidiscrete_nodes`, `moving_mesh`, the nodes placed by hand from the boundaries) becomes
  `S.eval_solution( u, { t: tk, x: xv } )` on any grid of `x`, and `S.eval_solution( s, { t: tk } )` for a boundary.
  **`OCFESLV.march_grid` and `OCFESLV.march_trajectory` are bound**: the docstring of `eval_solution` was closed with
  `")` for `)doc")` and ran over their two definitions, so neither existed in the module.
* **One implementation of the interpolation:** `OCFEBASE::_lagrange_collapse` (a tensor block of nodal values
  collapsed one direction at a time), shared by `OCFESLV::eval_colloc` -- the same operations as before -- and
  `OCFEMOL::eval_state`, the semi-discretisation's read.
* **Measured** (Burgers, 10 x 8 Lobatto nodes, `CLOSURE_GALERKIN`): at the image of each node the read is the nodal
  value to 1e-14 (moving mesh, an analytic map `x = xi + a t xi (1 - xi)`, a map that is a field); the analytic map
  and its inverse against their closed forms to 3e-14; on 201 uniform `x` at `eps = 5e-2` the error is 3.3e-8 (fixed
  mesh), 1.8e-8 (analytic map), 1.1e-8 (moving mesh) -- the element's interpolant: the nodal values are 15 to 40
  times closer --, and at `eps = 1e-2` on the moving mesh 4e-6 for a nodal error of 9e-7; OCFESLV (10 x 6 Radau nodes
  in `t`) against the method of lines at the same physical points: 2.7e-6 and 8.9e-8, its time error. A call costs
  0.7 microsecond on a fixed mesh, 25 on the 10-element moving mesh (the map's expression is evaluated about ten
  times), 5 on the analytic map; OCFESLV 65 and 5.
* **Gates:** `DAESLV_molmove` (F) (33 checks; was 18), `DAESLV_trans` A (the two sides of a stop; 25, was 22),
  `DAESLV_molburger_move` (G) (a map that is a field; 21, was 20), `check_daeslv_mol` (J) (80, was 66).

### The Newton solver of the initialisations evaluates a residual once at a point (ODESLV, DAESLV; OCFESLV under KINSOL)

* **The whole-system solve that ends an initialisation.** After the levels (`INITIAL.DECOMPOSITION =
  BLOCK_TRIANGULAR`), and as the whole of the solve under `MONOLITHIC`, `BASE_DE::_ic_solve` calls
  `BASE_KINSOL::solve` on the whole system. That call is three things in a row: the residual at the starting point
  (already at the root?); KINSOL to `FTOL`, which from the levels' point returns at once in 120 of 135 initialisations
  of DAESLV_molburger_elem (in the other 15 KINSOL, which accepts a starting point only at 0.01 `FTOL`, takes one
  step); and THE POLISH, where the integrator's tolerances are passed (DAESLV passes them): a second KINSOL iteration
  stopped by the Newton correction in the integrator's error weights (`WSTEPTOL`; IDACalcIC's test), then the residual
  at the polished point for acceptance. The polish is one Newton step in every one of the 135 initialisations, by
  levels and as one system alike -- one Jacobian, the "one Jacobian sweep per initialisation" of the entry below --
  and moves the point by at most 0.03 of a tolerance unit: it confirms. It is the test itself (a Newton correction
  needs the Jacobian), and it is not a cost of the decomposition: Jacobians per initialisation 2.68 by levels (1.57 in
  the levels' own iterations, 1.11 in this solve), 2.84 as one system. What by levels costs over one system is the
  evaluations of its scalar blocks.
* **A residual is evaluated once at a point.** Counted in that solve: the starting point is evaluated three times (the
  test, KINSOL's first evaluation, KINSOL's again when the polish restarts it there) and the polished point twice
  (KINSOL's, the acceptance); a level's own KINSOL solve evaluates its start twice. In DAESLV_molburger_elem 564 of
  the 1271 residual sweeps of the initialisations by levels were at the point of the sweep before (3.0 per whole
  solve, 1.0 per level solve), and 405 of 923 as one system. `BASE_KINSOL::solve` now keeps its last residual
  evaluation and returns it when the residual is asked again at the same point, bit for bit; a failed evaluation is
  not kept. Measured side by side on pinned cores: the 135 initialisations 10.51 -> 9.06 s by levels (-14%) and 7.53
  -> 6.63 s as one system (-12%), every printed line and IDAS counter unchanged. The caller's callback is called less
  often: OCFESLV under `SOLVE.NLSOLVER = KINSOL` counts one residual fewer per solve in its `[solve-cost]` line.
* **The dense Jacobian's buffer for a dense solve only**: n x n zeros were allocated for every solve, sparse ones
  included (327 MB at the 6398 unknowns of DAESLV_scaling's largest start system). With the change above, the sparse
  DAE solve as one system at N = 800 takes 0.92 / 0.88 s for 0.97 / 0.96 s.
* **Tried and not kept** (a switch in a scratch tree): with a polish asked, a start that already meets `FTOL` sent
  straight to the polish. Of the 15 extra Jacobians it saves 8 (seven polishes then take two iterations), the
  initialisations take as long (9.13 for 9.06 s), and results move (one printed step count, 422 -> 417).
* **DAESLV_scaling instrumented** (its dense DAE solve at N = 800 as one system 28 s on his machine, 8 s by levels).
  As one system the driver's 12 initialisations take 15.7 s of its 23.7 s of solves, of which 15.3 s inside KINSOL and
  outside CRONOS's callbacks (82 residuals and 34 Jacobians: 0.29 s): the dense LU of the start systems, three per
  dense solve (two iterations to `FTOL`, the polish). By levels every block is a scalar whose row is affine: each is
  solved by one division, the whole system's residual is then EXACTLY zero, the solve returns at its first test -- no
  Jacobian, no factorisation, no polish: 0.16 s for the 12. What is left of the dense DAE solve (5.7 s in the sandbox)
  is the integration.
* **Gate:** `DAESLV_icblocks` (M) (33 checks; was 31): 0 = y1^2 - 4, 0 = y2 - y1 from (3, 0) with the polish -- 6
  residual evaluations for 5 iterations, none at the point of the one before; without the change 9, three of them
  repeats, and the check fails. (L)'s residual sweeps: 7 and 10 by levels (were 10 and 13), 5 as one system (was 8).
* **Sandbox sweep, ODESLV (34) and DAESLV (45 drivers), with and without `CRONOS_IC_DECOMPOSITION = MONOLITHIC`:** the
  same exits; 64 and 65 of 79 outputs byte-identical to the previous tree's, the others wall-time lines,
  DAESLV_icblocks' sections and DAESLV_molsens' count of sweeps (1080 -> 1077 in double); no step count and no other
  printed digit moves. `check` passes. OCFESLV under `CRONOS_SOLVE_NLSOLVER = KINSOL`: OCFE_PDE1, OCFE_Burger_fixed
  and OCFE_PDE3 give the same output with and without the change, byte for byte -- three drivers of 192.

### The method of lines' residual propagates its tangents (DAESLV)

* **Why.** Under the method of lines the residual is one operation of the integrator's DAG (`FFMOLRES`), and its
  derivative entries are outputs of a companion operation that returns the WHOLE Jacobian (`FFGradMOLRES`: one forward
  sweep of the collocation with as many directions as the pattern has colours, 4 to 5 times a residual). Measured on
  DAESLV_molburger_elem (135 solves of about 300 unknowns), the 4% the block-triangular default cost there was the
  initialisation solves and nothing else: by levels each evaluation of a level's scalar blocks read its derivatives as
  entries of the system's Jacobian, and so swept the residual's whole Jacobian (an initialisation twice the
  whole-system solve's; the integration itself the same, 36111 against 36183 steps).
* **`OCFEMOL::tangent_residual( t, xc, uc, txc, tuc, nDir, rc, dr )`**: the derivative of Rc along given directions --
  the forward sweep of `deriv_residual_full` carrying the directions it is given in place of the colours. One
  direction costs 1.5 to 2.8 residuals (303, 189 and 160 unknowns) and equals the Jacobian's product to round-off.
  **`OCFEMOL::sweeps()`** counts the sweeps of the collocated residual since setup or `reset_sweeps()`: in double, for
  the Jacobian, along directions.
* **`FFTanMOLRES`**, the residual's derivative along the tangents of its inputs as an operation (operands `[xc, uc,
  txc, tuc]`), and **`FFMOLRES::has_tangent` / `tangent`** (MC++ 5.2's hooks for an operation whose derivative along a
  direction is cheaper than its Jacobian): the residual propagates its tangents itself where at most one sweep goes
  through it -- a directional derivative (`FFGraph::DFAD`), or a derivative in independents of which one or none is
  among its ancestors; a row that reads no operand with a tangent keeps its structural zero. For more sweeps the
  Jacobian is formed as before.
* **The scalar blocks of a level** (`BASE_DE::_decompose_ic`): where the level's rows go through an operation that
  propagates tangents, their derivatives are ONE directional derivative of the rows, along the direction that is 1 on
  each of the level's scalar unknowns (a row reads its own only among them). Elsewhere they are the Jacobian's entries
  as before: a model without the method of lines is initialised as it was, to the bit.
* **A stage's dF/dy and dF/dp by one differentiation** (`DAESLV_IDAS::_build_plans`: one `SFAD` over `[y | p]`, split
  afterwards). MC++'s forward modes cannot tell an operation whether a derivative in one independent will be evaluated
  alone or beside its Jacobian: with one independent among its ancestors, or none, they call `tangent`. A stage's plan
  evaluates dF/dy and dF/dp together, and the entries of the Jacobian the residual gives dF/dy from hold dF/dp
  already. Differentiated apart, as they were, dF/dp in ONE parameter became the tangent operation -- a sweep ADDED to
  every evaluation: on DAESLV_molsens (A) (one input) the value solve took 38 tangent sweeps beside its 35 Jacobian
  sweeps and the forward sensitivities 780 beside 777 (the form of this change first delivered, on 28 Nov; found by
  counting, not by a result). Together: 4 and 5 -- the start's. Over that driver the tangent sweeps are 47, each in
  place of a Jacobian sweep (4320 without the hook, 4273 with), and the Jacobian's pattern is gathered 55 times at
  setup where it was 1443. The derivatives of a start system in its parameters, input placeholders and left states are
  each evaluated on their own: there one independent reaching the residual is a tangent sweep in place of a
  Jacobian's.
* **What it buys** (sandbox, DAESLV_molburger_elem, the two builds side by side on two pinned cores, cores swapped).
  By levels: an evaluation of a level's scalars 8.1 -> 3.2 ms (a residual sweep and a tangent sweep; a residual is 2.0
  ms), an initialisation 111 -> 80 ms (as one system: 58), the decomposition at setup 0.87 -> 1.75 s for 272 systems
  (one directional derivative per level). The driver's wall 376 -> 345 and 375 -> 340 s (-8 and -9%), its printed
  results and IDAS counters unchanged: the initialisations account for 4 s of that (the decomposition takes 0.9 s
  back), and **the setup for the rest**, which was not looked for. MC++'s forward modes ask `has_tangent` before
  `deriv`; as built, every derivative of a row in ONE variable taken at setup (the divided form, the transitions, the
  reductions) gathered the pattern and the entries of the residual's whole Jacobian, whether or not the variable
  reaches the operation -- on a 303-unknown case `FFMOLRES::deriv` was called 652 times, and is now called 7 (the
  system's Jacobians); `extract_from_model` there 1.12 .. 1.33 -> 0.82 .. 1.07 s. By levels against as one system,
  both with this change: +1.9% and +1.6% of the wall (it was +2.4 and +2.6%): the initialisations 58 -> 81 ms and the
  decomposition. DAESLV_scaling (no method of lines): decomposition and scalars as before (0.18 s for 48 systems, 12
  .. 14 ms).
* **Tried and not kept** (measured in a scratch tree): the level's rows evaluated through the DAG in forward
  arithmetic (`FADType<double>`) with one direction. Under the method of lines it does better than this change (3.0 ms
  per evaluation: value and derivative in ONE sweep); on a model whose rows are expressions it costs 2.5 to 3 times
  the entries it replaces (DAESLV_scaling: 12 -> 31 .. 38 ms), whatever is kept between evaluations.
* **Gates:** `DAESLV_molsetup` L (102 checks; was 97): a `DFAD` of the residual is one tangent sweep, no Jacobian
  sweep and no residual, equal to the Jacobian's product (3.9e-17 relative); in one unknown alone 24 of 30 rows stay
  the constant 0; `SFAD` in t alone is a tangent sweep; the Jacobian in all of `[xc, t]` still one Jacobian sweep.
  `DAESLV_icblocks` (L) (31 checks; was 27): u_t = u_zz - u^2 by levels, every block a scalar (3 tangent sweeps, 1
  Jacobian sweep, the whole system's at the end) and with a block of six among 49 scalars (4 and 1): no more Jacobian
  sweeps than as one system (2), the same point (4e-16, 9e-16). Without `has_tangent` the first fails 3 and the second
  2 (by levels 4 and 5 Jacobian sweeps); with it but the levels' derivatives from the Jacobian's entries, the second
  fails 2. `DAESLV_molsens` (A) (one check more): the forward sensitivities in one input take the value solve's
  tangent sweeps and one (5 for 4; 777 Jacobian sweeps); with dF/dp differentiated apart it fails (780).
* **Sandbox sweep, ODESLV (34) and DAESLV (45 drivers), with and without `CRONOS_IC_DECOMPOSITION = MONOLITHIC`:**
  without it all 79 exit 0 and every output is the previous tree's -- 64 of 79 byte-identical, the others wall-time
  lines and the two gates' new sections; no step count and no printed digit moves. With it likewise (64 of 79), and
  the gates of the block form fail by design as before: `DAESLV_icblocks` 13 of 31 (it was 11 of 27: (L)'s two runs by
  levels are forced as one system), `DAESLV_molburger_move` (F) 1 of 20. `check` (no variable) passes. The 45 DAESLV
  drivers swept again both ways with the joint differentiation (ODESLV does not read that header): the same exits, 36
  of 45 byte-identical to the first sweep, the others wall-time lines and DAESLV_molsens' new lines.
* **Left as found:** by levels the whole-system solve at the end still sweeps one Jacobian per initialisation (some 18
  ms of the 80); DAESLV_scaling's gain by levels is still not instrumented (both: the entry above). **Considered and
  not added: a tangent operation for the outputs** (`FFMOLRES` of kind OUTPUTS). Nothing in the solvers takes a
  directional derivative through it; at setup its Jacobian is gathered about once per system that needs it (counted: 1
  for the residual's 6 on one case of DAESLV_molburger_elem, 28 for 55 over DAESLV_molsens), so there is nothing to
  save; and its consumers evaluate dQ/dy and dQ/dp together, where a rule of one sweep would add a tangent sweep to
  each evaluation exactly as above.

### The block-triangular initialisation is the default (ODESLV, DAESLV)

* **`INITIAL.DECOMPOSITION` defaults to `BLOCK_TRIANGULAR`** (was `MONOLITHIC`) in ODESLV and DAESLV: the systems at
  the start, at a stop and at a transition are decomposed at setup and solved level by level, the blocks of one
  unknown without KINSOL, then the whole system (the entries below). `INITIAL.DECOMPOSITION = MONOLITHIC`, or
  `CRONOS_IC_DECOMPOSITION = MONOLITHIC` over a corpus, is the solve of before, unchanged.
* **Results that change.** A run of DAESLV, or of ODESLV with implicit initial rows, whose start system is not solved
  in closed form starts from a consistent point that agrees with the previous one to the corrector's tolerance, not
  to the bit: its values move within the integration tolerance and its step counts by a few steps. ODESLV with
  explicit initial conditions does not solve a start system (`INITIAL.BYPASS_EXPLICIT`) and OCFESLV has none: both
  are unchanged. Beyond the tolerance, four things differ. (1) *The bounds a model asserts are read*
  (`set_state_bounds`, `set_rate_bounds`): a scalar block that is not affine in its unknown takes the root within
  its bounds -- 0 = w^2 - x at x = 4 from the seed -1: +2 within [0, 10] where the whole-system iteration, which does
  not read them, returns -2 -- and fails, naming the unknown, where they hold no root. (2) *A level that fails is the
  failure*: it is reported with its place and its unknowns, and nothing is retried as one system; the message of a
  level's Newton iteration now names the option that does ("... (INITIAL.DECOMPOSITION = MONOLITHIC solves the
  system as one)"). (3) *What converges*: the corpus's one stall under the line search (DAESLV_molburger_move (F): a
  mesh started off uniform at tau = 1e-2, refused by name as one system) is solved; no run of the corpus that started
  as one system fails by levels. (4) *What is diagnosed*: a start point where every row is at its root and a scalar's
  derivative vanishes is reported rank-deficient (as one system, nothing is factorised there and nothing is said).
* **Cost** (four DAESLV corpus sweeps on one machine, 45 drivers, single runs timed to the second: as one system and
  by levels on 27 Nov 2026, by levels under the variable, and again on 28 Nov, by levels as the default). Between the
  two days the times of ONE form differ by 5 to 11% on the long drivers, so the forms are compared within a day; the
  totals are 537 s either way on 27 Nov, and 506 s by levels on 28 Nov (the sweep as one system that day, 561 s, ran
  its first minutes on a slower machine: the columns no start system enters are a third to a half slower there).
  DAESLV_scaling is faster by levels: 37 -> 16 s on 27 Nov, the dense DAE solve at N = 800 28.0 -> 8.1 s; 8.0 s on
  28 Nov; not instrumented. DAESLV_molburger_elem is slower by levels on both days, 198 -> 205 s and 179 -> 187 s
  (+4%), and so are its own timed runs (3.03 -> 3.14 s for the longest); DAESLV_molnatural 136 -> 141 and
  129 -> 130 s; DAESLV_molmove 64 -> 68 and 65 -> 65 s; the runs of DAESLV_molburger_move on 560 unknowns take
  0.93 s either way. Setup carries the decomposition of each system: the DAE setup at N = 800 took 0.676 s (dense)
  and 0.647 s (sparse) as one system, 0.703 / 0.731 and 0.714 / 0.686 by levels. Where the 4% of
  DAESLV_molburger_elem goes: the entry above.
* **DAESLV_reduction records `INTERPOLATED`.** Its table is the cost of two index reductions, and with 200 records
  stopped at, the step count was the records' (453 or 749 steps under dummy derivatives at rtol 1e-10 as the last
  bit of the consistent point fell; 749 under this default, the error at 74% of the driver's bound): read from the
  steps, 225 (substitution) and 187 (dummy derivatives) under either decomposition.
* **Gates:** `DAESLV_icblocks` (27 checks; was 25) -- every run sets the form it tests; (E), new: with the option
  not set the decompositions of (A) and (C) are built at setup and the run is BLOCK_TRIANGULAR's to the bit; (D) also
  holds the failure to naming the option. `DAESLV_molburger_move` (F): the stall is the run set to `MONOLITHIC`, the
  runs by levels set nothing. `check_daeslv`: the decomposition under each value and under the default. Without the
  change of default `DAESLV_icblocks` fails 3 ((E)'s two and (D)'s message), `DAESLV_molburger_move` 1 (the run
  that sets nothing stalls), `check_daeslv` 1.
* **Sandbox sweep, ODESLV (34) and DAESLV (45 drivers), with and without `CRONOS_IC_DECOMPOSITION = MONOLITHIC`:**
  without it all 79 exit 0; every ODESLV output is the previous one, and the DAESLV outputs are those the previous
  tree gave under `CRONOS_IC_DECOMPOSITION = BLOCK_TRIANGULAR` (the gates' rewritten sections, DAESLV_reduction and
  wall times apart). Against the previous default they move as said above: step counts (DAESLV_molpde 496 -> 516 and
  646 -> 639), one iteration count (DAESLV_inputs), values in the digits the tolerance leaves (DAESLV_molpde
  1.974472e-03 -> 1.974474e-03), and DAESLV_test2 (B)'s diagnosis, which now names the scalar. With it every output
  is the previous default's (the same exceptions), and the gates of the block form fail, by design -- the variable
  overrides the form a run sets: `DAESLV_icblocks` 11 of 27, `DAESLV_molburger_move` (F) 1 of 20 (the run that sets
  nothing stalls), `check_daeslv` 3 of 61.

### Records read from the steps: OUTPUT.RECORDING (ODESLV, DAESLV)

* **`OUTPUT.RECORDING = AT_STOPS | INTERPOLATED`** (default `AT_STOPS`: nothing changes), with
  `CRONOS_RECORDING = INTERPOLATED | AT_STOPS` to override it over a corpus. `OUTPUT.RESRECORD` asks for that many
  recorded points per stage. AT_STOPS, as before, tells the integrator to STOP at each: the step is cut to land on the
  record and regrown after it (IDAS: by at most 2x per step). INTERPOLATED gives the integrator one stop time, the
  stage end, advances it a step at a time and reads each record from the step that passes it (`IDAGetDky`,
  `CVodeGetDky` and their quadrature, sensitivity and quadrature-sensitivity counterparts): the integration is the
  one with NO record, to the bit, whatever `RESRECORD` is -- `solve`, `solve_fsens` and the forward pass of
  `solve_asens`, in both solvers.
* **Why.** An output option changed the solution. Measured on DAESLV_reduction's vented reactor (dummy derivatives,
  rtol 1e-10; steps / Jacobians): no record 187 / 32; 10 per stage 250 / 102; 50 per stage 453 / 213 or 749 / 411;
  200 per stage 924 / 141 -- and at 50 the integration is bistable: the record interval (5e-3) is about the natural
  step, and a run either locks onto the record grid (411 to 476 steps, error 1e-10 to 5e-10) or keeps cutting and
  regrowing its step (710 to 749 steps at order 3, error 3.2e-9 to 3.7e-9), round-off deciding which (the last bit
  of y'(0); either `INITIAL.DECOMPOSITION` lands on either branch -- which is how it was found: 453 steps against 749
  under `CRONOS_IC_DECOMPOSITION`). Under ODESLV the same reactor written as an ODE takes 161, 249, 325 and 852
  steps for 0, 10, 50 and 200 records per stage. With INTERPOLATED: 187 (DAESLV) and 161 (ODESLV), always.
* **What the records are then.** The interpolant of the method, of the order of the step: they carry the
  integration's own error -- 7.1e-10 on the reactor at rtol 1e-10 where the landed ones have 9.2e-10 (50 per stage)
  and 1.45e-9 (200). Where the stops force many more steps than the tolerance asks for, the landed records are the
  more accurate (rtol 1e-6, 200 per stage: 10 to 38 times, for 12 times the steps). A state held by an algebraic row
  is on that row to the integration's accuracy at an interpolated record, not to the corrector's (4e-12 against
  3e-14 on the reactor's linear constraint under dummy derivatives; round-off under substitution).
* **What does not change.** The backward sweep of `solve_asens` reaches its records by interpolation in EITHER mode
  -- SUNDIALS puts the backward problems' stop time at the check point, not at the time asked for (the comment in
  `DAESLV_IDAS` said otherwise) -- and it still takes the first record as its first output time, from which CVODES
  sizes its first step: under ODESLV an adjoint gradient is that of no record to the tolerance, not to the bit
  (rtol 1e-6: 4.6e-6 apart). ODESLV's `solve_fsens` never stopped at its records (stop time at the stage end, each
  record reached in NORMAL mode: 204, 199, 192 steps for 0, 50, 200 records); under INTERPOLATED it too is the run
  with no record. With no record, or one per stage, the two modes are the same code.
* **Fixed on the way: the quadrature in DAESLV's stage-end rows.** The row of `results_solve` at the end of a stage,
  and the stage print of `SOLVE.VERBOSE`, read the quadrature before it was fetched: they carried the value of the
  PREVIOUS stage time (0 at the end of the first stage). `val_function`, the stage-start rows and the sensitivity
  rows were right. Found by the gate below (0.45 against the closed form).
* **Gates:** `DAESLV_record` (E) and `ODESLV_record` (E), 9 and 8 checks: the steps, the output and the forward
  gradient of the solve with no record TO THE BIT, for 50 and for 7 records per stage; the records on the grid of
  AT_STOPS; every state, quadrature and sensitivity record against the closed form; an algebraic row at the records
  (DAESLV); the adjoint gradient. With the option overridden (`CRONOS_RECORDING = AT_STOPS`) three checks of each
  fail. `DAESLV_record` (A) +1: the quadrature of every row. `check_daeslv`, `check_odeslv` +1 each.

### The consistent initialisation by its block lower-triangular form (ODESLV, DAESLV)

* **`INITIAL.DECOMPOSITION`** (new, ODESLV and DAESLV): `MONOLITHIC` (one Newton iteration on the whole system, as
  before; the default until 28 Nov 2026, see the entry above) or `BLOCK_TRIANGULAR`. The systems the integrators solve at the start, at a stop and at a
  transition (`BASE_DE::_icStart`, `_icStop`, one per transition time; the method of lines' included) are decomposed
  AT SETUP, where they are built: the block lower-triangular form of their Jacobian's pattern (`FFBLOCK::block_triangular`,
  `ffblock.hpp`: HSL MC21+MC13 or SuiteSparse BTF), its diagonal blocks grouped in LEVELS -- a block's level is one
  more than the highest level of a block it reads -- each level with its rows, its unknowns, its share of the Jacobian
  (dense, or the CSC pattern under `INITIAL.KIN.SPARSE`) and their subgraphs. At each solve the levels are solved in
  order, each by its own KINSOL iteration with the levels before it fixed; then the whole system, which polishes the
  point to the integrator's error weights where asked and is the acceptance test either way. A level that fails is
  reported with its place and its unknowns ("level 2 of 3 of the block-triangular form (1 block(s), 2 unknown(s): z y):
  ..."); nothing is retried as one system. The report is the solve's as a whole: converged when a level iterated
  (the whole system then starts at its root), rank-deficient when a level converged only linearly. A structurally
  singular system keeps no levels and is solved as one (said
  at display level 1, with the form of each system). `ic_sens` and `ic_adjoint` are unchanged: the same Jacobian at the
  root. `ic_decomposition()` (C++ and Python) gives the start system's form. `CRONOS_IC_DECOMPOSITION =
  BLOCK_TRIANGULAR | MONOLITHIC` overrides the option (a corpus sweep).
* **Measured before it was built** (an instrument and a prototype, predictions stated first). The forms: under the
  method of lines all or nearly all blocks are 1x1 -- DAESLV_mol's 5998 unknowns are 5998 blocks, DAESLV_molpsa 351
  blocks of 369 (the largest 2) --; the moving mesh started at rest one block of 177 of 267 (s, W and u together);
  the index-reduced pendulum 3 blocks of 5. The monolithic Newton iteration takes 1 to 3 iterations nearly everywhere
  and a small share of a run (DAESLV_mol 0.2 s of 44 s), and KLU already orders by BTF inside a factorisation: the gain
  is not speed. Found: the corpus's one stall -- DAESLV_molburger_move (F), the mesh started off uniform at tau 1e-2:
  200 iterations under the line search, |F| = 40.7, refused by name -- converges level by level WITH the line search
  (8 levels, 7 iterations in all, then 1 on the whole system) to plain Newton's values (3.8e-12): the rate rows are
  solved after the states they multiply. Block by block (514 KINSOL solves) it converged too, in 352 iterations: the
  levels are what makes the cost that of a few solves. Elsewhere the two agree within the corrector's tolerance (two
  consistent points, not round-off: values at the integration tolerance).
* **Sandbox sweep, ODESLV (34) and DAESLV (45 drivers), with and without `CRONOS_IC_DECOMPOSITION = BLOCK_TRIANGULAR`:**
  without it, every output is the previous one (the decomposition is not built; the solve path is unchanged). With it,
  every ODESLV driver is unchanged and the DAESLV ones agree within the integration tolerance, except four, by
  design: DAESLV_molburger_move (F) (the stall it gates is solved), DAESLV_icblocks (its check that the default
  builds nothing), DAESLV_test2 (the pendulum released horizontally is rank-deficient at its root BY CONSTRUCTION:
  the singular blocks start at their root and are not factorised, so the diagnosis the monolithic iteration makes on
  the way is not made -- the point is exact, not accurate to sqrt(FTOL) only), DAESLV_molsens (C) (a central
  difference held to 1e-9 with step 0.1; the forward and adjoint gradients are identical and so are the consistent
  points, to 2e-16 -- this entry said they differed by 1.7e-10, which was not measured: the gap is the integration
  tolerance of the difference's two solves, see the sweep entry below).

### Scalar blocks without KINSOL; bounds of states and rates

* **The scalar blocks of the block-triangular form are solved without KINSOL** (`INITIAL.DECOMPOSITION =
  BLOCK_TRIANGULAR`). At setup each block of one unknown is classified by `FFInv` (the level's scalar unknowns the
  only independents): a row AFFINE in its unknown -- linear, or linear with a coefficient that reads other unknowns
  (types L and S) -- is solved by one Newton step, which is exact; any other by a safeguarded Newton iteration
  WITHIN ITS BOUNDS. All the scalars of a level are evaluated together (one evaluation of their rows and diagonal
  derivatives per sweep; under the method of lines that is one evaluation of the residual operation) and each
  converges on its own. The safeguards: where the residual changes sign across finite bounds, or between two
  iterates, the root is bracketed from then on -- a Newton step that leaves the bracket, or a step after which the
  residual was not at least halved, is replaced by the middle of the bracket --; with no bracket a step that does
  not reduce the residual is shortened, and no iterate leaves the bounds. KINSOL then solves the level's blocks of
  two unknowns or more, and the whole system as before (the polish and the acceptance test). A failure names the
  unknown ("level 2 of 2 of the block-triangular form, a scalar block: w = 3 (residual 5): it is at a bound, and the
  step leaves its bounds"). `ic_decomposition()` gains `scalars` and `affine`.
* **`FFMOLRES` evaluates in `FFInv` arithmetic** (it threw before): an entry the collocated system's dependency pass
  typed linear is L (kept per entry at setup: `OCFEBASE::_jacNonlinEqn`, `OCFEMOL::jacobian_nonlinear_pattern`), any
  other U. The collocation itself is not evaluated in `FFInv` arithmetic -- MC++'s `FFPartial`, `FFIntegral` and
  `FFEval` dispatch on `OCVar<double>`, `OCVar<FAD>` and `OCVar<FFDep>` only -- so a row affine in its unknown with
  a coefficient that reads other unknowns INSIDE the operation is left to the iteration, whose first step solves it.
* **`FFModel::set_state_bounds`, `set_rate_bounds`** (new; C++ and Python): an enclosure `[lo, up]` the model asserts
  for a state, for its rate along the evolution direction, either end infinite; none by default. Three forms each:
  one state; several with the same bounds; several with a pair each. `state_bounds`, `rate_bounds` (the pair;
  `(-inf, inf)` where none), `reset_state_bounds`, `reset_rate_bounds`. A variable that is no declared state, or
  `lo > up`, is refused. The bounds follow the model to its working form; under the method of lines a field's
  bounds hold at each of its nodes; an auxiliary the library mints has none. What reads them: the scalar path above
  (a root is selected by its bounds: 0 = w^2 - x, x = 4 from the seed -1 gives -2 with no bounds, +2 within
  [0, 10] or [0.5, inf)); `INITIAL.CHECK_BOUNDS`; later a set-valued solver, as its a priori enclosure. KINSOL's
  blocks and the integrators do not enforce them.
* **`INITIAL.CHECK_BOUNDS`** (new, ODESLV and DAESLV; default false): a solution of an initialisation, stop or
  transition system outside the bounds is a failure that names it -- "the state w = -2 is outside its bounds
  [0, 10] at t = 0", "the rate of x = -4 ...", under the method of lines "the state u(z = 0) = 2 ... (and 7 more)" (the field and the node; where two elements
  share a node, the working name too: "q(xi = 0.9; xc_231)") --
  whichever way the system was solved; ODESLV's explicit initial state included. An ODESLV initial solve that fails
  now says why on the error stream, as its rank-deficient diagnosis did.
* **Measured before it was built** (instruments, predictions stated first; 19 runs under the block-triangular
  form). 51 156 scalar blocks, 51 154 affine in their unknown numerically (the two others: DAESLV_trans's implicit
  jump and one in DAESLV_hidden); 611 of 803 levels hold scalars only; KINSOL spent 0.22 s in all on them: the gain
  is no solver set up for a row solved in closed form, and a root chosen by its bounds, not speed. At setup `FFDep`
  saw 66% of the affine scalars under the library's method of lines (the residual operation typed every dependence
  nonlinear); `FFInv` through the operation sees 8 104 of 8 326 = 97.3% (99.6% over all runs), none wrongly; the 222
  left are in the three moving-mesh runs.
* **Gates:** `DAESLV_icblocks` (F)-(I), 14 checks; `check_daeslv` (8).
* **From the corpus sweep under `CRONOS_IC_DECOMPOSITION = BLOCK_TRIANGULAR`** (four drivers failed; none in the
  sensitivities). (1) *A level's Newton step is bounded as the whole system's would be.* With the line search off
  KINSOL bounds a step by 1000 times the norm of the vector it is given: for a level, its own unknowns, often seeded
  at zero. DAESLV_molburger_move (F): level 4 of 8, 18 values at zero that move by 18.7 -- a bound of 1 (the whole
  iterate's: 4.1e4), five clipped steps, refused, where the whole system converges under plain Newton. The bound is
  now 1000 times the norm of the whole iterate at the start (1 at least): one iteration at that level, the monolithic
  values. (2) *A scalar at its root where its row's derivative vanishes is a rank-deficient root*, reported as the
  whole-system iteration reports it (`RANK_DEFICIENT`, "... the initial-condition Jacobian is SINGULAR at this
  configuration"), from the derivative the evaluation gives anyway: a block at its root is never factorised, so the
  pendulum released horizontally (DAESLV_test2 (B): y a double root, v with a zero coefficient) was returned as
  converged. (Where every row of the system is at its root the whole-system solve factorises nothing either and says
  nothing: there the block form now says more than the default does -- `DAESLV_icblocks` (K) prints both.) (3) DAESLV_molsens (C) holds a gradient to a central difference of two value solves to 1e-9 with a step
  of 0.1: those two solves are now integrated to 1e-12. Measured: the gradients are bit-identical under either
  decomposition and the initial states agree to 2e-16; the gap follows the integration tolerance (1.4e-9 at 1e-8,
  1.1e-10 or 1.8e-9 at 1e-10 as the step sequences coincide or not, 4e-13 and 1.5e-12 at 1e-12). Gates:
  `DAESLV_icblocks` (J), (K), `DAESLV_molburger_move` (F) +1. Under the variable the corpus now fails only where a
  driver asserts the DEFAULT (DAESLV_icblocks, 3 checks) or the stall the block form removes (DAESLV_molburger_move
  (F), 1 check).
* Gates: **DAESLV_icblocks** (new; 7 checks): the form of an index-1 DAE's start system (3 blocks in 3 levels),
  the states, an output and its forward and adjoint gradients against the monolithic solve's across 3 stops and across
  a transition; ODESLV with implicit initial rows; the default builds nothing; a failing level named. DAESLV_molburger_move
  (F) +1, check_daeslv +3.
* `base_de.hpp` includes `ffblock.hpp`: a driver of ODESLV or DAESLV links SuiteSparse BTF (in `LIB_SUITESPARSE` of
  `makeoptions.mk` already) or the HSL routines under `CRONOS__WITH_HSL`.

### A moving mesh at rest at the start; initial rows attributed by a matching

* **`MovingMesh::INITIAL`** (new): `DECLARED` (the default: the boundaries start at the declared ones, as before) or
  `EQUIDISTRIBUTED`: the start of each moving boundary is its mesh equation with the rate zero,
  `W_k ( s_(k+1) - s_k ) / D_k - W_(k-1) ( s_k - s_(k-1) ) / D_(k-1) = 0`, an INITIAL row solved with the initial
  conditions of the model (the consistent initialisation of the method of lines; OCFESLV's system at the start). The
  initial condition of a field is already read in the physical coordinate, `u( 0, xi ) = u0( X( 0, xi ) )`: nothing
  else changes. Python: `FFModel.MovingMesh.INITIAL`, `MovingMesh.Initial`.
  Measured before it was built, predictions stated (Burgers, 10 x 8, CLOSURE_GALERKIN, SIGMA 1):

  | | from the declared mesh | from the mesh at rest |
  |---|---|---|
  | largest speed of the boundaries over [0, 1e-3] (eps 1e-2, TAU 2) | 6.4 | 0.037 |
  | integration steps to t = 0.5 (tolerance 1e-8; eps 1e-2 / 5e-3 / 2e-3) | 328 / 368 / 429 | 315 / 286 / 392 |
  | OCFESLV, eps 5e-2, TAU 2: max error on 10 / 20 / 40 x 6 Radau nodes in t | 3.7e-4 / 2.9e-4 / 6.3e-5 | 2.7e-6 / 4.8e-6 / 5.9e-7 |
  | ... the boundaries against the method of lines | 4.9e-5 / 3.1e-5 / 6.0e-6 | 1.8e-6 / 3.9e-7 / 5.2e-8 |

  The method of lines' errors at t >= 0.1 are within 1.3x either way. The relaxation OCFESLV had to resolve at TAU = 2
  was the start-up one. Struck: "a slow mesh (large TAU) gains most" -- at eps 1e-2 and TAU 20 the error is 2.5x
  WORSE (1.2e-5 -> 3.0e-5), at TAU 200 mixed: the mesh at rest is that of the INITIAL state, its nodes where u0 is
  steep, not where the front forms, and a slow mesh keeps them there. Gates: DAESLV_molburger_elem (I) (45 passed),
  DAESLV_molmove (E) (18 passed), check_daeslv_mol (H).
* **The initial rows are attributed to the states they close by a matching** (`FFModel::_match_initial_closures`,
  both solvers): an INITIAL row that reads several differential states and is affine in none of them alone took the
  first one not yet taken; the rows of the mesh at rest (each reads `s_(k-1), s_k, s_(k+1)`, bilinearly with the
  monitor) took `s_2 .. s_(N-1)`, the last row found none and `s_1` had no initial condition ("1 differential unknown(s)
  without an initial condition"). A row left with none is now routed along an augmenting path -- a state it reads whose
  row can take another of its own, and so on to a state no row closes yet. An attribution the first passes complete is
  unchanged.
* The documented rest state of MMPDE5 is corrected: the integral of the monitor over each element is proportional to
  its DECLARED width -- the same for every element only on uniform declared elements (a non-uniform declared mesh is a
  grading the mesh keeps).

### A moving mesh: the element boundaries and the mesh equations written by the library

* **`FFModel::set_moving_mesh( x, options )`** and **`( x, monitor, options )`** (new; `reset_moving_mesh()`,
  `moving_mesh( x )`): the model is declared in the physical coordinate, as on a fixed mesh, and ONE call says that
  the element boundaries of the direction x move. The declared mesh is the mesh at the start and the reference
  coordinate. `setup()` writes, through the declaration API and for the elements the direction has then:
  the interior boundaries `s_1 .. s_(N-1)` (lumped differential states, started at the declared ones; the ends are
  fixed); the map `X = sum_j s_j hat_j( x )`, given to `set_coordinate_map` with no J; the smoothed monitor
  `W_0 .. W_(N-1)` (lumped algebraic states),
  `( W_k - SIGMA^2 ( W_(k+1) - 2 W_k + W_(k-1) ) ) ( s_(k+1) - s_k ) = int of the monitor over [ s_k, s_(k+1) ]`,
  the integral declared in x with the indicator of the element the derivative of a ramp; and the mesh equation at
  each moving boundary, MMPDE5 -- the Galerkin closure of `tau X_t = ( W X_xi )_xi` on the affine map,
  `TAU ( D_(k-1) + D_k ) / 2  s_k' = W_k ( s_(k+1) - s_k ) / D_k - W_(k-1) ( s_k - s_(k-1) ) / D_(k-1)`, D the
  declared widths over the length of the domain. These are the rows DAESLV_molburger_elem declared by hand, in
  their form for declared elements that are not uniform. Every `setup()` takes out what the previous one wrote and
  writes it again (the number of elements may have changed); the variables of the boundaries are kept while it has
  not, so a handle from `moving_mesh( x )` stays valid.
* **`FFModel::MovingMesh`**, the options: `EQUATION` (MMPDE5, the only one), `TAU` (1) and `SIGMA` (1) -- FFVar: a
  number, or an input of the model, so that they can be varied without a new setup --, `STATES` (the states the
  built-in monitor reads), `PINNED` (below). The overload without a monitor uses the arc length of the states named,
  `sqrt( 1 + sum ( d/dx u )^2 )`; the other takes any positive expression of the model in the physical coordinate.
* **`MovingMesh::PINNED`**: interior boundaries that do not move -- no state and no row for them; the mesh
  equation equidistributes within each zone. What an interface of the model, data that jump at an element
  boundary, or an OUTPUT AT A POINT need: an evaluation or an output at a fixed x inside a moving direction was
  refused; it is now taken where the map leaves the point where it is, at all times and whatever the states -- an
  end, or a boundary the map holds as a number -- and refused by name elsewhere (with a moving mesh the refusal
  names `MovingMesh::PINNED`; for a map given by hand its text is unchanged). The hats of the map are written so
  that they are exactly 1 and 0 at the declared boundaries in floating point, which is how the change of
  coordinate knows a pinned boundary for a fixed point. Not built: an evaluation at a point the mesh moves across
  (the element interpolant at `xi* = X^-1( x* )`: a point evaluation whose coordinate is an expression of states).
* **A derivative that has a name is not named again** (the order reduction; generic, independent of meshes).
  A derivative of a state inside the operand of an integral or an evaluation is named by the reduction as a state.
  Where a row of the model already says what that derivative is, the new state was substituted into that row too:
  the declared `q` became an algebraic copy of it. With the monitor written `sqrt( 1 + sqr( OpP( u, x ) ) )` in a
  model that declares `q - d/dx u = 0`: under the method of lines with a moving coordinate, refused ("structural
  index 2 along t"); with the rows written by hand in the reference coordinate (`N h q - u_xi = 0`) under
  CLOSURE_GALERKIN, the plan lost its auxiliary ("the plan is CLOSURE_COLLOCATION's") and the run completed with
  errors of 8.6e-3 to 1.1e-1 for 2.3e-6 -- silently. Now: a row with one first derivative of a state in it and
  nothing else but a state it is affine in, `alpha a + beta d/dx f = 0` with beta a number (`q - d/dx u`, a flux
  `J + D d/dx c`, a derivative carried with a metric), says what the derivative is, and the operand reads that
  (`FFModel::_derivative_states`, the recognition the change of coordinate had, generalised and shared). Folded
  into the operand only; not in a row written in the reference frame of a moving direction. Looked for only in a
  model that holds a derivative inside such an operand: any other model is reduced exactly as before.
* The change of coordinate writes no ALE term for the rate of a quantity that is not distributed along the moving
  direction (the rate of a lumped state in a row declared in the physical frame: the mesh equations are such rows).
* `DAESLV_IDAS`: `moving_mesh( x )` is answered by the solver after `setup()` (the mesh is written into the
  semi-discretisation's copy of the declaration and adopted back).
* **Gate: DAESLV_molburger_elem (H)** (Burgers against Cole-Hopf, CLOSURE_GALERKIN, TAU 2, SIGMA 1, tolerance 1e-10;
  the model of the fixed-mesh reference plus the one call):

  | case | value |
  |---|---|
  | eps = 1e-2, 10 x 8, t = 0.5: against the same rows declared by hand, u at the nodes and the boundaries | 5.2e-10, the same 189 unknowns |
  | ... the error at the six end times 0.25 .. 0.5 | 2.3e-6 2.4e-6 2.0e-6 1.6e-6 1.2e-6 8.8e-7 |
  | eps = 5e-3, 16 x 8, t = 0.25 | 1.2e-6 |
  | first-order form, the monitor written with `OpP( u, x )` against the monitor reading `q` | 0 (was refused) |
  | the rows by hand in xi, the monitor written `u_xi / ( N h )` against `q` | 5.8e-10 (was 8.6e-3) |
  | the built-in monitor against the same expression given; TAU and SIGMA inputs against numbers | 0; 0 |
  | declared elements that are not uniform, TAU = 1e9, against the fixed mesh on them | 1.8e-8 (the boundaries moved by 5.9e-9) |
  | ... moving from them at eps = 1e-2, against that fixed mesh | 1.1e-6 for 1.2e-3 |
  | the middle boundary of 10 pinned: error; unknowns; the output `u( tf, 0.5 )` against the exact value | 1.25e-5 (8.8e-7 not pinned); 188; 1.2e-7 |
  | set up twice; `reset_moving_mesh()` against the fixed mesh | 0, the same variables; 8e-14 |

  Refused by `setup()`, by name: no monitor and no state named; a pinned boundary that is not an interior one; a
  direction that has a map of its own; a direction that is not a domain or is the evolution one; no evolution
  direction declared; and what `set_coordinate_map` refuses.
* Pinning costs where the front has to cross the pinned boundary: 14x at t = 0.5 here (the ladder with the middle
  boundary pinned: 3.9e-5 5.1e-5 3.1e-5 2.5e-5 1.4e-5 1.3e-5).
* **Under OCFESLV** (DAESLV_molmove (E), new; marching, Radau nodes in t, eps = 5e-2, 10 x 8): the same model and
  call run, and the element boundaries are the method of lines' where the elements in t resolve the relaxation of
  the mesh -- a rate of about `N^2 W / TAU`, 250 at TAU = 2 here. Max error in u, the method of lines 6e-10 to 1.4e-9:

  | TAU | elements in t (6 nodes) | max error in u | boundaries, against the method of lines |
  |---|---|---|---|
  | 2 | 20, 40, 80 | 2.9e-4, 6.3e-5, 4.1e-6 | 3.1e-5, 6.0e-6, 3.7e-7 |
  | 20 | 40 | 4.1e-9 | 3.0e-10 |
  | 200 | 40; 10 (the gate) | 1.4e-9; 3.3e-7 | 2.9e-11; 1.3e-8 |

  Stated before the TAU = 20 run: within 1e-8 if the time resolution is the cause. A run takes about a minute per
  10 elements in t (the analytic map of (B): seconds for 40) -- observed, not looked at.
* Not measured: sensitivities through the boundaries; robust TAU and SIGMA (few elements at a sharp front are
  sensitive to both: 2.3e-5 at eps = 5e-3 on 10 x 8); a monitor other than the arc length of one state. Not built:
  a second moving direction.
* **Python:** `FFModel.MovingMesh` (`EQUATION`, `TAU` and `SIGMA` -- a float or an FFVar --, `STATES`, `PINNED`),
  `set_moving_mesh( dom, opt )` and `( dom, monitor, opt )`, `reset_moving_mesh()`, `moving_mesh( dom )` -- a fixed
  boundary as a float, a moving one as its state (on DAESLV, `semidiscrete_nodes( s )[0][0]` is its column).
  Gate: check_daeslv_mol (H), Burgers on 10 x 8 against Cole-Hopf at t = 0.25 (moving 2.4e-6, fixed 1.7e-3),
  PINNED, reset. The layer below: `set_coordinate_map( dom, X )` and `( dom, X, J )`, `reset_coordinate_map()`,
  `EqnOptions.reference_frame`; gate check_daeslv_mol (I), Burgers at eps = 5e-2 on the analytic map
  `x = xi + t xi (1 - xi) / 2` (1.3e-9 against Cole-Hopf; the identity map = the fixed mesh, J taken = J given, to
  4e-10), and a row `w - x = 0` that gives `w = xi` in the reference frame and `w = X` out of it.
* **Renamed: `set_moving_coordinate` / `reset_moving_coordinate` -> `set_coordinate_map` / `reset_coordinate_map`**
  (unreleased; no alias), so that "moving mesh" names only `set_moving_mesh`, the usual entry point, and the layer
  below it is named for what it takes -- a map written by the model: ends that move, a prescribed motion, another
  law for the mesh. Its diagnostics read `COORDINATE MAP:` (were `MOVING COORDINATE:`). The drivers that call it
  (DAESLV_molmove, DAESLV_molburger_elem, DAESLV_molburger_move) are renamed with it; their results are unchanged. Tutorial `notebook/MovingMesh_tutorial`: the same model as DAESLV_molburger_mesh, declared in
  Python, on a fixed and on a moving mesh, against the exact solution, and at eps = 0.002 where the fixed mesh fails.

### The Galerkin closure on Gauss and Radau elements

`CLOSURE_GALERKIN` now takes an auxiliary along a direction of Gauss (`FFDom::LG`) or Radau (`FFDom::LGR`)
elements, refused until now; on OCFESLV (below for the method of lines). Plans along Gauss-Lobatto and
Chebyshev-Gauss-Lobatto elements, and every plan under CLOSURE_COLLOCATION, are unchanged: each changed line is on a
path taken only where a balance row differentiates an auxiliary along elements without a node at each end.

* **The rule, for any node family.** The rows of the Galerkin method are the residual tested by the basis functions,
  and the term of a face by their values at the face: row i of an element is
  `R_i + sum over its faces of ( l_i(face) / w_i ) x ( the face's term )`, `l_i` the node's Lagrange basis function
  and `w_i` its quadrature weight. With a node at the face `l_i` is 1 there and 0 at the other nodes: the closure as
  it was, in the end node's row alone, with the reciprocal of the end weight. Without one, the face's term -- the
  field's multiplier and the jump of the flux -- enters every row of the element. In the plan: the two edges the
  receiver graph builds at the element's end-most node are copied to the other nodes where `l_i(face)` is not 0, and
  an edge's strength is `l_i(face) / w_i` (`_face_lift`). On Lobatto families no edge is added, by construction: the
  sparsity of those plans is untouched. The claims were already functionals of the traces; a coefficient that is not
  a constant is read at the face, extrapolated.
* **Flux conditions at a face without a node** are lifted the same way: every row of the boundary element receives
  `+- ( l_i(face) / w_i ) ( c / beta ) B`, `B` extrapolated to the face; the balance row is written at the element's
  end-most node too (the masks `ALL - LB`, `ALL - UB` drop that node, which is not on the face), and the condition
  has no row of its own. The balance of the domain then closes to round-off. An emulator, written first, of the
  alternative -- the condition left in the end-most row's place, as a collocated model has it: 3x to 50x less
  accurate, not conservative, and a growing mode at a Peclet number of 1e4 on Gauss elements.
* **Essential conditions at a face without a node** stay as the masks declare them: the condition, on the trace, in
  the place of the end-most node's row. The consistent form -- its multiplier lifted into every row as well -- is
  5x more accurate on Gauss elements on the emulator (the same on Radau elements) and is NOT built: it needs an
  unknown per face node, or a row of the balance folded into every other row of the element.
* **IC_STRONG's elimination** took its pivot rows in key order -- with a multiplier in every row of an element, the
  far node first, whose coefficient is about a fiftieth of the near one's: Gauss elements failed from 4 elements on
  (a linear problem, residual at round-off, "step failed"). Where a direction is lifted the candidates are taken
  by the size of their largest coefficient. IC_STRONG then equals IC_TRACE to every digit printed.
* **Several directions.** An end-most node that is not on its face is no corner: the plan's corner rule hands a
  claim it holds redundant there to the plan as an identification, which consumes a row of the balance (LG x LGL:
  an element afloat on 2 x 2). Where a face of a Gauss direction crosses a face of a direction with nodes at its
  faces, the one claim the others imply is not made. A flux condition at a face with nodes is not cut at the
  end-most nodes of a lifted direction, and carries that direction's lifted conditions.
  **Refused by name:** Gauss elements along one direction together with a second direction without a node at each
  end. Which claims are redundant where two such faces cross is not settled -- with the claims kept, dependent
  multipliers and, with a flux condition on the Gauss face, divergence under refinement (1e-2, 9.5e-2, 4.5 on
  2 x 2, 3 x 3, 4 x 4); with one dropped per crossing, 7.7e-3 for 2.6e-4. Radau with Radau, and either with a
  Lobatto family, are taken.
* **The method of lines** does not take Gauss or Radau space elements with a second-order operator, under either
  closure, as before (structural index > 1: a continuity claim on a trace is an algebraic row among differential
  unknowns). Nothing changes there.

Measured (OCFESLV; DAESLV_molburger (H), DAESLV_molnatural (I)). Steady convection-diffusion, 6 nodes, 2 / 4 / 8 / 16
elements, max nodal error, to the three digits of the emulator (`galerkin_closure_boundary_without_node.py`):
u given at both ends, LGR 2.01e-3 2.23e-5 2.27e-7 4.92e-9, LG 9.04e-3 1.25e-4 1.37e-6 1.59e-8; a Robin inlet and a
Neumann outlet, LGR 1.05e-3 1.45e-5 1.99e-7 3.14e-9, LG 5.90e-4 1.24e-5 2.00e-7 2.90e-9 (CLOSURE_COLLOCATION:
1.15e-2 1.14e-4 2.39e-6 3.28e-7 and 2.65e-2 1.21e-4 1.64e-6 2.39e-8), outflow - inflow - sources at 1e-15. In
time, marching: the flux conditions on 3 / 6 / 12 x 6, LGR 4.4e-5 4.2e-7 3.9e-9 against 5.4e-4 1.0e-5 2.8e-7, LG
1.3e-4 1.7e-6 2.0e-8 against 1.1e-3 1.4e-5 1.9e-7; Burgers on 12 x 6, LGR 1.9e-7 against 3.1e-3, LG 1.2e-7 against
6.7e-5. Two directions, 4 x 4 x (5 x 5), u on the four sides | flux conditions on two faces: LGL x LGR 3.1e-4 |
5.7e-4, LGL x LG 6.2e-4 | 5.1e-4, LGR x LGL 3.7e-4 | 7.9e-4, LGR x LGR 4.2e-4 | 4.4e-4, LG x LGL 3.3e-4 | 7.4e-4,
against 1.4e-3 .. 6.3e-3, with no multiplier kept. Reading a non-constant coefficient at the row's node instead of
the face changes no digit on the test here: the face value is kept because it is the one the Lobatto closure reads.

### The Galerkin closure: Chebyshev-Gauss-Lobatto elements; claims no row can receive

Three changes, all found by the corpus sweep under `CRONOS_GALERKIN=1` (24 Nov 2026). Plans under
CLOSURE_COLLOCATION are unchanged: every changed line is on a path taken under the closure only.

* **`CLOSURE_GALERKIN` on Chebyshev-Gauss-Lobatto elements** (`FFDom::CGL`; refused until now -- and CGL is the
  family of most OCFESLV drivers). The closure needs a node at each end of an element and the quadrature weights of
  those two nodes; on CGL they are the Clenshaw-Curtis weights, which `FFDom` already holds. Nothing else changes:
  the same face rows, flux jumps and natural flux conditions, each with the family's own end weight. On Gauss-Lobatto
  nodes the quadrature makes the integration by parts exact and the scheme is the spectral-element method; on CGL it
  does not, the rows inside an element stay collocated, and the gain is smaller and not uniform. Measured
  (DAESLV_molburger (G), DAESLV_molnatural (H)): Burgers on 10 x 8, 2.5e-8 against CLOSURE_COLLOCATION's 3.4e-7
  (Gauss-Lobatto: 2.3e-9 against 7.8e-7); `eps = 1e-2` on 20 x 8 over six end times, 2.0e-4 against 1.3e-3 -- no
  growing interface mode; the Robin / Neumann problem on 3, 6, 12 x 6: 1.2e-4, 1.2e-6, 1.3e-8 against 3.3e-4,
  3.0e-6, 4.2e-8; in two directions on 4 x 4 elements of 5 x 5 nodes, 4.3e-4 against 9.1e-4, with flux conditions on
  two faces 7.5e-4 against 3.3e-3; the same on OCFESLV and under IC_TRACE. Under the variable, on the drivers'
  own CGL meshes: OCFE_PDE5 (2-D heat) 2.2e-6 to 2.2e-7, OCFE_PDE9 1.9e-6 to 7.3e-7, OCFE_PDE0 monolithic 1.2e-3
  to 2.6e-4 -- and OCFE_PDE0 marching 3.5e-6 to 7.9e-6, the one field measured that gets worse. Gauss and Radau
  elements have no node at an end (or at either): an auxiliary along such a direction is still refused, by name.
* **A claim that no row can receive consumes a row copy under the closure too.** A state with several elements
  along a direction in which no row differentiates it -- `d(r,z)` with `d_rr` only, `u(t,x,y)` with `u_xx` only --
  makes continuity claims across the faces of that direction that no row receives. OCPlan's rule for such a claim is
  that it "has exactly one realisation: consume a copy"; the closure overrode it and made every claim a multiplier.
  With nothing to receive them, IC_STRONG's elimination stalled without a named reason (OCFE_autoelim under the
  variable: `frozen_strong_tau_elimination`, rank 17 of 23), and IC_TRACE kept multipliers that nothing determined --
  a Jacobian with as many empty columns, which the Levenberg-Marquardt step tolerates and SuperLU may not (a
  segmentation fault in `dpivotL` on the gate below, without the change). Now only a claim that a row can receive
  is a multiplier. Gate: DAESLV_molnatural (F) on OCFESLV -- 7.8e-5 where CLOSURE_COLLOCATION has 2.7e-3, IC_TRACE
  equal to IC_STRONG to 2e-15, the faces of the idle direction costing nothing (7.2e-5 with one element there) --
  and OCFE_autoelim, two runs under the closure.
* **... and where there is no copy to consume, it is not made.** An essential condition that reads another state --
  the liquid's surface value given by the gas, `Cl = H Cg` on `rl = 0` in OCFE_PDE2 and OCFE_PDE3 -- is the row of
  both copies of the field at a node of that boundary on an element face of the other direction. The field's claim
  there has no balance row to act in (none is collocated on the boundary) and no copy to consume (a boundary
  condition is not given up). CLOSURE_COLLOCATION lifts its multiplier into the auxiliary's definition; the closure
  withdraws that edge, and the claim was left a multiplier with an empty column: IC_STRONG stalled on those two
  drivers (2 multipliers of 236 uncovered), IC_TRACE carried them. The claim is now not made, and a PLAN line counts
  them: the two conditions give the value. OCFE_PDE2 under the variable: IC_STRONG sets up and equals IC_TRACE
  (234 multipliers) to round-off. Gate: DAESLV_molnatural (G), `u = w(t,y)` on a face, `w` a state -- the error of
  the Dirichlet problem to 0.1 %, IC_TRACE equal to IC_STRONG to 1e-15. Not applied to the claims of a first-order
  seam (an inflow condition is not implied by anything).
* Observed, not changed: the method of lines refuses the model of gate (F) under either closure ("structural
  index > 1": the continuity rows across the idle direction tie differential unknowns), as before.

### A coordinate map: the model declared in the physical coordinate

* **`FFModel::set_coordinate_map( x, X )`** (new; also `( x, X, J )`, and `reset_coordinate_map()`): the model is
  declared in the physical coordinate x, as on a fixed mesh, and the direction x is said to MOVE with the map
  `X( t, xi )` from a reference coordinate xi -- the declared domain of x, with its elements and nodes -- to the
  physical one. The map is an expression of the model: a state distributed along x, or an expression of lumped
  states, inputs and the coordinate (the breakpoints of the elements times hat functions), or a function of the
  coordinate and of time. `setup()` writes the rows and the outputs in the reference coordinate by the chain rule,
  after the order reduction: `d/dx f -> ( d/dxi f ) / J`, `d/dt f -> d/dt f - X_t d/dx f` (the ALE term),
  `int f dx -> int f J dxi`, `x -> X`, with `J = dX/dxi` and `X_t` formed from the map. It is the first of the pieces
  of the moving mesh as an internal transformation: the map is still given by the caller; the mesh equations and the
  representation of the map come next.
* **What it writes, beyond the chain rule.** `d/dx f` of a state that has a state for its derivative -- one defined
  by a row `a - d/dx f = 0`, the rows the order reduction writes among them -- is that state: the ALE term is
  `X_t a`, a mass coefficient the method of lines takes, and a boundary condition on the derivative reads the
  auxiliary (so the natural flux conditions of the Galerkin closure see it). A balance or definition row in which a
  `1 / J` appears is written TIMES J: the interface plan weighs the two sides of an element boundary by the reference
  elements' weights, and with the metric in the rows that is the weighting by the physical widths (the weighting
  DAESLV_molburger_elem measured). `1 / J` is carried as a placeholder while the row is rewritten, so the row
  holds no `J / J`: `J ( u_t - X_t q + u q ) - eps q_xi` for Burgers, the row one writes by hand.
* **`EqnOptions::reference_frame`** (new): a row written in the reference coordinate -- the rows of the map itself,
  its definition, the equations that move it -- is left as declared, and so are the rows the order reduction mints
  from it (an integral named as a state keeps the coordinate of the row it came from).
* **Gates: the rows written by hand, to round-off.** DAESLV_molmove (new): an analytic map
  `x = xi + a t xi (1 - xi)`, Burgers against Cole-Hopf, both solvers -- declared in x against the rows by hand at
  the nodes, 1.7e-14 under the method of lines and 0 on OCFESLV; `u_xx` declared (the order reduction's auxiliary
  carries the ALE term), 1.1e-14; the identity map against the fixed mesh, bit for bit; the output `OpI( u, x )`;
  J not given on OCFESLV (the collocation's derivative of the map), 1e-15. DAESLV_molburger_elem (F): breakpoints
  as lumped states and hats, frozen, prescribed and moved by the mesh equations under both closures, 1e-13.
  DAESLV_molburger_move (G): the map a field with its own PDE, 6e-13 against the hand rows written times `x_xi`
  (`--weighted`); the rows as that study declared them, not times `x_xi`, differ by 6e-8.
* The three declarations of the convective term in x -- `u u_x`, `( u^2 / 2 )_x`, their split -- give ONE
  discretisation, the hand rows with `u q`: the order reduction reads `u_x` from `q` there, as it does on a fixed
  mesh. The three hand forms in xi are three discretisations on a moving mesh (they differ by 9e-8 at eps = 5e-2).
* Refused by `setup()`, by name: a second moving direction; a derivative of order above one, or a mixed one, along x
  after the reduction; an evaluation or an output at a fixed x inside the direction; transitions; a map that holds
  a derivative, an integral or an evaluation. Under
  CLOSURE_GALERKIN, a boundary row that differentiates along the moving direction a state whose auxiliary is not
  that derivative is refused (the condition is to be written on the auxiliary).
* Not built: an output written in the reference coordinate (a diagnostic of the mesh: the model declared in x has
  physical outputs only); Python bindings of the call and of the option.
* Two things the rewrite met, closed. A LINK row the order reduction mints from a declared row did not know that
  row's options. An INITIAL row of a field that reads a LUMPED state -- `u(0) = u0( x )` with x an expression of the
  breakpoints -- left the lumped state unbound when the row was composed at a node, and the composition threw an
  exception that no caller catches; the lumped state is bound to its column.

### A coordinate map: quantities of one element, with no new operator

The second piece of the moving mesh as an internal transformation was to be an operator for the mean of an expression
over one element (the monitor of a mesh equation, the width of an element). Measured first, it is not needed: the
collocation already has every such quantity, as the DERIVATIVE of a piecewise-linear function of the coordinate,
which it takes element by element and exactly. With N elements on the reference coordinate xi in [0, 1]:

    the indicator of element k     OpP( max( 0, N xi - k ) - max( 0, N xi - k - 1 ), xi ) / N
    the Jacobian of the map        OpP( X, xi )           (N times the width, for breakpoints times hat functions)
    an integral over element k     OpI( indicator_k * f, xi )

so the mesh equations of DAESLV_molburger_elem are declared with no input at all -- that driver gave the indicators
and the width as inputs attached to the nodes, the one piece of plumbing the caller had to supply -- and
`set_coordinate_map( x, X )` needs no J under the method of lines. What stood in the way was three limits of the
existing machinery, each lifted where it was:

* **Method of lines: a derivative in a mass coefficient** -- `( 1 + u_z^2 ) u_t`, the ALE term `x_t u_xi / x_xi`, the
  Jacobian of a map -- was refused ("it holds a derivative"). A first derivative along a spatial direction of the row
  has a value from the unknowns of the row's ELEMENT: the operand at each node of the element along that direction,
  by the weights of the differentiation matrix at the row's node. `OCFEMOL::t_MassTerm::deriv` carries them (the
  operand may hold a derivative in turn), `mass_expression` composes them. One-sided at an element boundary, as the
  row is. Still refused, by name: a derivative of order above one in a coefficient, or along a direction the row
  does not span.
* **A coordinate read under an integral in a lumped row** -- `c(t) = int x u dx`, or a hat function of the
  coordinate in the integrand of a breakpoint's row -- was counted as a direction of the row, and `setup()` threw
  "setminus: not a subset". A coordinate read by an expression is now treated as a variable declared over that one
  direction: an integral or an evaluation along it consumes it, as it does a state's.
* **Order reduction: the derivative of a piecewise function of the coordinate** (max, min, |.| of an expression
  reading the coordinate) was expanded by the chain rule into a step function: one value at a kink, where the
  derivative has two, one for each element (and the structural pass has no step function: "structural residual pass
  failed (unknown exception)"). The partial is left to the collocation, which has it element by element, exactly
  where the kinks are at element boundaries. A smooth operand is expanded as before.

* Gates. DAESLV_molburger_elem (G), at tolerance 1e-10, against the rows with the indicator inputs: a prescribed
  motion with the width from the ramps, 1.2e-14; the mesh equations with the integrals over the elements from the
  ramps, and the width too, 9.3e-10 (eps = 5e-2) and 1.2e-9 (eps = 1e-2 under CLOSURE_GALERKIN), with one unknown
  FEWER per element (179 for 189: the N integrals are no longer named as states); the model declared in x with J not
  given, 2.3e-11. DAESLV_molmove (D): J not given under the method of lines against J given, 4.3e-11; the lumped row
  `c = int x u dx` on a fixed and on a moving mesh. DAESLV_molmass (D): `( 1 + u_z^2 ) u_t` against the first-order
  form where `q = u_z` is a state -- 1.1e-10 on one element; 9.7e-6 on 4 elements of 6 nodes, where the two differ
  as discretisations (the derivative one-sided at an element boundary, the state continuous; 2.8e-4 under
  CRONOS_GALERKIN, where the auxiliary of `u_zz` is one-sided and the declared `q` is not). DAESLV_molburger_move
  (F): the ALE term written `x_t u_xi / x_xi`, refused until now, runs (4.5e-6 against the exact solution).
* The integrals being algebraic unknowns or not is seen by the integrator: at tolerance 1e-8 the two declarations of
  the mesh equations differ by 6e-8, at 1e-10 by 1e-9. Same scheme, different error control.
* A statement of the 12 Nov entry below is struck: "a coefficient holding ... an integral or a point evaluation ...
  is refused by name". It was never measured. The order reduction names an integral or a point evaluation as a
  state before the coefficient is bound, and the model runs: `( 1 + int u^2 dz ) u_t` and `( 1 + u(0.5)^2 ) u_t`
  against their divided forms, 1.6e-10 and 6.1e-11 (DAESLV_molmass (D), now gates). The refusal stays in
  `_bind_at_node` for what reaches it.

### Moving meshes under the method of lines: a first study

* **Burgers' equation by the method of lines** (DAESLV_molburger, new): the MoL port of OCFE_Burger_fixed, against
  the Cole-Hopf solution and OCFESLV. On 10 x 8 LGL at eps = 5e-2 MoL is within 8e-7 of the exact solution under
  IC_STRONG and IC_TRACE; OCFESLV on the same spatial mesh converges to it as its time mesh is refined (2e-4 on 5 time
  elements, 5e-7 on 40). The second-order and the conservative declarations give the same answer; IC_WEAK takes the
  conservative one and refuses the others' non-constant convective coefficient by name. On the fixed mesh the error
  grows from 8e-7 to 5e-3 between eps = 5e-2 and 1e-2 for both solvers, and eps = 1e-2 takes 40 uniform elements to
  reach 1e-5.
* **The same equation in moving-mesh coordinates** (DAESLV_molburger_move, new): the mesh map `x(t, xi)` declared as
  a state with MMPDE5 and a smoothed arc-length monitor, in today's FFModel, the two evolution rows as one writes
  them, `u_t - x_t q = eps q_xi / x_xi - u q` and `tau x_t = g_xi`. What it gates: the coordinates alone (a prescribed
  motion: 2e-7); the solution kept to 1e-5 for tau from 100 to 1e-2; at eps = 1e-2 the moving mesh 8.6x closer to the
  exact solution than the fixed one on the same 80 nodes; the three things the study first wrote around, below; the
  sensitivities of `int u dx` and of the mesh displacement to eps and tau through the moving mesh (forward = central
  difference to 1e-5, adjoint = forward to 1e-6); and what is refused by name -- the ALE term with `u_x` written as a
  derivative, the mesh speed as an algebraic state, a consistent initialisation whose line search stalls. What
  `--repro` shows and does not gate: the unsmoothed monitor (no integration for tau <= 1), the tangling of the
  degree-7 mesh map at eps = 5e-3, and the adjoint of the substituted form, whose backward integration stops.

* **Moving elements** (DAESLV_molburger_elem, new): a prototype in which only the element boundaries move --
  breakpoints `s_k(t)` as lumped states, the map affine in each element, MMPDE5 differenced at the breakpoints on the
  element's mean arc-length monitor smoothed over its neighbours. Declared in today's FFModel: the element width at a
  node is a sum over indicator inputs on 2 nodes per element, the evolution row carries the rates of the lumped
  breakpoints, the mesh rows read the field through integrals. On the same 80 nodes and over six end times from 0.25
  to 0.5 it stays below the fixed mesh at eps = 5e-2, 125x below it at 2e-2 and, at eps = 1e-2, 770x below 10 fixed
  elements and 36x below 20 (8.9e-5 against 6.9e-2 and 3.2e-3), with 189 unknowns where the field mesh map has 560.
  The fixed 10 x 8 mesh's 5e-3 at eps = 1e-2, t = 0.5 -- the reference of DAESLV_molburger_move (C) -- is a placement:
  the front is then at a breakpoint, and the same mesh is at 2e-2 to 7e-2 at the five earlier times.
  **The interface row weighs its two sides as their rows are written.** With the evolution row written times the
  element's width, a 50x smaller element cut into a uniform mesh leaves the error unchanged (7.5e-7); the fixed mesh
  declared on those breakpoints, whose rows weigh the sides equally, is at 5.7e-6 (see `INTERFACE.ROW_WEIGHT`
  below), and on moving elements at eps = 1e-2 the unweighted row lets a node-to-node error grow 25x between
  t = 0.25 and 0.5. At eps = 5e-3 the run completes (the field map tangles) and 16 moving elements are below 40 fixed ones, but
  the error grows 100x after the front has formed -- see the next entry; the unsmoothed monitor gives no usable mesh.

* **Why the error grew on moving elements at eps = 5e-3, and that it is the fixed-mesh scheme's**
  (DAESLV_molburger_elem (D), with an instrument: the growth rates of the semi-discrete system, the finite eigenvalues
  of `-F_y v = lambda F_y' v` at the end of a solve). The system has ONE growing mode, of rate about 0.22 max |u_x| (20
  at t = 0.25, where max |u_x| = 91): the top Legendre mode P7 of each element, alternating from one element to the
  next (measured on the nodes: 1, 0.412, 0.324, 0.294, P7's values there). Its derivative vanishes at the interior LGL
  nodes and cancels in the interface rows, so the auxiliary `q = u_x` does not see it and the diffusion never damps
  it; where the solution is compressive the term `-u_x du` amplifies it. The same rate is found on the moving mesh
  frozen (20.2) and on 40 fixed uniform elements (18.7), where the mode stays below the resolution error; on CGL nodes
  (7.8 against 7.7 at eps = 1e-2: T7 there); none at eps = 5e-2. Equal interface weights double it (45). The three
  declarations of the convective term -- `u q`, `(u^2/2)_x`, their split -- give one discretisation, to every digit.
  Damped in each element by hand (`u_t = ... - kappa c_k P7`, `c_k` the mode's amplitude as a lumped state), the growing
  mode is gone and 16 moving elements stay below 1e-5 over six times at eps = 5e-3 (1.7e-3 undamped; 40 fixed
  elements: 3e-3), 24 below 3e-5 at eps = 2e-3. A diagnosis and a model-level cure; the library's own treatment of
  that mode is open.

### Interface plan: the Galerkin closure

* **`INTERFACE.CLOSURE`** (new): `CLOSURE_COLLOCATION` (default: the plans as they were) or `CLOSURE_GALERKIN`, on
  OCFESLV and under the method of lines. It is an option OF the impositions that keep continuity rows, not an
  imposition: the closure says which continuity claims are made at an element boundary and which rows receive them;
  `INTERFACE.IMPOSITION` says how they are imposed, as before. Read under IC_STRONG (the multipliers eliminated) and
  under IC_TRACE (the multipliers kept as unknowns): the two give the same solution (measured: 2e-11 between them
  under the method of lines, 1e-15 on OCFESLV). Refused by name under IC_WEAK, which has no continuity row to close.
* **What it is.** A FIELD keeps one value at an element boundary, exactly, and its AUXILIARIES -- the first
  derivatives an order reduction introduces -- keep their two one-sided values. The field's multiplier is received by
  the rows that differentiate its auxiliaries (the balance rows), each with the reciprocal of its element's end-node
  quadrature weight; eliminated, it leaves one row for the two copies at the face,
  `w_l R_l + w_r R_r + c (a_r - a_l) = 0`: the two sides by their weights and the jump of the flux, `c` the row's
  coefficient of the auxiliary's derivative. No strength to choose and no weighting option: on Gauss-Lobatto nodes it
  is the spectral-element method with quadrature at the nodes.
* **The LINK rule: which states are auxiliaries.** A state is an auxiliary when the row that defines it has the role
  `EqnRole::LINK` and differentiates another state across the face. The rows `reduce_order()` writes are such rows: a
  model declared with `OpP( OpP( u, x ), x )` needs nothing. A first-order form written by hand declares its
  definition rows (`q - OpP( u, x ) = 0`) with the role LINK; declared INTERIOR, `q` is a field, it is made continuous,
  and the closure is CLOSURE_COLLOCATION's with the widths as weights, digit for digit (gated). The state a LINK row
  defines is the one named by `EqnOptions::defines`, else the one state the row is linear in without differentiating
  it; a LINK row for which neither says is refused by name. Documented with `OCFEBASE::Options::Closure`,
  `EqnRole::LINK` and `EqnOptions::defines`.
* **The flux-condition rule: boundary conditions.** A BOUNDARY row on a face of a Lobatto direction that reads there
  an auxiliary of that direction which a balance row differentiates -- a Neumann, Robin or Danckwerts condition,
  written on the auxiliary or on the derivative of its parent -- is imposed the NATURAL way: its row becomes the
  balance row at the boundary node, by that node's quadrature weight, with the condition's residual `B` in place of
  the one-sided flux in the boundary term, `w_end R +- ( c / beta ) B = 0` (+ at the lower face, - at the upper),
  `beta = dB/da`. The count of rows is unchanged; the field at that node becomes a differential unknown. Nothing is
  asked of the model -- the balance row is the one declared on the interior, the condition the one declared on the
  face -- and the same model runs under both closures. A condition that reads fields only (Dirichlet) stays a row of
  its own. Refused by name: a condition that reads more than one such auxiliary; a condition with no balance row to
  go to, or whose auxiliary it does not determine; a condition declared where its balance row is collocated too.
  Under the method of lines `IMPOSITION.NEUMANN_NODE`, a choice between two collocated
  treatments of that node, is not read for a condition imposed the natural way (same digits either way; under
  CLOSURE_COLLOCATION, NEUMANN_DIFFERENTIAL has 6.9e-4, 1.1e-5 and 2.1e-7 on the problem of the table below, where
  NEUMANN_ALGEBRAIC has 5.4e-4, 6.2e-6 and 8.7e-8).
* **The node rule: edges and corners, in any number of space directions.** The elements are tensor products, and on
  the interior of a face the row above is the row of every node (the weights of the directions along the face divide
  out). Where several faces pass through a node the masks of a collocated model give the node to ONE of their
  conditions; the natural form does not go by the masks. A node on a face whose condition for the balance row is
  essential (Dirichlet) is that condition's, whichever condition the masks gave it to. Otherwise the node's row is
  the balance row with the flux condition of EVERY face through it, `R + sum_faces +- ( c / beta ) B / w_end = 0`,
  each with the end weight normal to its own face, the conditions read at the node whether or not they were declared
  there. The declared row is replaced by one row per set of nodes (the interior of the face, each edge, each corner)
  where these differ. Refused by name: a flux condition declared on an edge or a corner alone. Convection-diffusion
  on the unit square and cube (D = 0.02, U = (1.3, 0.7, 0.4), manufactured), Robin on x = 0, Neumann on the lower
  faces of y and z, Dirichlet on the upper faces, declared as a collocated model would; max nodal error at t = 0.5,
  the method of lines; the Galerkin numbers are those of an emulator of the scheme, written first, to every digit
  shown:

  | elements x nodes | CLOSURE_COLLOCATION | CLOSURE_GALERKIN | CLOSURE_GALERKIN, Dirichlet on every face |
  |---|---|---|---|
  | 2-D, 2 x 2 of 5 x 5 | 6.5e-2 | 5.636e-2 | 1.312e-2 |
  | 4 x 4 of 5 x 5 | 4.5e-3 | 9.209e-4 | 3.621e-4 |
  | 3 x 3 of 6 x 6 | 3.9e-3 | 1.189e-4 | 1.769e-4 |
  | 3-D, 2 x 2 x 2 of 4 x 4 x 4 | does not set up (structural index > 1) | 1.003e-1 | 1.275e-1 |

  On OCFESLV (10 x 4 Radau nodes in t) 4 x 4 gives 9.208e-4; IC_TRACE gives IC_STRONG's values to 3e-11. With the
  corners left to the masks the emulator has 8.5e-5 for 7.1e-6 on 8 x 8 elements, and a growing mode on 2 x 2: the
  corner between the two flux faces then carries one of its two conditions.
* **Where the faces of several directions meet inside the domain** (four elements in 2-D, eight in 3-D) the copies of
  a balance row are summed by the products of their weights, with the flux jump of each face. The plan's corner rule
  -- which drops the continuity claims that are redundant there -- had dropped an auxiliary's claim and, with it, one
  of the four flux jumps: 5.16e-4 for 3.62e-4 on the 4 x 4 mesh above with Dirichlet conditions, found against the
  emulator. The jump is a term of the node's row, not a condition: the auxiliaries' edges are now kept there.
* **Why.** CLOSURE_COLLOCATION makes the auxiliary continuous too and sums its definition rows, and the top Legendre
  mode of each element is then invisible to `q = u_x`: on Burgers the semi-discrete system has a growing mode of rate
  about 0.22 max|u_x| (above). Under CLOSURE_GALERKIN it is not there: on 40 fixed elements at eps = 5e-3 the largest
  growth rate goes from +18.7 to 0.0. Measured against exact solutions, the numbers an emulator of the scheme gave
  before it was in the library:

  | max nodal error | CLOSURE_COLLOCATION | CLOSURE_GALERKIN |
  |---|---|---|
  | Burgers, 8 Lobatto nodes: eps = 5e-2, 10 elements, t = 0.5 (MoL) | 7.8e-7 | 2.3e-9 |
  | the same with an element of width 0.002 cut in | 5.7e-6 (7.8e-7 with ROW_WEIGHT_WIDTH) | 2.3e-9 |
  | the same on OCFESLV, 40 x 6 Radau nodes in t | 7.8e-7 | 2.1e-9 |
  | eps = 1e-2, 20 elements, six end times | 3.2e-3 | 1.3e-4 |
  | eps = 1e-2, 40 elements | 2.8e-5 | 3.1e-7 |
  | eps = 5e-3, 80 elements | 6.1e-5 | 3.5e-7 |
  | eps = 1e-2, 10 MOVING elements (DAESLV_molburger_elem) | 8.9e-5 | 2.3e-6 |
  | eps = 5e-3, 16 moving elements, nothing damped | 1.7e-3 (1e-5 with the mode damped) | 1.2e-6 |
  | Convection-diffusion (U = 1.3, D = 0.02), 6 nodes, Robin inlet, Neumann outlet: 3 elements (MoL) | 5.4e-4 | 9.8e-5 |
  | 6 elements (the same on OCFESLV, 40 x 6 in t) | 6.2e-6 | 9.2e-7 |
  | 12 elements | 8.7e-8 | 8.5e-9 |
  | the same with Dirichlet ends, 3 / 6 / 12 elements | 2.1e-4 / 5.2e-6 / 7.2e-8 | 1.9e-4 / 1.3e-6 / 9.4e-9 |

  The flux conditions cost nothing against Dirichlet ends. At a Neumann outlet the value itself gains most:
  DAESLV_molsat's rod (degree 4, 12 elements, `u_z = 0` at the outlet, the outlet value and the integral against the
  closed form) goes from 5.0e-8 to 7.3e-12 under `CRONOS_GALERKIN=1`, its Peclet-10 column on 6 elements from 1.5e-5
  to 2.7e-10 (one mesh each: the rate is not measured). With the conditions left collocated under the closure the
  three numbers were 5.1e-4, 7.6e-6 and 1.4e-7: no gain, which is why the rule is part of the closure. The unknown
  count is CLOSURE_COLLOCATION's. On moving elements the weights are those of the reference elements and the metric
  is in the rows, so the widths of the moment weigh the two sides with no option of the plan involved.
* **The coefficient of the flux jump** is taken from the row, `d(row)/d(d_x a)`. A constant is used as it is. An
  expression -- `D(u)` in `D(u)*OpP( OpP( u, x ), x )`, a parameter -- is evaluated at the face's node on the row's
  element, by the evaluation that gave the row; in divergence form, `OpP( D(u)*OpP( u, x ), x )`, the order reduction
  makes the flux the auxiliary and the coefficient is 1. A nonlinear diffusion with a manufactured solution, 4
  elements of 6 nodes: 7.1e-7 in divergence form (CLOSURE_COLLOCATION 1.4e-5), 1.0e-8 written `D u_xx + D' u_x^2`
  (5.1e-7).
* **What it covers.** Directions whose elements have Gauss-Lobatto nodes (and, since 24 Nov, Chebyshev-Gauss-Lobatto
  nodes: the section above); elsewhere -- OCFESLV's time direction, on Radau nodes -- the plan is
  CLOSURE_COLLOCATION's. Refused at setup, by name: an auxiliary along a direction whose elements have no node at
  each end; an auxiliary that another definition row differentiates (an operator of order three or more); a
  coefficient that is not a constant in a row that also holds an integral or a point evaluation; a LINK row that does
  not say which state it defines.
* **What it costs: an auxiliary read at a face.** Under the closure an auxiliary at an element boundary is a
  one-sided derivative, less accurate there than the continuous one. OCFE_PDE20f under `CRONOS_GALERKIN=1`: the
  field's error goes from 4.5e-6, 4.8e-6 and 3.9e-6 to 1.8e-6, 1.8e-6 and 1.4e-6 on its three models; a state
  defined algebraically as `u_z` (model C) goes from 4.3e-5 to 1.5e-4, and that model's IC_STRONG cells leave their
  tolerance on it. The fields are what the closure improves.
* **Measured, not gated.** The 2-D heat equation of DAESLV_molgate on Lobatto nodes (5 x 5 per element): 1.4e-4 on
  4 x 4 elements and 1.4e-5 on 6 x 6, where CLOSURE_COLLOCATION has 1.4e-3 and 3.3e-4 (3.0e-4 and 7.0e-5 before the
  flux jump was restored where four elements meet). The convection-diffusion problem above on 8 x 8 elements of
  5 x 5 nodes: 7.11e-6 with the flux conditions (the emulator: 7.115e-6); in 3-D on 2 x 2 x 2 elements of 5 x 5 x 5
  nodes: 5.653e-2, the emulator's.
* **A transition whose data jump across element boundaries** (DAESLV_moltime (H2): `u(tau+) = u(tau-) + w(z)`, `w`
  on 2 nodes per element) is not conservative under CLOSURE_GALERKIN: the face's value takes the increment of ONE
  side (the copy that is the differential unknown), where the closure's own mass row asks for the weighted mean of
  the two. Value off by 1.9e-3 there, and the sensitivities to the two face values of `w` by 10 % each way; with `w`
  continuous, 4.5e-6. CLOSURE_COLLOCATION applies the transition at the same nodes and does not show it: there the
  six sensitivities are all h/2 to 2e-4, so the face's own value carries no weight in what it conserves (an inference
  from those numbers). Not changed here.
* `CRONOS_GALERKIN=1` makes every plan asked for IC_STRONG or IC_TRACE take the closure, for a sweep of drivers
  without editing them (doc/ENVIRONMENT.md). Plans under CLOSURE_COLLOCATION are unchanged: the DAESLV method-of-lines drivers
  and the OCFESLV drivers swept give the same output, line for line.
* Gates: DAESLV_molburger (E), on both solvers -- the emulator's numbers, the LINK rule, the two forms of the
  nonlinear diffusion, three of the four refusals (the integral case is not gated: an integral over the whole domain
  is a lumped state by the time the row is evaluated, and such a row is taken); (F), the flux conditions against the
  emulator on both solvers, IC_TRACE against IC_STRONG, the refusal under IC_WEAK; DAESLV_molburger_elem (E), the
  growth rates and the moving elements; DAESLV_molnatural (new), two and three space directions against the
  emulator -- the closure where four and eight elements meet, the node rule on both solvers and under IC_TRACE, the
  refusal.

### Interface plan: elements that differ in width

* **`INTERFACE.ROW_WEIGHT`** (new; `ROW_WEIGHT_EQUAL`, the default and today's behaviour, or `ROW_WEIGHT_WIDTH`),
  for IC_STRONG and IC_TRACE on OCFESLV and under the method of lines. An interface multiplier enters the two
  collocation rows at a face, and eliminating it leaves one row: their combination. With the same coefficient in both
  it is their plain sum; with each coefficient divided by the receiving element's width it is `h_l R_l + h_r R_r`, the
  weighting of a Galerkin element. On Burgers at eps = 5e-2, 10 x 8 LGL with an element of width 0.002 cut in at
  x = 0.4 -- a refinement -- the error goes from 7.8e-7 to 5.7e-6 with equal weights and stays at 7.7e-7 with the
  widths (OCFESLV on 40 time elements: 1.2e-6, 6.1e-6, 1.2e-6). On a domain declared with uniform elements the factor
  is exactly 1 and no digit changes. `CRONOS_ROW_WEIGHT = WIDTH | EQUAL` forces the option for a corpus-wide
  comparison (doc/ENVIRONMENT.md). The default is left at EQUAL until that comparison is run. Gates:
  DAESLV_molburger (D), both solvers; DAESLV_molburger_elem (A), where the fixed mesh under WIDTH is the frozen
  moving-element system node by node.

### Method of lines: what the moving mesh needed

* **A mass coefficient that is not a number** -- `M( z, u, q, p ) u_t = R`, the coefficient reading a coordinate, an
  input, the row's own state or an algebraic one -- was refused ("this hand-over takes constant mass coefficients
  only"). It is now composed at the row's node, as an INITIAL row is: the fields it reads are their unknowns there,
  an input its value there (its interpolant, for an input on its own collocation), and the integrator takes
  `M( x ) x_t + R = 0` as it takes any DAE. At an interface the row is the sum of the two sides' rows (the fold of the
  exact elimination), each side's coefficient at its own node. A coefficient holding a derivative, an integral or a
  point evaluation has no value at a node and is refused by name, with the remedy: name the term as an algebraic
  state (superseded 14 Nov: a first derivative is taken through the element's nodes, and an integral or a point
  evaluation never reached the refusal -- see "quantities of one element" above). A model with constant coefficients
  is built as before. `OCFEMOL::t_MassEntry::coeff` is now the constant part and `terms` the rest; `OCFEMOL::mass_expression` composes an entry. Gate: DAESLV_molmass (new) -- each form
  against the same model divided by its coefficient, to 1e-9 where the coefficient is continuous across interfaces;
  a capacity that jumps at an interface, where the two are different discretisations converging to one limit (the
  undivided one from 2 elements on); forward, adjoint and central-difference gradients.
* **An INITIAL row reading two differential states** -- `u(0, xi) = u0( x )`, the mesh map `x` a state -- was taken as
  an initial condition of each, and the consistent initialisation was not square (207 initial rows for 138
  differential unknowns). It is the condition of the state it closes (the one it is affine in), the attribution
  OCFESLV's marching uses. A row reading one differential state is unaffected. Gate: DAESLV_molburger_move (D), an
  initial mesh that is not uniform.

### DAESLV, ODESLV: the consistent initialisation

* **Convergence to the round-off of the rows.** A residual cannot be driven below the rounding of the terms it
  cancels, about `eps sum_j |J_ij| |y_j|` for row i. A row carrying large terms -- one divided by a small time
  constant -- has that floor above the absolute `FTOL`; KINSOL then reached the root to the last bit and reported a
  line-search failure (-5; `|F|` = 2.4e-10 to 2.5e-8 for `FTOL` = 1e-10). A point where every row is below `FTOL` or
  within 10x of its floor is now the root. Only an iteration that gave up -- the line search, the iteration or step
  bounds -- is tested, so only what was a failure is concerned. Gate: DAESLV_molburger_move (D), the row divided by
  tau = 1e-3 against the row multiplied by it.
* **A stall far from a root is a failure.** An iteration that ran out of steps, or whose step fell below the step
  tolerance, was reported as the rank-deficiency diagnosis ("accurate only to about sqrt(FTOL)") whatever its
  residual, and the integrator started from that point: `|F|` = 41 after 200 iterations on the moving mesh, then
  "IDASolve to the stage boundary failed". The diagnosis now requires a residual no larger than `sqrt(FTOL)`; beyond
  it the solve fails, and says so with the residual and, under the line search, that plain Newton
  (`INITIAL.KIN.LINESEARCH = false`) may converge -- it does on that model. Gate: DAESLV_molburger_move (F).
* **DAESLV took `SOLVE.ASAINTERP` as HERMITE whatever it was set to.** The option is passed to IDAS. Gate:
  DAESLV_molmass (C).

## 5.2.0 (2026-11-12)

### Results that change from 5.1.0

Each was measured on the 5.1.0 tag against a closed form; the entries further down give the cause and the gate.
Work that used one of these should be run again.

* **ODESLV, forward sensitivities across a transition whose map reads a state it resets** -- `x(tau+) = d x(tau-)`,
  `x(tau+) = x(tau-)^2`, a coupled two-state map: off by 9e-2 to 0.75 on the gate models. An additive dose, a reset
  to a value and a map of states continuous at `tau` were exact, and so was the adjoint.
* **DAESLV, an output at a stop** (a transition): a value at `tau+` returned the value at `tau-`, and its forward
  sensitivities with it; the adjoint gradient of a value at `tau-` was taken on the `tau+` side.
* **DAESLV, point-form outputs** `add_output( f, {t}, {tau}, {side} )` returned `f` at the FINAL time.
* **DAESLV adjoint gradients:** an interior value of an algebraic state lost its direct dependence on a parameter
  (`z = u x`: `dz(0.25)/du = 0`); a value at `t0` was scaled by the mass matrix of its row (`2 x' = ...`: 2 for 1)
  and zero for an algebraic state; an integral whose integrand reads a parameter directly had that part NEGATED
  (`d/du int u dt = -1`).
* **DAESLV, sensitivities with respect to a time-varying input read by a transition or by an INITIAL row**
  (`x(tau+) = x(tau-) + g`, `x(0) = u(t0)`): zero, forward and adjoint. ODESLV was right on the transition;
  its `solve_fsens` failed on the INITIAL row.
* **Failures that are now results:** `SYMDIFF` on a model with a transition crashed (a segmentation fault, in Python
  too); a point-form output reading a time-varying input threw ("missing variable") in DAESLV.

Not measured again on 5.1.0, and described below: a row integrating over a direction it is not distributed over
(OCFESLV, `int (1 + u) dz` at a point), integrals on a multi-stage horizon (ODESLV, DAESLV), the interface plan on
`(t,x,y)` models whose time elements have more nodes than the spatial ones.

### DAESLV: models distributed in space by the method of lines

* **DAESLV takes a model distributed in space**, declared through FFModel exactly as for OCFESLV, and integrates it by
  the method of lines: the declared model is validated as by any solver, semi-discretised internally (OCFEMOL), and
  the semi-discrete DAE becomes the working model -- one solver, the declared model staying the user's. What MoL does
  not take yet is refused by name at setup.
* **OCFEMOL, the semi-discretisation (MoL phases 1-5).** It shares the collocation base with OCFESLV (OCFEBASE, below):
  the layout, the interface plan, the DOF audit and the sparse Jacobian. The model is read along `t` as
  `M(x) d_t x = R` (`FFModel::peel_evolution`, the per-row peel hoisted from BASE_DE); the mass matrix comes from the row
  provenance with the node-level DOF audit and the INITIAL rows as a stream of scalar expressions; the structural index
  along `t` is checked on the full model, and an index-2 PDE is reduced to index 1 automatically under
  `REDUCE_HIGH_INDEX`; a model with no spatial direction (an ODE, a DAE) is the DAE itself. The residual and its sparse
  Jacobian (compressed forward AD over the base's colouring) enter the integrator's DAG as external operations
  (`FFMOLRES` / `FFGradMOLRES`); algebraic components are kept out of IDAS's error test; a field without a continuity
  claim follows the fold rule. Gates: DAESLV_molsetup, DAESLV_molgate (the heated rod and PDE5's 2-D heat equation
  against OCFESLV and exact solutions), DAESLV_molbench, DAESLV_molsens (the PSA column).
* **DAESLV: the collocation options declared once.** `DAESLV::Options` derives from `OCFEBASE::Options` as
  `OCFESLV::Options` does, so `options.INTERFACE`, `.AUDIT`, `.DETERMINACY`, `.FATAL` are the same path on both
  solvers; `options.MOL` keeps the method of lines' own group (`NEUMANN_NODE`, `REDUCE_HIGH_INDEX`). The second copy
  of the groups under `MOL` is gone (`options.MOL.INTERFACE.*` -> `options.INTERFACE.*`, `options.MOL.IMPOSITION.*`
  -> `options.MOL.*`). `OUTPUT` stays the integrator's group. In Python `DAESLV.Options` is a `CollocationOptions`,
  `DAESLV.MOLOptions` the MoL group, the `NeumannNode` enumerators on `DAESLV`.
* **MoL on DAESLV (6a, 6b):** a model distributed in space declared through FFModel, solved by DAESLV with inputs,
  outputs and sensitivities by name; `tools/ci/build_deps.sh` patches SUNDIALS IDAS's order decision (an exactly
  constant state with an error-controlled quadrature stalled it at order 1).
* **MoL on DAESLV (6c): time-varying inputs.** Each spatial slot of a declared input over `t` becomes an input over
  `t` of the semi-discrete DAE with the declared collocation; declared DOFs and working parameters are matched as
  a bijection, so by-name values and gradient rows read as the declared DOFs. `ic_sens` now differentiates through
  the placeholders binding a time-varying input at `t0` (an INITIAL row `x(0) = u(t0)` had no sensitivity to `u`,
  in ODESLV and DAESLV alike), and such a row no longer counts as explicit for the bypass.
* **MoL on DAESLV (6c): transitions.** A declared transition is applied at its state's differential nodes, each
  component composed pointwise there (`OCFEMOL::transition_expressions`, the INITIAL rows' form: the integrator
  peels these rows, so no vectorised operation); the integrator's stop machinery re-solves the algebraic nodes and
  carries the sensitivities across. `FFMOLINI`/`FFGradMOLINI`, the vectorised Ini stream, retired for that reason.
* **MoL: trajectory outputs.** An output distributed over `t` is, for each spatial row of its spatial part, an output
  distributed over `t` of the semi-discrete model: one value per stage time its mask selects, as the integrators
  take such an output; distributed over space too, one trajectory per spatial node, space-major.
* **MoL: transitions reading an input.** An input uniform in space -- a parameter, or an input over `t` only -- is
  bound to its semi-discrete slot when the transition is composed at the field's nodes; an input distributed in
  space is refused by name.
* **MoL: a transition reading an input distributed in space** -- refused until now -- takes it at each node of the
  state it resets through the input's Lagrange interpolant there, a combination of its slots, exactly as an INITIAL
  row reads such an input (`OCFEMOL::_input_at_node`, shared; each Ini entry records its node); the stop machinery's
  sensitivities follow through the slots. An input declared over other directions than the state's is refused by
  name. DAESLV_moltime (H): `u(tau+) = u(tau-) + w(z)`, `w` on 2 LGL nodes per element against the field's 5 --
  on a pointwise field the closed forms exactly (value 4e-11, each DOF's gradient exactly h/2, forward and adjoint),
  on the diffusive rod the adjoint = the forward gradient to 8e-10.
* **MoL: the consistent initialisation starts from the declared profile at every node.** An INITIAL row at an
  algebraic node (a Dirichlet node, or by default a Neumann node) is set aside, the node being held by its
  boundary row; `OCFEMOL::init_seed` skipped those rows, so the node started from its reference value, and a
  boundary row with several roots could be met on the wrong one. On the heated rod with `D(u) = D0 (1 + beta u)`
  the flux row was met at `1 + beta u < 0`, a negative diffusivity: `u(2,1) = -1.02` against OCFESLV's `2.79`.
  The set-aside rows now seed their nodes too; DAESLV reports, at `DISPLAY_LEVEL >= 1`, how far the consistent
  initialisation moved such a node from its declared value (`initial_consistency_defect`, unread before).
* **MoL: the structural index of the semi-discrete system is checked at setup** (the MoL design's step 6, missing
  until now): a maximum matching of the algebraic rows to the algebraic unknowns on `Rc`'s dependency pattern. Full:
  index 1. Deficient: index >= 2, refused by name -- an interface multiplier minted by the plan with no algebraic row,
  a constraint row reading differential unknowns only. Under `IC_TRACE` every value-continuity multiplier has that
  form (the Hessenberg index-2 pattern; KINSOL's IC Jacobian singular); under `IC_STRONG` the replaced copy is
  algebraic and pinned, index 1 -- verified on every MoL driver of the corpus. `semi_discrete().n_alg_rank` reports it.
* **MoL: null-space elimination of the plan's multipliers that raise the index** (phase 9, step 2). A multiplier the
  structural check finds with no algebraic row -- entering exactly two differential rows with opposite equal weights,
  its constraint a linear row `x_L - x_R = 0` on the two copies of a node -- is eliminated: the copies merged, their
  rows summed (the multiplier cancels), the constraint row and the multiplier column dropped. Exact and drift-free;
  applied as a layer, the base keeping its full layout and the integrator seeing the reduced unknowns. Keyed on the
  finding, not the imposition: every value-continuity multiplier under `IC_TRACE`, and any `IC_STRONG` claim that
  would land the same way; kept-explicit multipliers pinned by algebraic rows are left alone. On the rod under
  `IC_TRACE` the merged operator's spectrum is `IC_STRONG`'s to every digit, and so are the solution and its
  sensitivities. Anything else -- a nonlinear constraint, a multiplier joining more than two copies -- is refused by
  name. Gate `DAESLV_molindex`; `DAESLV_molsetup` G2. The copies a multiplier joins are named by its CONSTRAINT, not by
  its rows' masses: a balance row may carry several mass entries (the PSA column's c1 balance carries `F d_t q1`), and
  only the constrained unknowns are merged. On that column under `IC_TRACE` (six value multipliers, five fields, a
  nonlinear isotherm) the result equals `IC_STRONG` to 4e-11 on values and 4e-10 on forward and adjoint gradients.
* **MoL: registered controls, fixed inputs and `fdiff`.** The working model under the method of lines is the
  semi-discrete one, swapped in for the declared one; three facts about the declared model did not follow the swap.
  (1) The control registry was not swapped with the declarations, so the working model set up with controls it does
  not hold and a model with a registered control was refused ("the control p has 0 DOFs in its declared function
  space but 1 parameters in the extracted model") -- and with it every `fdiff` product, whose direction inputs are
  registered: the registry is swapped with the declarations, and the sensitivity index is resolved once the
  bijection of declared DOFs and working parameters exists, through it. (2) `parameter_index` of a declared input
  was empty after setup, so the legacy `fdiff( {p} )` and `SYMDIFF` refused it ("p is not an input of the extracted
  model"); it now reads the same bijection. (3) A declared input FIXED with `fix_input` was silently free in the
  semi-discrete model -- a product's direction inputs lost their unit seeds, `dJ/dp` off by O(1): its values are
  carried to the semi-discrete slots; a fixed input varying in time is refused by name. Gate: DAESLV_fdiff (C), the
  rod with a transition and its source registered -- the Gateaux form by name and by `fdiff_seed_all`, and the
  legacy layout, each equal to `solve_fsens` to 3e-11.

### DAESLV: initialisation, sensitivities and adjoints

* **DAESLV: IDACalcIC retired.** The KINSOL consistent initialisation is the one corrector, at t0 and at every
  stage boundary; its `(y0, y'0)` now starts IDAS (the derivative was computed and discarded, with IDACalcIC
  repairing it after the solve by default). Gone with it: `INITIAL.SOLVER`, `CALCIC`, `TOUT1`, `NMAXIC`,
  `MAXJACIC`, `MAXNLIIC`, `LSOFFIC`, `STEPTOLIC` and DAESLV's unused `BYPASS_EXPLICIT` (ODESLV keeps its own).
  `stats.numIC` counts the t0 solve. Results move at tolerance level: IDAS starts from KINSOL's point.
* **DAESLV: the consistent initialisation converges to the integrator's tolerance.** KINSOL's point met the
  residual tolerance but pinned an ill-conditioned algebraic unknown only to ~1e-12, which IDAS error-tests at
  `ATOL`; a polish pass with KINSOL's scaled-step criterion in the error-weighted norm `1/(RTOL|y|+ATOL)` now ends
  every IC solve, at t0 and at each stop (`BASE_KINSOL::Knobs::RTOL/ATOL/WSTEPTOL`). This is what IDACalcIC did.
* **DAESLV: the consistent initialisation follows the integrator's linear algebra.** With `LINSOL = SPARSE` the IC
  solve (and its polish) factorises with KLU; it factorised dense whatever `LINSOL` said. `DAESLV_mol`, whose leg 1
  drives a 12 000-unknown space-time system through DAESLV: 514 s -> 48 s in the sandbox.
* **DAESLV: `ic_sens` and `ic_adjoint` factorise as the IC solve does.** One `_ic_factor` builds the IC system's
  Jacobian in the pattern the IC solve uses, transposed for the adjoint, on KLU under `LINSOL = SPARSE` and dense
  otherwise; the sensitivity seeds at t0 and the sensitivities across a stop, forward and adjoint, were dense
  whatever `LINSOL` said.
* **OCFESLV::solve() restores the caller's `std::cout` format** -- its diagnostics write through `_disp`
  (`std::cout` when the display level allows) and set `std::scientific` and precisions they never reset, so a
  driver's output after a solve printed in OCFESLV's format, not its own (OCFE_PDE5: `9.646e-08` where the driver
  asks for `9.6458e-08`). A guard at the top of `solve()` restores flags and precision at every return, nested
  marching and homotopy solves included. Output changes only in drivers that relied on the leaked format.
* **OCFESLV: KINSOL as an alternative nonlinear solver; Levenberg-Marquardt stays the default** -- `SOLVE.NLSOLVER =
  KINSOL` is an OPT-IN; the default stays `LEVENBERG_MARQUARDT`, decided after two corpus-wide sweeps with KINSOL
  forced (11 Nov 2026). KINSOL's limitations, as measured: it needs a SQUARE system (non-square ones are refused by
  name; LM solves them in the least-squares sense); a regular Jacobian at its iterates, or the QR fallback past a
  singular one (now taken automatically under SuperLU and SPQR); and on a problem with several roots the root it
  finds depends on the start, more sensitively than LM's (OCFE_AE2: from the driver's cold start KINSOL reaches a
  non-physical root, LM the physical one -- though LM too goes wrong from a warmer start). On the corpus, where both
  converge, the roots agree to round-off, KINSOL often converging tighter, at 1.1-1.25x LM's time on the
  continuation-heavy models. Details: `SOLVE.NLSOLVER = KINSOL`
  solves the collocation system with SUNDIALS KINSOL through BASE_KINSOL, inside `OCFESLV::solve()` on its own
  residual and assembly, so monolithic solves, marching windows and homotopy steps alike. Its knobs are `SOLVE.KIN`,
  the same `BASE_KINSOL::Knobs` as DAESLV's and ODESLV's `INITIAL.KIN`; `KIN.FTOL = 0` (the default) derives it from
  `RES_TOL` (times the smallest row weight, so the scaled stop implies `max|r| <= RES_TOL`); the factorisation follows
  `SOLVE.FACTORIZATION` (SUPERLU, KLU, UMFPACK, SPQR sparse, LAPACK dense -- `SOLVE_KLU` and `SOLVE_UMFPACK` are new,
  taken under KINSOL only); the scaling is OCFESLV's equilibration. Measured first (K0, five models, three starts each):
  the same roots as LM, KINSOL 15/15 once FTOL follows RES_TOL and the rows are equilibrated (a fixed 1e-10 had sat at
  a rod's round-off floor). `solve()`'s ending is shared by both solvers (`_solve_epilogue`). BASE_KINSOL takes the
  unknowns' and the residual's scaling separately and names the system in its messages (defaults unchanged). Taken
  where SUNDIALS' KINSOL headers are found; `CRONOS__WITHOUT_KINSOL` opts out. Gate OCFE_KINSOL: KINSOL = LM to 1e-10
  with every factorisation on a nonlinear-diffusion rod (monolithic and marching), steady Bratu, the PSA column, the
  rod under IC_TRACE and IC_WEAK; `SOLVE_KLU` under LM refused by name; forward sensitivities after KINSOL = LM's;
  homotopy (Bratu continued in lambda to 3.4 from zero) the same path and solution. `CRONOS_SOLVE_NLSOLVER = KINSOL`
  (or `LEVENBERG_MARQUARDT`) forces the nonlinear solver whatever a driver sets, for a corpus-wide comparison.
  After the corpus-wide comparison (11 Nov 2026): ONE unscaled assembly at the start serves the scaling, the pattern
  check and KINSOL's first Jacobian; the pattern is kept across solves of a plan and widened, with a restart, if an
  entry appears outside it; KINSOL stops at the first point whose unscaled `max|r|` meets `RES_TOL` (LM's own
  acceptance -- the derived scaled tolerance over-solved by orders of magnitude); `SOLVE_SPQR` maps to the new
  `SUPERLU_SPQR` (sparse LU, the QR for a setup whose LU is singular: LM's tiers under that setting); SPQR solves in
  one call; `[solve-cost]` under `SOLVE.VERBOSE`. Continuation-heavy models (OCFE_MBC2b, OCFE_MBC4): from 1.32-1.36x
  LM's time to ~1.2x, the rest in the linear algebra (not the QR-versus-LU choice, nor structural zeros: measured).
  KINSOL now solves the EQUILIBRATED system, as LM does -- unknowns y / c, residual r o F, Jacobian diag(r) J diag(c),
  with the core's own weights -- so every factorisation sees a scaled matrix; the SPQR backend also equilibrates what
  it is given. Diagnosed on OCFE_MBC5c (it failed at lambda = 0.01, residual 1.1e-5, in the forced sweep): SPQR's rank
  tolerance, relative to the largest column, discarded columns small only by their units on the UNSCALED Jacobian,
  so KINSOL took a minimum-norm step, not Newton's, and stalled; the stopping rule played no part (measured
  separately). Now OCFE_MBC5c passes in 1.25x LM's time; OCFE_MBC2b 1.12x, OCFE_MBC4 1.16x (from 1.32x and 1.36x).
  `SOLVE_SUPERLU` under KINSOL is now LU with the QR where the LU is singular (`SUPERLU_SPQR`, as `SOLVE_SPQR`): a
  singular start -- OCFE_ALGFIELD2's state x state product at zero, the Jacobian's p block zero at the first iterate --
  becomes a minimum-norm step instead of a failure; where the LU succeeds nothing changes, and a build without SPQR
  keeps SuperLU alone. A structurally rank-deficient system the caller opted past (`FATAL.REDUCED_DOF = false`, the
  setup audit's deficiency > 0) goes to the QR directly: SuperLU, handed one, called BLAS with an invalid dimension
  ('DGEMV parameter number 2', OCFE_PDE20e's case D), which aborts on some BLAS builds. `SolveReport::linear_solver`
  records the factorisation KINSOL used (Python: `SolveReport.linear_solver`). Gate OCFE_KINSOL (E) the singular
  start, (F) the deficient system routed to the QR -- each failing without its change.
* **KINSOL's sparse direct solvers: KLU, SuperLU, UMFPACK, SPQR** -- `BASE_KINSOL::Knobs::SPARSE_SOLVER` (`KLU`, the
  default; `SUPERLU`; `UMFPACK`; `SPQR`) chooses the factorisation under `SPARSE`, for DAESLV's and ODESLV's consistent
  initialisation (`options.INITIAL.KIN.SPARSE_SOLVER`) and for what builds on BASE_KINSOL. SUNDIALS wraps KLU itself;
  the other three are CRONOS' own SUNLinearSolvers (`src/sunlinsol_cronos.hpp`: SuperLU through its C API with the
  column ordering kept per pattern, UMFPACK with the symbolic analysis kept, SPQR by Q^T then R), each where its
  build flag is set (`CRONOS__WITH_SUPERLU`, now set by `CRONOS_WITH_SUPERLU` in CMake and `FLAG_SUPERLU` in
  `makeoptions.mk`, with `-lsuperlu` linked). Where Armadillo uses SuperLU, its declarations are used: both copies
  share SuperLU's include guards. The sparse path no longer needs KLU to be built; an unavailable solver is named.
  SuperLU_MT (threaded), which SUNDIALS wraps natively, is kept as a future option. Gate DAESLV_kinls: 2-D Bratu
  (1600 unknowns) to KLU's root with every backend in KLU's iteration count; DAESLV's consistent initialisation under
  MoL with each backend, KLU's outputs to 1e-14. Valgrind: clean. (The KINSOL extension of OCFESLV, K1b.)
* **BASE_KINSOL: an automatic Newton-step bound** -- unbounded under the line search, KINSOL's own without it.
* **DAESLV adjoint: one backward problem for every adjoined output.** The outputs' multipliers are stacked into
  one IDA instance with one step sequence and one block-diagonal matrix (KLU whenever there is more than one
  block or the forward factorises sparse), so the forward rows and Jacobian are evaluated once per backward
  residual rather than once per output. The backward Jacobian is analytic (it was built by difference quotients),
  and the quadrature sensitivity integrands read the memoised evaluation. The PSA column at 480 states, one
  parameter, two outputs: `solve_fsens` 4.7 s -> 2.6 s, `solve_asens` 6.1 s -> 3.9 s, against 0.6 s for the solve.
* **DAESLV adjoint: a transition reading a time-varying input.** `ic_adjoint` lacked the placeholder term
  `-(dF/dq . dq/dp)^T mu` that `ic_sens` has had since 6c, so the adjoint gradient with respect to such an input
  was zero (`x(tau+) = x(tau-) + g`: forward `dJ/dg = (1, 0)`, adjoint `(0, 0)`; ODESLV was right). Pointwise and
  under MoL alike.
* **ODESLV adjoint: an INITIAL row reading a time-varying input** (`x(0) = u(t0)`) had a zero adjoint gradient in `u`:
  ODESLV closed its adjoint at t0 by differentiating `f0 + lambda . IC(p)` symbolically, and `u(t0)` reaches the IC
  expressions through a placeholder that derivative does not see. When the start system carries input placeholders,
  the initial-condition chain is now taken as DAESLV takes it -- `(lambda + df0/dx)(t0) . dx0/dp`, `dx0/dp` from
  `ic_sens` on the start system -- the symbolic route unchanged otherwise. DAESLV_moltime (C) now asserts ODESLV's
  adjoint (it reported it).
* **ODESLV forward sensitivities: a transition's jump is linearised at the state BEFORE it.** At a transition the
  sensitivities jump by the map's linearisation, `s(tau+) = M_x s(tau-) + M_p`; the forward sweep read it at the
  state AFTER the jump, the states being overwritten first. Exact where the map's derivatives read no state that
  jumps there -- an additive dose, a reset to a value, a map of states continuous at `tau`: every transition gated
  until now -- and wrong otherwise: `x(tau+) = d x(tau-)` gave gradients off by 9e-2, `x(tau+) = x(tau-)^2` by
  0.12. The adjoint (it reads the recorded state at `tau-`), DAESLV and OCFESLV were right; the `fdiff` product
  found it, agreeing with them and not with `solve_fsens`. In 5.1.0 too. Gate: ODESLV_TRANSmulti (B), a two-component
  map reading both states it resets -- forward, adjoint and the `fdiff` product against the closed form (forward off
  by up to 0.31 on the unfixed tree; A, the driver's model until now, is blind to it).
* **DAESLV adjoint: one backward matrix and linear solver per backward problem, all freed** -- all but the last leaked
  with two or more adjoined outputs (valgrind on DAESLV_quadacc). Backward problems honour the step controls.
* **DAESLV: one-sided outputs at a stop.** At a stage time where the integrator stops, a value at `tau+` now reads
  the stop system's solution -- the jumps applied, the algebraic states re-solved on the new rows -- with the
  forward sensitivities there, and the adjoint seeds each output on its own side of the stop's transpose: `tau+` on
  the arriving stage's rows at the stop's solution, `tau-` beyond the transpose on the stage before. The forward
  read `tau-` for `tau+` and the adjoint `tau+` for `tau-` -- on differential states across a transition, explicit
  or implicit, on algebraic states at an input jump or across a transition, and under the method of lines. BASE_DE
  routes a `tau+` term after the stop for a solver whose stops are SOLVED (`_stop_is_solved`, which
  `_transitions_in_ic_system` becomes: one fact, two consequences); ODESLV, whose stops are explicit maps, keeps
  composing the map into the term. Gate: DAESLV_sides (new), ODESLV_SIDESgate's model and six DAE cases.
* **DAESLV adjoint: four defects DAESLV_sides found beside it.** (1) An interior value of an ALGEBRAIC state lost
  its parameter derivative through its row (z = u x: dz(0.25)/du = 0): the interior re-seed now returns the direct
  term `-F_p^T w` of the extended system, as the final-time seed did. (2) A value at t0 had `(df/dx)(t0)` added to
  the multipliers, in EQUATION space -- scaled by a mass matrix, an algebraic state's lost; it now joins
  `Jyp^T lambda(t0)` in state space in the initial-condition term. (3) An integral whose integrand reads a parameter
  directly (`int u dt`, `int u x dt`) had that part of its gradient NEGATED: the backward quadrature's sign. (4) With
  several adjoined outputs, every output received the first one's direct term `df/dp`; each now has its own. And an
  output reading neither a state nor a quadrature (an input's value at a time), refused, has its direct term as its
  gradient, as in ODESLV.
* **DAESLV: a transition reading a FIXED input.** The stop system's transition rows were assembled without the
  fixed inputs' values, which the residual rows already substitute ("missing variable d1[d]" at the first stop of a
  product whose transition reads a direction input): the one substitution is applied to both. Gate: DAESLV_fdiff (B),
  legacy layout.
* **DAESLV: transition times off the element boundaries**, as in ODESLV. The integrator stops at every transition
  time, so `tau` need not be an element boundary of `t` (it was refused, by OCFESLV's rule, which OCFESLV keeps): a
  declared transition, the transition the lift of a nonlinear output at an interior time declares, and under the
  method of lines. A `tau` outside the horizon stays refused. Gates: DAESLV_trans (C) (it asserted the refusal) and
  (C2), DAESLV_moltime (D2).

### Outputs

* **DAESLV: point-form outputs.** `add_output( f, {t}, {tau}, {side} )` read `f` at the FINAL time whatever `tau` (or
  failed on a time-varying input: "missing variable"); the conversion to `FFEval( f, t, tau, side )` that ODESLV has
  had since 9 Oct is hoisted into BASE_DE, so both integrators share it. Gate: DAESLV_outputs (E), the point form =
  the expression form in value, forward and adjoint gradients (it aborted on the unfixed tree).
* **Outputs that are NONLINEAR functions of horizon integrals and point evaluations**, on ODESLV, DAESLV and
  under MoL (refused before: one record or an affine combination). Before the model sets up, each distinct
  reduction in `t` such an output reads is lifted into a hidden STATE -- an integral into the quadrature state
  `q' = g`, `q(0) = 0`; an interior point value into a frozen state with the transition `s(tau+) = e(x(tau-))` --
  and the output becomes one point evaluation at the end of `h` over those states, so the adjoint is one backward
  problem per output seeded with `dh/d(q, s)` and the forward sensitivities those of a point output. OCFESLV's
  capture of evolution-direction reductions in outputs (`f(cap)` at completion) is the counterpart on the
  collocation side. Under MoL a spatial reduction nested inside a nonlinearity (`(int u dz)^2`) becomes a scalar
  part composed at every `t` -- the collocation's root-level assembly, linear by construction, sums such an
  integrand per element (a third of the value on three elements, on OCFESLV's monolithic path too: an open item
  there, reproducer attached).
* **Quadratures accumulate over the horizon** in ODESLV and DAESLV, with no per-stage reset; an integral over t is
  the quadrature's value at the end. Fixes DAESLV failing at a stage boundary without a state restart (a large
  integrand against ATOL) and integral outputs that could come out wrong on a multi-stage horizon.
* **OCFESLV: a spatial reduction nested inside a nonlinearity of an output is lifted into a hidden algebraic state.**
  The collocation evaluates an output element by element and sums at the root: exact for anything linear in a
  reduction, wrong for `(int u dz)^2` -- a third of the value on three equal elements, for every ratio of spatial
  integrals a user writes (a bed loading fraction). Mirroring OCFEMOL's spatial parts under the method of lines and
  BASE_DE's lift of nonlinear outputs, `OCFESLV::_lift_nested_reductions` (behind the new `FFModel::_on_declaration`
  hook, before any check processes the declared rows) rewrites the DECLARATION: each distinct spatial reduction R an
  output is not affine in (every dE/dR free of reductions) becomes a state J over the directions R does not consume,
  pinned by the algebraic row `J - R = 0` at every node (linear: exact), with a reference of the fields' times the
  integrated measure (a zero reference made the scaled Newton system singular), and the output reads J. Reductions
  consuming the evolution direction are left to FFModel's capture; a reduction consuming every direction of its
  fields is refused by name (a scalar hidden state, not yet). Gate OCFE_PDE41: the rod's `int J^2 dt`, `J(T)^2` and
  a ratio of spatial integrals to 1e-8 against closed forms; the PSA column's loading fraction, OCFESLV = DAESLV
  under MoL to 5e-8.
* **OCFESLV: a nested reduction consuming every direction of its fields** -- `(int u dz)^2` on a steady boundary-value
  problem, refused until now -- is lifted into a LUMPED hidden state pinned by a domain-less row `J - int u dz = 0`,
  the row type section 4a assembles element by element. OCFE_PDE41 (D): `-u'' = 1`, `(int u dz)^2 = 1/144` and a ratio
  of two such integrals to round-off.
* **A row integrating over a direction it is not distributed over counted the field-free part of its integrand on
  ONE element** (`J - int (1 + u) dz = 0` over t pinned J to `int u dz + 1/n_el`). OCFEBASE's section 4a assembles
  such a row element by element and subtracts `(n_el - 1) g` for its non-integrated part g, which it evaluated with
  the integrated FIELDS zeroed -- leaving `int 1 dz` (or `int p dz`) standing on the one element used. g is now the
  residual with its FFIntegral NODES over the free directions replaced by 0 (one substitution at setup, exact for a
  residual linear in its integrals; a constant g broadcast). It reached outputs through FFModel's capture, which
  materialises a point-evaluated `int (1 + u) dz` as exactly such a row; integrated over t too it was exact (no g
  correction there). OCFE_PDE41 (C): `int (1 + u) dz`, `int (u + p) dz` and a ratio with a constant inside, at T, to
  1e-8 on three elements. The corpus drivers with integral rows (OCFE_scalar_*, OCFE_capture_nested, OCFE_byname,
  OCFE_hybrid_adequacy) are unchanged: none has a field-free part under such an integral.

### OCFESLV and the collocation base

* **OCFEBASE, the collocation base, in its own header `src/ocfebase.hpp`** -- the OCVar environment and evaluation
  kernels, the interface plan (frozen realisations, redundancy detection, trace projection, weak SAT terms, plan
  packing), the determinacy verdict, the collocated layout, the sparse Jacobian and the output evaluation
  (`_eval_fct`), moved out of OCFESLV and shared with OCFEMOL; the evolution window (ALL / ONE / NONE) replaces the
  marching hooks. Four dead OCFESLV internals removed.
* **Options split:** `OCFEBASE::Options` holds `INTERFACE`, `OUTPUT`, `AUDIT`, `DETERMINACY` and `FATAL`;
  `OCFESLV::Options` derives from it and adds `SOLVE`, `SENSITIVITY` and `HOMOTOPY`. The spelling at the user's side
  (`options.INTERFACE.IMPOSITION`, ...) is unchanged.
* **OCFESLV: `solve` by name**, as ODESLV and DAESLV (`FFModel::resolve_values` shared; coordinate generators;
  `input_dofs` / `input_ndof`).
* **OCFESLV: sensitivities by name.** `solve_fsens` / `solve_asens` take the inputs and constants as `solve` does,
  every given input a control of the solve, and leave the gradient in `val_function_gradient()`: one row per
  declared DOF, one column per output -- the layout DAESLV and ODESLV give, so the three solvers read the same.
  Bound in Python. OCFESLV had only the registry surface, `sens_jacobian()` over the control vector.
* **An energy-stable SAT form for IC_WEAK** (`INTERFACE.SAT_FORM = SAT_ENERGY`), alongside the legacy one, which stays
  OCFESLV's default. The legacy SAT gives the semi-discrete operator a growing mode quadratic in `SAT_SIGMA0` -- the
  value-jump penalty enters the auxiliary flux and the flux-jump penalty multiplies it (`+9.2e4` at 10 on the rod) --
  damped on OCFESLV by Radau's L-stability, fatal to an integrator. The energy form is the summation-by-parts one:
  the value jump lifted into the auxiliary's LINK row and the flux jump into the PDE row (`SAT_FLUX`: alternating by
  default, central available), an upwind term for a constant-coefficient convective part, an optional interior
  penalty (`SAT_PENALTY`, default 0). Every strength, legacy or energy, is computed in ONE function,
  `OCFEBASE::_sat_strength`; the frozen interface plan records the form, flux and penalty. Under the method of lines
  IC_WEAK takes the energy form whatever `SAT_FORM` says. Measured: stable for any penalty and either boundary
  arrangement; on pure diffusion one order better than IC_STRONG at even degree; on convection-diffusion behind it
  (2.6x at Peclet 10 on the rod, 20-25x on the PSA column) -- the open question. Gate `DAESLV_molsat`; G2 updated.
* **SAT_ENERGY: the upwind term of a convective part was generated only when SAT_PENALTY != 0** -- it sat in the
  interior-penalty block, switched off with the penalty when its default became 0 -- so the delivered energy form had
  NO upwind term: a growing mode at Peclet 100 (+0.46 in the semi-discrete spectrum; u(20,1) = -1240 on the rod under
  MoL). The block now runs for every SAT_ENERGY model and gates only the penalty. Peclet 10 on 6 elements: 4.75e-5 ->
  3.78e-5 (IC_STRONG 1.51e-5). Gate DAESLV_molsat (B2): Peclet 100 to t = 20 settles to u = 1. Found by the
  convective-gap probe, which also located the remaining gap AT THE INTERFACES (one element: every variant equal to the
  digit) and its mechanism: after order reduction the PDE row reads U q, q the auxiliary whose LINK row receives the
  value-jump lifting -- so the diffusive flux choice also sets a convective interface term.
* **SAT_ENERGY: the central flux is refused on a field with a convective part** (it diverges under MoL: 5e28 at 12
  elements, Peclet 10, with or without the upwind term), named at setup; taken on pure diffusion. Gate DAESLV_molsat
  (D). CLOSES the convective-gap probe (9-10 Nov 2026), measured on the rod and the PSA column against fine IC_STRONG
  references, degree 4: the gap is entirely at the INTERFACES (one element: every variant equal to the digit); it is
  not specific to the column (without adsorption the column's c1 is plain convection-diffusion, IC_WEAK's error stays
  ~4e-6 at 12 elements while IC_STRONG's falls to 4e-9 -- the energy form's interface error is roughly constant across
  problems, IC_STRONG exploits each problem's smoothness); the diffusive side is not the lever (SAT_PENALTY 0..100
  makes it slightly worse); the convective side is, but only so far -- the upwind term at 2x and 4x the textbook
  |U|/w narrows the column's gap from 19x to 7x, at 8x and 16x the rate collapses (0.6) and the error grows; cancelling
  the lifting's convective effect in the PDE row (the row reads U q) makes it slightly worse. The textbook |U|/w is
  kept. Conclusion: the limit is structural to the weak interface treatment of convection here; for convective models
  under MoL, IC_STRONG and IC_TRACE remain the recommended impositions.
* **OCPlan:** the aux-implied rule only where a face has one tangential direction -- fixes OCFESLV on `(t,x,y)`
  models when a time element has more nodes than a spatial one; the tangential-derivative implication read from the
  plan's own decisions; the definition-row lookup supplies every leaf of a LINK row.

### Index reduction

* **High-index reduction: a declared initial condition IMPLIED by the materialised hidden constraints is set aside.**
  With `REDUCE.HIDDEN_IC` the reduction materialises its hidden constraint levels as INITIAL rows at the initial
  point; a declared row they already imply over-determined it (OCFE_PDE20b, `x' = y, 0 = x - a(t)` with `x(0) = a(0)`
  declared: 13 rows for 12 unknowns, refused by the DOF audit -- the gate printed BASELINE since Stage 2). FFModel now
  matches the INITIAL rows to the differential states, the materialised levels first, and sets aside the declared rows
  left unmatched (`initial_set_aside()`, `initial_data().set_aside`) -- for every solver. Their consistency with the
  solution is checked: `OCFESLV::initial_consistency_defect()`, and both OCFESLV and DAESLV warn at DISPLAY_LEVEL >= 1
  when a declared value contradicts the hidden constraints (which hold). OCFE_PDE20b now passes (REDUCED:PASS, exact
  to 7e-16); new gate OCFE_PDE20h -- consistent, inconsistent (defect 0.5 reported), and alongside free data (kept).
  COVERAGE: a declared row covering MORE nodes than the level implying it (OCFE_PDE39b: IC_c on every z node, the level
  from an EOS row absent at z = LB) is NARROWED to the nodes the level leaves free instead of set aside whole (which
  removed one node too many: 215 rows for 216 unknowns); any other mismatch is left to the DOF audit. OCFE_PDE20e (B)
  now gates this convention (it gated the opposite: the declared IC rejected as a surplus).

### DAG operations

* **`fdiff` carries transitions**, on ODESLV, DAESLV (under the method of lines too) and OCFESLV -- refused until
  now, and with it `SYMDIFF` on such a model. The product holds every transition `left(tau-) = right(tau+)` and, per
  direction, its derivative `dleft(tau-) = dright(tau+)` at the same `tau`: the same rows on the sensitivity states
  and the direction inputs, the derivative of a state being its sensitivity. So an explicit map stays explicit for
  ODESLV, an implicit one is one more row of the stop DAESLV solves, and a transition from the lift of a nonlinear
  output is lifted again in the product, at its own setup. `tau` is fixed: no switching-time term. Gates, each against
  `solve_fsens` of the original, with `fdiff` called before and after setup and in the legacy layout:
  ODESLV_TRANSode (the dose, with and without a lifted output; `SYMDIFF` = the numeric derivative), DAESLV_fdiff (B)
  (explicit off the grid, implicit, lifted, an algebraic state re-solved at the stop, and the declaration through
  evaluations), DAESLV_ffdae (C) (`SYMDIFF` against the closed form), OCFE_TRANSode (monolithic and marching: the
  product = the forward Jacobian to 5e-15); in Python, check_ffodeslv (F) and check_ffdaeslv (F, an implicit
  transition), `fdiff` and `bdiff`.
* **FFODESLV / FFDAESLV: `SYMDIFF` on a model `fdiff` refuses** crashed (a segmentation fault, in Python too): the
  null product was set up. It now throws with `fdiff`'s reason. The drivers that reached it did so through a
  transition, which `fdiff` now takes; no driver reaches the throw any more.

### Python and notebooks

* **Python: one by-name convention for every solver** -- a value is a number, a list, or a function of the
  coordinates; `OCFESLV.solve` by name; `input_coordinates`.
* **Python: a model distributed in space on DAESLV.** `DAESLV.semidiscrete_states()` and
  `DAESLV.semidiscrete_nodes(field)` expose the semi-discrete system's unknowns and a field's nodes, mesh order,
  as `(column, {direction: coordinate})`; everything else a PDE model needs was bound since the by-name solve. New
  `check_daeslv_mol.py`: a rod on DAESLV and on OCFESLV from one declaration, a time-varying inlet with one
  gradient row per declared DOF, a transition against closed forms, the semi-discrete layout.
* **Notebooks: `MOL_tutorial` and `PSA_tutorial`.** The OCFESLV tutorial's heated rod on DAESLV by the method of
  lines, one declaration for both solvers: outputs, profiles, OCFESLV's spectral convergence in its time order,
  gradients by name in the shared layout. A non-isothermal two-component adsorption column, by MoL or by space-time
  collocation behind one switch: breakthrough, thermal front, sensitivities to the affinity, a cross-check.

### Performance

* **OCFEMOL: the residual's Jacobian coloured on the equation rows alone.** The coloured pattern held the output
  rows too, for OCFESLV's single sweep; under MoL an output distributed over space is one row touching every
  node of its fields, so every such column needed its own colour: 121 for a residual whose rows need far fewer,
  paid at every Jacobian and every sensitivity or backward residual. OCFEMOL sweeps the residual and the outputs
  separately and now colours them separately. PSA column: `solve_fsens` 2.6 s -> 1.95 s, `solve_asens` 3.9 s -> 2.7 s.
* **OCFEBASE: `_defining_rows()` computed once per plan build**, not per node.

### Build, tests and tools

* **Build and docs follow `ocfebase.hpp`:** install lists, the options generator (`src/interface/gen_options.py`,
  which formats with MC++'s `.clang-format` when `MCPP_ROOT` is set), the Doxygen input and the environment table.
  `check_daeslv_mol.py` runs with the other Python checks under `make check`; `check_ffodeslv` / `check_ffdaeslv`: the
  coordinate case no longer shadows the solver.
* **Wheels:** built against MC++ 5.1.1, for CPython 3.15 too; every wheel is now tested by the three DAESLV checks
  as well (`check_daeslv`, `check_daeslv_mol`, `check_ffdaeslv` -- the wheels ran five of the eight `make check`
  scripts, none of them on DAESLV).
* **`CRONOS_DISPLAY_LEVEL` and `CRONOS_SOLVE_VERBOSE` set to nothing count as unset** (an empty value was reported
  as not recognised, by every solver, under the name OCFESLV); the message for a value that is not recognised names
  CRONOS.
* **`tools/ci/snapshot_corpus.sh`:** a driver without a baseline entry is NEW, recorded on first sight and gated from
  the next check; an advisory names the drivers whose output prints a FAIL verdict line; the concurrency guard names
  the processes it saw; DAESLV and ODESLV timing families; clocks suppressed under `CRONOS_SNAPSHOT`.
* **New gates:** DAESLV_molsetup, DAESLV_molpeel, DAESLV_molgate, DAESLV_molbench, DAESLV_mol, DAESLV_molpde,
  DAESLV_molpsa, DAESLV_molsens, DAESLV_moltime, DAESLV_molindex, DAESLV_molsat; OCFE_PDE20h, OCFE_PDE41;
  ODESLV_evalsum's NONLINEAR case.

### Known gaps

* **`SAT_ENERGY` on convective models:** stable, but behind `IC_STRONG` in accuracy (3x on a Peclet-10 rod, ~19x on
  the PSA column at 12 elements of degree 4) -- structural to the weak interface treatment of convection here; for
  convective models under MoL, `IC_STRONG` and `IC_TRACE` are recommended.
* **No `FFModel::bdiff`:** a model is differentiated symbolically in forward mode only (`fdiff`, `SYMDIFF`); the
  adjoint model as an FFModel is the next release's.
* **Transition times are fixed:** no sensitivity with respect to `tau`.
* **ODESLV takes explicit transition maps only**; DAESLV and OCFESLV take implicit ones.
* **Method of lines:** an input that is FIXED and varies in time is refused (its values go by name); the mesh is
  fixed.
* **KINSOL in OCFESLV is an opt-in** with the limitations listed under its entry (a square system, a regular
  Jacobian or the QR fallback, the root found on a problem with several).
* The gaps listed under 5.1.0 (the static dummy pivot, where dummy derivatives decline) stand.

## 5.1.0 (2026-10-27)

The headline is a second integrator. **DAESLV** integrates the model's undivided form with SUNDIALS IDAS,
beside ODESLV on CVODES, with the same interface, the same sensitivities, and a shared base. Around it: the
consistent-initialisation solve both integrators now take, index reduction by dummy derivatives as an
alternative to substitution, and a setup and solve path that scale to meshes of thousands of states.

### DAESLV: DAE integration on IDAS

* **`DAESLV_IDAS`** (`daeslv_idas.hpp`, with `daeslv_base.hpp` and `base_idas.hpp`): the model's UNDIVIDED form
  -- a mass matrix and a residual, so an implicit or singular mass matrix needs no division -- with the stage
  structure, transitions and recording of ODESLV, and dense or sparse (KLU) linear algebra.
* **Consistent initialisation** by a shared KINSOL corrector (`base_kinsol.hpp`): one parameterised system per
  role (initial point, stage restart, stop), with the high-index hidden constraints materialised as rows at
  the initial point (`REDUCE.HIDDEN_IC`, default on), so a model declares only its FREE initial data.  Both
  integrators take it; the explicit bypass sits behind `INITIAL.BYPASS_EXPLICIT`.
* **Forward sensitivities** through IDAS, seeded from the solved consistent-initialisation system, including
  across stops and transitions; quadrature and output sensitivities.
* **Adjoint sensitivities** (`solve_asens`): the terminal condition posed on the differential block and the
  seed -- at the final time and at every jump -- solved as one linear extended system by structure, with no
  `IDACalcICB` Newton iteration; the backward problems of SEVERAL outputs registered together and advanced in
  ONE sweep.  The backward residual carries the `(dF_y'/dt)^T lambda` term, so a state-dependent mass matrix
  is handled; a point output on an algebraic state is seeded by projection through the residual at the final
  time (Cao, Li & Petzold), with its direct term in the gradient.  `DAESLV_asensmulti` gates the adjoint
  against the forward on several outputs.
* **Transitions** as rows of the stop system; **outputs** with integral captures as quadratures and point
  captures as function terms; **recording** opt-in, per block, sub-sampled on the adjoint sweep, with
  `RESRECORD` meaning the same count in both solvers.
* **`SOLVE.VERBOSE`** honoured, a stage summary at every boundary; **`SOLVE.LINSOL`** DENSE or SPARSE.
* **Embedding**: `FFDAESLV` (`ffde.hpp`, formerly `ffode.hpp`, which now defines both operations as one
  template instantiated per solver) -- the DAE solver as an external operation of an MC++ DAG, composable,
  differentiable forward and reverse, and evaluable in parallel (`DAESLV_threads` gates the identical-variable
  sweep with two workers).  Requires MC++ with the `FFSubgraph::save_val()` slot guard.
* **Python**: `cronos.DAESLV_IDAS`, `cronos.FFDAESLV`, the KINSOL knobs, `check_daeslv.py` and
  `check_ffdaeslv.py`; the **`DAESLV_tutorial`** notebook and script -- a vented batch reactor, index 2, with a
  closed form to check against.
* **Tests**: 26 drivers in `test/DAESLV`, from the first integration to the adjoint on several outputs,
  threads, scaling to 9,600 states, and the two reductions side by side (`DAESLV_reduction`).

### Index reduction

* **Dummy derivatives** (`REDUCE.DUMMY_DERIV`, default off): a high-index block reduced by the method of
  Mattsson and Soderlind rather than by substitution -- every hidden level formed first, then as many
  derivatives chosen to be dummies as there are levels, under the nonsingularity test on their coefficient
  matrix at the reference values, preferring a state no output reads.  The constraint stays a row and holds
  to solver tolerance: 3e-13 on the index-3 pendulum against substitution's 2e-9.  Index 2 and 3; forward
  solves, forward and adjoint sensitivities, and transitions (the algebraic states re-solve at the stop) on
  both.  The static pivot is diagnosed: a solve
  stops where it degenerates, naming the time, the values and the remedies, rather than continuing to a
  wrong answer (`DAESLV_dummy`, `DAESLV_drift`).
* Substitution remains the default.  On a LINEAR constraint it holds the constraint to round-off (BDF
  conserves a linear invariant); dummy derivatives hold it to Newton's tolerance.  The drift substitution
  shows on NONLINEAR constraints is proportional to the integration tolerance.

### ODESLV and the shared base

* **`BASE_DE`** (formerly `BASE_DYNAMIC`; `FFBaseDE` formerly `FFBaseODESLV`): the stage machinery, results
  and recording, `fdiff`, `var_parameter`, the controls hook and the consistent-initialisation plumbing hoisted
  from ODESLV so both integrators share one body.
* **ODESLVS merged into ODESLV**: `odeslvs_base.hpp` and `odeslvs_cvodes.hpp` are gone; `ODESLV_CVODES` carries
  the sensitivities.  Options restructured into `SOLVE` / `OUTPUT`, mirroring OCFESLV and DAESLV.
* Fixes: the IC solve read its parameters one slot late; the forward sensitivity IC now comes from the solved
  system, not the divided form; the IC seed was the origin, not the declared reference; the base `record()`
  body and `using FFModel::fdiff` lost in the merge restored.

### Performance

* Requires MC++ 5.1 (`pymcpp~=5.1.0`): its `FFSubgraph` slot guard, without which the embedded solvers segfault
  when the model's own variables are the operation's inputs, and its cone-restricted `SFAD`/`SBAD`, which made
  CRONOS's own row-by-row differentiation (`_sfad_by_row`) redundant -- retired, the seven call sites going to
  `SFAD` directly, with the setup times equal within noise.

Setup and solve were measured on a reaction-diffusion model by the method of lines, from 118 to 9,598 states
(`DAESLV_scaling`), and every O(n^2) step found was removed:

* **Setup**: extraction was n_eqn x n_x symbolic differentiations, now one subgraph walk per row; a time-only
  block's classification skips the principal symbol; every setup-time Jacobian -- the IC systems, dF/dy, the
  stop system's sensitivity seeds -- is built row by row (`_sfad_by_row`), and dF/dy' is assembled from the
  mass coefficients.  Setup at 2,400 states: 11 s to 1.3 s.
* **Solve**: `explicit_initial_conditions()` ran two dense n x n Jacobians at EVERY solve, and ODESLV's
  Jacobian setup one O(n^2) SFAD; both are structural and cached now.  IDAS's residual callback evaluated the
  residual AND every Jacobian entry; it evaluates the residual.  ODE at 9,600 states, sparse: 9.4 s to
  0.59 s.
* The DAE's remaining cost against the ODE is the index-1 formulation's own: more rows, more steps, more
  Newton work per step, in IDAS proper.

### FFModel and OCFESLV

* `add_equation` takes an `EqnRole` directly (C++ and Python); the classification provisions inputs and
  samples them with the states; one `[classify]` line per block at `DISPLAY_LEVEL >= 1`.
* **`CRONOS_DISPLAY_LEVEL`** is a DEFAULT, not a floor: it applies where a driver has not set `DISPLAY_LEVEL`,
  and a value the driver sets, `0` included, stands.
* Interface plan: a per-node receiver rule inferred by FFInv with `EqnOptions::defines` as fallback;
  `INTERFACE.DROP_POLICY` defaults to `DROP_OFF`.  Classification keeps the last provider of a derivative in
  the symbol; an unevaluable principal symbol is contained and the homotopy ramp saves the trace block; the
  W-test's verdict is independent of the audit and of stale caches.  Moving-mesh driver defaults revised.
* Python: `add_homotopy`, `reset_homotopy`, `set_homotopy_cap`, `continuation_report`; `eval_solution` takes a
  side; `setup_status_str`.

### Build and packaging

* Version 5.1.0; `pyproject.toml` fixes for the Windows wheel; the macOS wheel import fixed and the
  sensitivity vector arrays freed.
* `cmake --build --target check` runs the Python check scripts, `gen_options.py --check`,
  `gen_environment.py --check` and Doxygen with no warning allowed; the option headers are generated from
  the C++ structs and the environment-variable table from a registry.
* `.clang-format` identical to MC++; the DAESLV stack documented in `BUILD_CMAKE.md` and the headers.

### Known gaps

* The dummy pivot is static.  A trajectory through its singularity -- a rotating system, the pendulum's full
  swing -- stops with a diagnostic naming the time, the values and the remedies; re-selection per stage is
  the designed next step.
* Dummy derivatives decline, loudly and falling back to substitution, for a dummy that would be the block's
  only differential state, and for a level holding the derivative of a state with no `d/dt` row that is
  differentiated again (several dummies per level).

## 5.0.0 (2026-10-09)

`FFModel`, `ODESLV` on CVODES, `OCFESLV` with the interface-plan refactor, the DAG embeddings `FFODESLV`,
`FFOCFESLV` and `FFOCFERES`, and the `cronos` Python module on PyMC++.
