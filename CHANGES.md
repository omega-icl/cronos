# Changes

## 5.3.1 (2026-12-11)

A patch release of 5.3.0: three wrong ODESLV gradients fixed, sensitivity solves of ODESLV and DAESLV that derive
nothing again from one solve to the next, solver copies that leak nothing; the documentation of the Python module and
of the C++ library on one site, a logo, a type stub that parses, a tutorial on neural ODEs, and MC++ 5.2.1.

### Python and notebooks

* **The type stub `cronos.pyi` is valid Python:** the two overloads of `FFModel.add_equation` that take a `role` gave
  `doms` and `masks` a default, and `role` none after them, which Python syntax does not allow; editors and type
  checkers rejected the stub, in the 5.3.0 wheels too.  `doms` and `masks` have no default in those two overloads:
  a call that passes the role by keyword must give them (`add_equation(eqn, [], [], role=...)`); a call that passes
  it in place, after them, is unchanged.
* **Documentation of the Python module on Read the Docs** (`docs/`, `.readthedocs.yaml`,
  [cronos.readthedocs.io](https://cronos.readthedocs.io/en/latest/)): a quickstart, the tutorial notebooks with
  their stored outputs, and the API reference generated from the docstrings of the released module, linked to that
  of PyMC++. The PyPI page links it.
* **The C++ reference on the same site** ([cronos.readthedocs.io/en/latest/cpp](https://cronos.readthedocs.io/en/latest/cpp/index.html)):
  the Sphinx build runs Doxygen on the headers (`docs/conf.py`; Doxygen and Graphviz installed by `.readthedocs.yaml`)
  and publishes its pages at `cpp/`, linked from a "C++ reference" page.  The README has a Documentation section with
  both links and the local generation commands; `cmake --build build --target doc` prints where the pages are, and
  leaves the diagrams out rather than failing when Graphviz's `dot` is missing.
* **One documentation directory, as in MC++:** `doc/` is merged into `docs/` -- the Doxygen configuration, main page
  and `ENVIRONMENT.md` are in `docs/doxygen/` (`gen_environment.py`, `check_version.py`, the CMake targets `doc`,
  `check` and `gen-environment` follow), and the logos in `docs/images/`.
* **Logo:** `docs/images/cronos-logo.svg` (and `-dark.svg`, `-55.svg` whose colours follow the colour scheme, used by
  Doxygen and as the favicon, `-256.png` for the PyPI page), shown in the README, on PyPI, in the Doxygen pages and on
  Read the Docs.
* **`NeuralODE_tutorial`**: a neural ODE of the non-isothermal batch reactor of Marsh, Chachuat and del Rio-Chanona,
  learnt from sampled trajectories. A Kolmogorov-Arnold network (`FFKANFit`) is the right-hand side of an `ODESLV`
  whose one output is the misfit to a trajectory; embedded with `FFODESLV`, its adjoint gradient over all the
  trajectories comes from one `veval` -- the network differentiated through its adjoint (`KANFit.options.ADJOINT`)
  -- and PyTorch's Adam trains on it. The trained network, as data (`KAN`, `FFKAN`), is the right-hand side of a
  new `ODESLV`, checked on test trajectories. PyTorch is a dependency of `notebook/pyproject.toml`.

### Build, tests and tools

* **`make check` parses the type stub** after the build writes it, and fails on a syntax error.
* **MC++ 5.2.1** (`MCPP_REF`, `pymcpp~=5.2.1`): a patch release, with the layout of the shared classes of 5.2.0. Its
  changes are in arithmetics that CRONOS does not evaluate itself -- intervals refuse a range outside the domain of a
  function, Chebyshev polynomials have their true range outside [-1,1], `PolImg` writes no cut with an infinite
  slope -- so no result of CRONOS changes; a program that bounds its own expressions with `pymcpp` may see them.
* **`check_version.py` checks the documented release:** the `cronos-mcpp` pin of `docs/requirements.txt`, the wheel
  Read the Docs generates the API reference from, is a fifth place of CRONOS's version.

### Results that change from 5.3.0

* **ODESLV, `solve_fsens`: a function at the initial time that is nonlinear in the states** -- `OpE( x1*x2, t, t0 )`,
  `OpE( sqr( x ), t, t0 )` -- had the sensitivity of that term evaluated before the states were loaded: at whatever
  the array held, zero on a first solve (`x(0) = a`, `y(0) = b`: the gradient of `( x y )( 0 )` was 0 for `b` and
  `a`). The adjoint gradient (`solve_asens`), DAESLV, and a term linear in the states were right. Found by
  `ODESLV_ASAkan`, which compares the two gradients.
* **ODESLV, `solve_asens` with registered controls: a function at the final time that is explicit in a control** --
  `OpE( b*b*x, t, tf )`, or an output lifted into a hidden state, `sqr( OpE( x, t, tk ) - b )` -- had that direct
  derivative read at the positions of the first parameters, as many as there are directions: right with no control
  registered, or with the controls the leading parameters; otherwise the term was missing, or another parameter's
  (`b` the second of three parameters and the only control: 0 for 1.81). The forward gradient (`solve_fsens`) and
  DAESLV were right. Found by `ODESLV_STAGEends`, which registers each parameter alone in turn.
* **ODESLV, `solve_asens`: initial conditions that are solved** -- initial rows that couple the states,
  `x0 + x1 = 3 p` with `x0 - x1 = p` -- had the chain through the initial state taken from the divided form of the
  rows, which is not their solution there (it reads the states): the gradient was wrong, 0 for `2/e` in
  `ODESLV_icsens`, which recorded the difference and now gates it. Wherever the forward pass solves the start system,
  the adjoint takes `d x0/d p` from that system, as the forward sensitivities and DAESLV do -- and as it did already
  where the system holds an input over t. Explicit initial conditions are unchanged.

### ODESLV and DAESLV: memory, adjoints

* **A solver that is destroyed returns its memory, and its setup leaves the user DAG as it was.** Two defects, each
  met once per COPY of a solver -- a DAG that holds an `FFODESLV` / `FFDAESLV` operation holds a copy, and
  `FFGraph::veval` makes one per thread at every call. (1) The stop systems of the transitions, one per interior
  point value of an output lifted into hidden states and each with a DAG of the rows, were deleted when rebuilt but
  not with the solver. (2) The test that an output is affine in its evaluations and integrals was made in the user
  DAG, which kept the placeholders, the output over them and its derivatives at every setup. A misfit written as a
  sum of squares of 240 point values leaked 313 MB per `veval` call on two threads. The systems are owned by the
  solver, and the test is made on a copy of the output in a scratch DAG. `ODESLV_LIFTcopies` counts the heap blocks
  alive and the nodes of the user DAG over copies and over `veval` calls: none more.
* **ODESLV adjoints: the gradients of the Hamiltonian are taken backward** (`FFGraph::BAD`; forward before, unless
  compiled with `CRONOS__ODESLVS_USE_BAD`, which is gone): one reverse sweep whatever the number of parameters, in
  which an operation that has an adjoint inserts it -- `FFKANFit` with `KANFit::Options::ADJOINT`, one pass through
  the network instead of its Jacobian in every parameter at each evaluation (`ODESLV_ASAkan`: 184 operations in the
  adjoint quadrature for 1062). With a network of 896 parameters as the right-hand side, a backward integration
  takes 0.8 s for 3.6 s. The chain of a function at the initial time through the initial conditions is one
  Jacobian, not a forward sweep per parameter. Adjoint gradients move within the integration tolerance.
* **ODESLV keeps the index of the variables of its evaluations** (`FFGraph::eval` with the index kept between
  calls, as DAESLV does): the right-hand side, the Jacobian and the quadratures of the states, the sensitivities
  and the adjoints. The map from the variables to their values was built again at every evaluation, a heap block
  per variable. With a network of 448 parameters as the right-hand side, a solve takes 0.012 s for 0.032 s and,
  with the adjoints taken backward, an adjoint solve 0.13 s for 0.42 s -- 0.5 s for the 896 parameters above;
  `ODESLV_ASAkan` counts the blocks that a solve allocates.
* **ODESLV derives what a stage evaluates once, and keeps it until the next setup:** the sparse Jacobian of the
  right-hand side, the gradients of the adjoint's Hamiltonians, the subgraphs of both. None depends on the values of
  the parameters or of the constants, and all were derived again at every solve -- the Hamiltonians at every stage
  of the backward loop. The set of each stage is kept, and swapped in when its stage comes (a model with an input
  over t has one right-hand side per stage); what is differentiated in the selected parameters is kept per set of
  directions, which `register_control` may change between two solves. With 402 parameters an adjoint solve
  allocates 17 000 heap blocks for 711 000 and takes 0.19 s for 0.31 s; a plain solve 3 000 blocks for 25 000. Plain
  and adjoint solves are bitwise what they were. DAESLV derived everything at setup already. This also ends a read
  of freed memory: `solve_fsens` after a `setup()` that followed an adjoint solve walked the adjoint Jacobian of the
  former DAG (a crash, or not).
* **ODESLV forward sensitivities contract Jacobians evaluated once per point**, as DAESLV's do: the Jacobians of the
  right-hand side and of the quadrature integrands in the states and in the selected parameters are one evaluation
  per (t, x), shared by every direction -- `s' = f_x s + f_p e_j`; likewise the functions at the stage times and the
  initial conditions. Each direction had a directional derivative of its own, derived at every solve and evaluated
  on its own, going through the derivatives of the right-hand side again. `solve_fsens` with 402 parameters takes
  0.13 s for 22.6 s (DAESLV: 0.23 s), with 102 parameters 0.011 s for 0.42 s; with a network of 442 parameters as
  the right-hand side, 0.11 s for 7.4 s. The sensitivities, and the values of a solve that carries them, move
  within the tolerances of the integration. `ODESLV_SENSplans` checks values and gradients against closed forms -- one
  right-hand side, one per stage, a setup again, other directions -- that repeated and alternated solves give
  bitwise their first results, and the blocks they allocate.
* **DAESLV evaluates its quadrature integrands with the subgraph and the index of the variables kept**, as it does
  its rows: both were built at every call of the integrand (`IDQUAD__`), a heap block per variable. A solve with two
  integral outputs and 200 parameters allocates 2 100 blocks for 31 800 (`DAESLV_quadeval`); with one integral output
  on a network of 450 parameters, it takes 0.017 s for 0.028 s.
* **The ends of the stages are handled alike in ODESLV and DAESLV: Jacobians derived once, evaluated once per stage
  end, contracted.** At a stage end a sensitivity solve reads the derivatives of the functions that sit there and,
  where the states jump -- a transition, an output lifted into a hidden state -- of the map of the states, in the
  states and in the selected parameters: `s(t+) = M_x s(t-) + M_p e_j` and `dF = F_x s + F_p e_j` forward,
  `l(t-) = M_x^T l(t+) + F_x^T e_f` and `dG/dp += F_p^T e_f + M_p^T l(t+)` adjoint.
  - ODESLV derived them at every stage end of every solve: a directional derivative per direction forward, a
    gradient of `F_f + l.M` per function adjoint, each evaluated on its own by the plain `FFGraph::eval`. They are
    now a set of Jacobian blocks per function set and per map, kept until the next setup like those of the stages
    (per set of directions), evaluated once per stage end with its subgraph and the index of the variables kept. The
    function values and the maps of a plain solve are evaluated likewise.
  - DAESLV derived its own at setup, but evaluated the Jacobians of the function terms by the plain
    `FFGraph::eval` -- in the adjoint once per output at the same point -- and so the systems of its stops
    (`BASE_DE`: rows, Jacobian, derivatives in the parameters), a dozen evaluations a stop; and it built the
    subgraphs of a stage's rows again at every stage where the rows change. The evaluations keep their subgraph
    and index, the Jacobian of the terms of a stage time is evaluated once for every output, and the subgraphs of
    each stage's rows are kept with its plan.

  With 402 parameters and 60 stage times, heap blocks of a repeated solve -- ODESLV: plain 27 000 to 900, adjoint
  197 000 to 3 200; through the transitions of lifted outputs, forward 32.3 M to 28 000 (and 4.7 s to 2.7 s), adjoint
  698 000 to 4 000. DAESLV: plain 29 700 to 2 100, adjoint 152 000 to 14 000; through 60 stops, plain 396 000 to
  11 000, adjoint 1.19 M to 35 000. The times otherwise move little: what is left is the integrator, restarted at
  every stage. `ODESLV_STAGEends` runs both solvers on one model with a jump, a lifted output and 24 stage times:
  values and gradients against closed forms, each parameter the control alone, the two solvers against each other,
  and the blocks of a repeated solve.

## 5.3.0 (2026-12-07)

### Results that change from 5.2.0

Each was found in this cycle on code that 5.2.0 has (checked in the 5.2.0 sources), measured on the tree before its
fix and gated against a closed form or finite differences; it was not re-run on the 5.2.0 tag. The entries further
down give the cause. Work that used one of these should be run again.

* **The derivative of an input in a row was zero** (OCFESLV, ODESLV, DAESLV): `OpP( g, z )` of an input `g(z)`, the
  input's part of `OpP( g*u, z )`, `x' = OpP( g, t )` (integrated to `x(0)`). With it, the high-index reduction of a
  constraint reading an input over t: `x' = v`, `0 = x - g(t)` gave `x = 0`, `v = 0` on DAESLV.
* **OCFESLV outputs that are not a sum of integrals of one kind:** a remainder added once per element
  (`2 OpI( OpI( u, t ), z ) + 1`: the value + 3 on four elements), a function taken of each element's integral
  (`sqr( OpI( OpI( u, t ), z ) )`: 0.106, 0.053, 0.027 on 2, 4, 8 elements for 0.370), an evaluation beside an
  integral, two kinds of integrals summed.
* **OCFESLV, an operation in space of a reduction along t** -- `OpE( OpI( u, t ), z, 0.3 )`: 0 from a monolithic
  solve, the integral over every window but the last under marching (0.230 for 0.459), a zero gradient in both;
  `OpE( exp( OpE( u, t, 0.4 ) ), z, 0.3 )` gave `exp( 0 )`.
* **OCFESLV on Gauss nodes along t, monolithic:** did not converge as elements were added (`x' = -x`: 1.3e-2 to
  2.6e-2 from 2 to 32 elements; now 1.4e-4 to 4.3e-8, the marching values, which were right).
* **OCFESLV after a marching solve:** `eval_colloc`, `eval_colloc_deriv` and `terminal_value` read the stored windows
  whatever arrays they were given, and an input with its own partition of t was read in its FIRST element at every
  time (0.02 for 0.22).
* **`FFOCFERES`:** the derivative of an output row holding a value along t (`x(1)`, `int x dt`) was taken on the input
  setup creates for that value, not on the states; on a solver set up marching (the default) the operation was one
  window's map.
* **DAESLV gradients over registered controls:** `val_function_gradient()` had one row per parameter whatever was
  registered, so `val_function_gradient( control )` and `FFDAESLV` with two maps read another parameter's
  derivatives where the registered set was not a leading block (0.9 and 8.8 relative).
* **DAESLV, a constant of a model distributed in space** (`set_constant`) took its declared value, 0 where none was
  declared, silently; a value given by name at the solve was refused.
* **ODESLV `solve_asens`** returned `NORMAL` with a NaN gradient for an input over t, explicit initial conditions and
  a right-hand side not finite at a zero state (`x' = u(t)/x`).
* **DAESLV:** the stage-end rows of `results_solve` carried the quadrature of the previous stage time;
  `SOLVE.ASAINTERP` was taken as HERMITE whatever it was set to.
* **`FFModel::set_model`** dropped transitions, the side of a point output and the control registry (a copy solved
  another model), and a fixed input (refused at the solve).
* **A row reading an input on as many nodes as the states, of another family,** was collocated at the input's
  nodes when the input came first in the row: 2e-7 apart on `x' = -x + w`, the size of the discretisation error.
* **By design, the initialisation of the integrators:** `INITIAL.DECOMPOSITION` defaults to `BLOCK_TRIANGULAR`. A
  start system of DAESLV, or of ODESLV with implicit initial rows, is met at a point equal to the previous one within
  the corrector's tolerance, so values move within the integration tolerance and step counts by a few steps; a root
  is selected by the bounds a model declares. `MONOLITHIC` is the solve of 5.2.0, unchanged.
* **Failures that are now results:** `FFOCFERES` with `SYMDIFF` set threw; a marching solver with a transition set up
  twice crashed; `eval_solution` after `solve_fsens` / `solve_asens` on a marching solver threw; under the method of
  lines `OpI( sqr( OpI( u, t ) ), z )` and a function of reductions reading a parameter failed in setup; a row reading
  an input on more nodes than the states did not set up, nor `u_t = OpP( w, z )` under the method of lines.

### Source changes

* **The options of `FFODESLV`, `FFDAESLV`, `FFOCFESLV` and `FFOCFERES` belong to the operation, not the class:**
  `Op.options.SYMDIFF = ...` on the handle (Python: `op.options`, no longer `FFODESLV.options`). `pSolver()` replaces
  `pODESLV()` and `pOCFESLV()`, and `FFMOLRES::solver()`. `FFOp::data` of the collocation operations is the DAG's
  copy of the solver under `COPY`.
* **`FFDom`'s constructors default to Legendre-Gauss-Radau nodes**, as MC++ 5.2.0's (they took Gauss nodes): give
  `FFDom::LG` to keep them on a collocated direction. Nothing in the corpus, the checks or the tutorials moves.
* **`OCFESLV::deriv( nnz, colnz )` and `deriv( gradeqn, gradfct, ... )`** on a model with an output reduced along t:
  the output rows have other columns, and another count (the states, not the created input).
* **`INITIAL.DECOMPOSITION`** defaults to `BLOCK_TRIANGULAR` (above).
* **A constant under the method of lines is given at the solve**, by name, as on the other solvers (`missing: eps`
  otherwise); its declared value is its reference.

### Moving meshes

* **`FFModel::set_moving_mesh( x, options )`** and `( x, monitor, options )`: the model is declared in the physical
  coordinate, as on a fixed mesh, and one call makes the element boundaries of x move. `setup()` writes the
  boundaries (lumped states), the map, the smoothed monitor and the mesh equations (MMPDE5), for the method of lines
  and for OCFESLV. `FFModel::MovingMesh`: `TAU`, `SIGMA` (numbers or inputs), `STATES` (the built-in arc-length
  monitor), `PINNED` (boundaries that stay, where an output at a point or an interface needs one), `INITIAL`
  (`DECLARED`, or `EQUIDISTRIBUTED`: the mesh at rest at the start, which removes the start-up relaxation).
  `reset_moving_mesh()`, `moving_mesh( x )`. Burgers at `eps = 1e-2` on 10 elements of 8 nodes: 2.4e-6 against
  Cole-Hopf over six end times, where the fixed mesh has 5e-3 to 7e-2.
* **`FFModel::set_coordinate_map( x, X [, J] )`**, the layer below: a map given by the model (moving ends, a
  prescribed motion, another mesh law). `setup()` rewrites the rows and outputs in the reference coordinate by the
  chain rule, with the ALE term; a row with a `1 / J` is written times J. `EqnOptions::reference_frame` leaves a row
  as declared.
* **What the moving mesh needed, built generically:** under the method of lines a mass coefficient that is an
  expression -- of a coordinate, an input, a state, a first derivative through the element's nodes; an INITIAL row
  reading several differential states attributed to the one it closes, by a matching where needed; a coordinate read
  under an integral in a lumped row; the derivative of a piecewise function of the coordinate left to the
  collocation, element by element; a derivative that a row already names (`q - d/dx u = 0`) not named again inside
  an operand (it made the declared `q` an algebraic copy: refused, or errors of 1e-2 silently).
* **A definition row takes the continuity of its own field:** the row that defines an auxiliary receives the
  continuity of the field that auxiliary is the derivative of, not of every field of its block
  (`OCFEBASE::_sat_coupling`). Two fields with second-order operators on one moving mesh were refused under the
  Galerkin closure (structural index) and coupled through spurious multipliers under the collocated one: an
  uncoupled diffusion field beside Burgers' was off by 4e-5, now 2e-10. On a fixed mesh the rule acts where a block
  has two auxiliaries differentiated along one direction: their continuities no longer share receiving rows, and a
  multiplier block that was rank deficient for that reason alone is not. OCFE_scalar_nest: no multiplier kept
  explicit and no trace projection, 82 unknowns for 84 under `IC_STRONG`, the two copies of a field at a shared node
  equal to the last bit (2e-15 apart before). OCFE_scalar_nest3, OCFE_PDE26, OCFE_PDE33 and OCFE_PDE35 move at
  round-off (2e-14); no other driver's output moves.
* **A block on a moving mesh has its principal coefficients evaluated:** the Jacobian of the map, the derivative of
  an explicit function of the coordinate and of the element boundaries, is in every one of them and had no value at
  the reference point, so the block's couplings were the structural ones (1 wherever a row differentiates a state).
  A field and its flux that share their two receiving rows then had dependent multipliers: the adsorption and the
  pressurisation of a PSA column (a Darcy velocity as a state, a dispersive flux `P/T dy/dz`) did not set up on a
  moving mesh (structural index). Such a derivative is now taken symbolically (`FFModel::_principal_symbol`). The
  two lines the classification writes for a rectangular symbol (`OCFESLV::classify ** RECT(A)`, `RECT(C)`) follow
  `DISPLAY_LEVEL` (1 and above), as the other reports of the classification do: a silent setup stays silent.
* **`MovingMesh::INITIAL = GIVEN`, `MovingMesh::START`:** the mesh starts at given element boundaries, numbers or
  inputs -- a solve that continues the one before starts on the mesh that one ended on (`moving_mesh()` gives the
  boundaries, `eval_solution( .., reference_frame )` the fields at the nodes). Python: `MovingMesh.GIVEN`, `START`.
* **`eval_solution` on DAESLV** (`DAESLV_IDAS::eval_solution( state, pt [, side, reference_frame] )`), as OCFESLV
  has it: at a stage time or a record, a field interpolated on its element under the method of lines. **Along a
  mapped direction the coordinate is the physical one**, on both solvers (OCFESLV read it as the reference one).
  `eval_coordinate_map( x, pt )`; `val_time()` on DAESLV and ODESLV. A time the solve did not keep is refused by name.
* **Python:** `FFModel.MovingMesh`, `set_moving_mesh`, `reset_moving_mesh`, `moving_mesh`, `set_coordinate_map`,
  `reset_coordinate_map`, `EqnOptions.reference_frame`, `DAESLV.eval_solution`, `eval_coordinate_map`, `val_time`.

### Interface plan: the Galerkin closure

* **`INTERFACE.CLOSURE = CLOSURE_GALERKIN`** (default `CLOSURE_COLLOCATION`: the plans as they were), an option of
  `IC_STRONG` and `IC_TRACE` on OCFESLV and under the method of lines. A field keeps one value at an element
  boundary and its auxiliaries (the first derivatives of the order reduction) their two one-sided values; the field's
  multiplier goes to the balance rows, which leaves `w_l R_l + w_r R_r + c ( a_r - a_l ) = 0` at a face -- on
  Lobatto nodes the spectral-element method. It removes the growing interface mode of the collocated closure (Burgers
  on 40 elements at `eps = 5e-3`: largest growth rate +18.7 to 0.0).
* **Which states are auxiliaries:** the state a `LINK` row defines (`EqnOptions::defines`, or the one state it is
  linear in); the order reduction's rows are such rows. **Boundary conditions on an auxiliary** (Neumann, Robin,
  Danckwerts) are imposed the natural way, at faces, edges and corners in any number of directions; a Dirichlet
  condition stays a row.
* **Node families:** Lobatto and Chebyshev-Lobatto elements; Gauss and Radau elements on OCFESLV, the face terms
  lifted into every row of the element by `l_i(face) / w_i`. A claim no row can receive consumes a copy, or is not
  made.
* Measured against exact solutions, CLOSURE_COLLOCATION / CLOSURE_GALERKIN: Burgers, 10 elements of 8 nodes,
  `eps = 5e-2`, 7.8e-7 / 2.3e-9; `eps = 1e-2` on 40 elements, 2.8e-5 / 3.1e-7; convection-diffusion with a Robin inlet
  and a Neumann outlet on 6 elements, 6.2e-6 / 9.2e-7; 2-D on 4 x 4 elements of
  5 x 5 nodes, 4.5e-3 / 9.2e-4. An auxiliary read at a face is one-sided, so less accurate there.
* **`INTERFACE.ROW_WEIGHT = ROW_WEIGHT_WIDTH`** (default `ROW_WEIGHT_EQUAL`): the two rows an interface multiplier
  leaves weighted by their elements' widths under CLOSURE_COLLOCATION (an element of width 0.002 cut into a uniform
  mesh: 5.7e-6 to 7.7e-7).
* `CRONOS_GALERKIN=1` and `CRONOS_ROW_WEIGHT=WIDTH|EQUAL` force the options over a corpus.

### ODESLV and DAESLV: initialisation and records

* **The block-triangular initialisation** (`INITIAL.DECOMPOSITION`, now `BLOCK_TRIANGULAR` by default): the systems
  at the start, at a stop and at a transition are decomposed at setup (`ffblock.hpp`) and solved level by level,
  then as a whole for the polish and the acceptance. A level that fails is named; nothing is retried as one system.
  The one stall of the corpus (a moving mesh started off uniform) converges. `ic_decomposition()`;
  `CRONOS_IC_DECOMPOSITION` overrides the option.
* **Scalar blocks without KINSOL:** a row affine in its unknown (`FFInv` at setup) by one exact step, any other by a
  safeguarded Newton iteration within its bounds. The affine step is repeated where the rounding of the value the
  unknown leaves can reach `FTOL` (the flux through a valve that shuts at a stage boundary, 3e6 to 4e3, left its row
  at 1.2e-10 and the restart failed), and taken back where it does not reduce the residual.
  **`FFModel::set_state_bounds` / `set_rate_bounds`** (C++ and Python): an enclosure the model asserts, read by that
  iteration to select a root and by **`INITIAL.CHECK_BOUNDS`** (default false), which fails a solution outside them,
  by name.
* **The Newton solves:** a point within 10x of the round-off of its rows is a root (KINSOL reported -5 there); a
  stall far from a root is a failure, no longer a rank-deficient root the integration started from; a residual is
  evaluated once at a point (the initialisations 12 to 14% faster); the dense Jacobian's buffer is allocated for a
  dense solve only.
* **`OUTPUT.RECORDING = INTERPOLATED`** (default `AT_STOPS`, as before): the records read from the steps that pass
  them, so the integration is the one with no record, to the bit, whatever `RESRECORD` is. With `AT_STOPS` 50 records
  per stage turned 187 steps into 453 or 749 on a vented reactor at rtol 1e-10. `CRONOS_RECORDING` overrides it.
* **DAESLV integrates one sensitivity system per registered direction**, not per parameter (one of 24 registered:
  33 to 6 ms on a 40-state DAE); `val_function_gradient()` has one row per direction, as ODESLV's.
* **Method of lines:** the residual operation propagates its tangents (`FFTanMOLRES`, `FFMOLRES::has_tangent`), so a
  level's scalar blocks take one directional derivative and setup no longer gathers the whole Jacobian for a
  derivative in one variable (DAESLV_molburger_elem 8% faster); a stage's dF/dy and dF/dp by one differentiation.

### Models, inputs and outputs

* **An input distributed along a direction is a leaf of the order reduction's chain rule**, its partial the
  derivative of its interpolant on each element (zero for one value per element). A derivative along t of an input
  with more than one value per element is refused by name on ODESLV, DAESLV and under the method of lines (they hold
  its interpolant); OCFESLV evaluates it. OCFESLV's audit of a reduced system counts state columns, not input ones.
* **A row's residual is written on the row's nodes** (`OCFEBASE::_on_row_nodes`): an input on its own nodes --
  fewer, more, or as many of another family -- no longer sets the row's grid. Under the method of lines `u_t = w(z)`
  sets up.
* **OCFESLV outputs over reductions:** an output that is not a sum of integrals of one kind is lifted or composed
  (`OCFEBASE::_sums_exactly`, `t_FctCompose`: each outermost reduction summed over its own elements, then the
  output's function once), in every arithmetic. An integral over t and space under a function becomes `OpI( J, t )`.
* **An operation in space of a reduction along t is moved inside it** (`FFModel::setup`, every solver):
  `OpE( f( R_t[a], q(z), z ), z, z0 ) = f( R_t[ OpE( a, z, z0 ) ], q(z0), z0 )` and
  `OpP( R_t[a], z ) = R_t[ OpP( a, z ) ]`.
  What cannot be moved -- a derivative in space of an expression of such a value -- is refused by name
  (`CAPTURE_NESTED_REFUSED`). **Under the method of lines** an integral over space of an expression of values reduced
  along t, and a function of reductions reading a parameter, the time or an evaluation in space, are taken.
* **Constants by name under the method of lines:** each is a time-invariant input of the semi-discretisation and a
  constant of the working model. `FFModel::var_declared_constant()`: the constants as declared, before and after
  setup.
* **`FFModel::set_model` copies every declaration** in one traversal (`_usr_remap`): transitions, fixed inputs,
  output sides, coordinate maps, moving meshes, the control registry; options of its own. Python: `FFModel.set_model`.
* **The preflight of a model is linear in the operations of a row or of an output** (one backward pass, where a
  scan per variable was cubic for a semi-discrete model): the method-of-lines drivers 1374 to 958 s together,
  DAESLV_molnatural 394 to 110 s; the setup of an adsorption cycle with 2240 unknowns 71 to 26 s.

### OCFESLV

* **Reads after a march:** `eval_colloc` reads the arrays it is given; a point in another window of the last march
  is read from its stored windows when the arrays are the march's own, and refused otherwise. An input with its own
  partition of t is located in it. A march for sensitivities keeps its windows.
* **Gauss nodes along t:** the element-start row is written on the trace where the element has no node at its start.
* **Python:** `OCFESLV.march_grid` and `march_trajectory` are bound again (a docstring ran over them).

### DAG operations

* **`FFODESLV`, `FFDAESLV`, `FFOCFESLV`, `FFOCFERES` and `FFMOLRES` on `mc::FFHOME`:** one solver per DAG, shared by
  an operation and its derivatives (three set-ups for an insertion and two differentiations under `COPY`, now one);
  options per operation (Source changes); `uid()` stamps by which a DAG finds its copy; `dag_options( &DAG )` (C++
  and Python) for a library that holds a DAG but not its handles; `FFMOLRES`'s `COPY` copies (it behaved as
  `TRANSFER`).
* **`FFOCFERES` on a marching solver is the map of the whole horizon** (`OCFESLV::n_horizon_*`, `eval_horizon`,
  `deriv_horizon`): the windows stacked, each with its continuity on the one before; sparse, block lower-bidiagonal.
  Monolithic, the collocation's own map as before.
* **`FFOCFERES`'s output rows** carry the derivative of a value along t to the states
  (`OCFESLV::deferred_value_weights()`); the operation's derivative is the numeric one whatever `options.SYMDIFF`.

### Python and notebooks

* The calls above are bound: the moving mesh and the coordinate map, `eval_solution` / `val_time` on the
  integrators, `set_state_bounds`, `ic_decomposition`, `FFModel.set_model`, `dag_options`, the horizon sizes.
* **Notebook `MovingMesh_tutorial`:** Burgers' equation by the method of lines on a fixed and on a moving mesh,
  declared in Python, against the exact solution; the mesh started at rest; a front where the fixed mesh fails.
* **The tutorials are notebooks only:** the Python script kept beside each notebook is removed
  (`jupyter nbconvert --to script` writes one); the READMEs and the install rule follow.

### Build, tests and tools

* **MC++ 5.2.0** (`MCPP_REF`, `pymcpp~=5.2.0`): CRONOS needs its `FFHOME::dag_options` and the `FFDom` default; the
  module refuses to import next to a `pymcpp` 5.1.
* **`ffblock.hpp`** (`mc::FFBLOCK`, formerly MC++'s `mchsl.hpp`): block-triangular forms on HSL under
  `CRONOS_WITH_HSL` (was `ENABLE_HSL`, still accepted), on SuiteSparse BTF otherwise, so the wheels have them.
* **CMake:** `CUSTOM_PYTHON_PATH` is a PATH, so a relative value keeps working after a regeneration.
* **Clang warnings** (the macOS and Windows wheel builds): a lambda names what it takes from a structured binding
  (`[&, &M = M]`: C++17 has no capture of a binding, which GCC and recent Clang accept as an extension); `override` on
  the members of `ODESLV_CVODES`, `FFOCFESLV` and `FFGradOCFESLV` that lacked it; counters that nothing read are
  removed. CMake gives Armadillo the include directory of the SuperLU the module links (`ARMA_SUPERLU_INCLUDE_DIR`:
  Armadillo's package otherwise looks where it was configured and, on Homebrew, falls back on built-in definitions),
  and defines `_CRT_SECURE_NO_WARNINGS` on Windows.
* **New gates:** DAESLV_icblocks, DAESLV_registry, DAESLV_setmodel, DAESLV_molmove, DAESLV_molburger,
  DAESLV_molburger_move, DAESLV_molburger_elem, DAESLV_molmass, DAESLV_molnatural, test/BLOCK; DAESLV_molburger_mesh
  (the tutorial's model); DAESLV_molcycle (a pressure-vacuum swing adsorption cycle, by four solves and as one model
  across its stage boundaries; the four step models on a moving mesh; writes its profiles for gnuplot); new sections of DAESLV_inputs, DAESLV_moltime,
  DAESLV_molsetup, DAESLV_molsens, DAESLV_molpde, DAESLV_record, DAESLV_trans, ODESLV_record, ODESLV_icsens,
  ODESLV_test10, OCFE_inpcolloc, OCFE_marching, OCFE_capture_nested, OCFE_causal, OCFE_ffocfe, OCFE_parallel,
  OCFE_symdiff1, OCFE_autoelim; the Python checks.
* **OCFE_hybrid_adequacy on a model that has a dependent claim:** the fault it injects into the keep-explicit
  selection (`CRONOS_FORCE_BAD_KEEP_EXPLICIT`) acts only where one interface claim depends on others. Its model, the
  geometry of OCFE_scalar_nest, has none since the rule above, so it set up under the fault and the driver failed.
  The fault now goes into a diffusion with an equation of state and a Darcy velocity (OCFE_strongcorner's), whose
  setup fails at the pivot search of the `IC_STRONG` elimination; the driver reads the attribution of the stall
  (written at `DISPLAY_LEVEL` 2; its level was 1, so those lines were never in its output) and checks the verdict
  and the figures. The former model stays as the check that the fault is not felt where no claim depends on another.

### Known gaps

* **Inputs:** a derivative along t of an input with more than one value per element is refused on the integrators
  (declare the rate as an input, or use OCFESLV); under the method of lines a row that reads nothing over a space
  direction (`u_t = p`) is refused by the model's check.
* **Outputs:** a derivative in space of an expression of a value reduced along t (`OpP( sqr( OpI( u, t ) ), z )`) is
  refused; `eval()`'s output rows on a marching solver are zero away from the solved point; under the method of lines
  an integral over t of an expression at one point of space adds its integrand at every node to the unknowns.
* **Galerkin closure:** Gauss elements together with a second direction without a node at each end are refused;
  essential conditions at a face without a node are not in the consistent form; the method of lines takes no Gauss
  or Radau space elements with a second-order operator; a transition whose data jump across element boundaries is
  not conservative; an operator of order three is refused. `ROW_WEIGHT_EQUAL` stays the default.
* **Moving meshes:** one moving direction; an evaluation at a point the mesh moves across is not built (pin the
  boundary); sensitivities through the boundaries and robust `TAU` / `SIGMA` are not measured; OCFESLV takes about a
  minute per 10 elements in t on a moving mesh. A monitor on a state the model does not otherwise differentiate (a
  loading) keeps multipliers explicit under the collocated closure and does not set up under the Galerkin one. A PSA
  cycle on a moving mesh runs its first cycle step by step and stalls in the adsorption that follows (DAESLV_molcycle
  `moving`): a monitor on the mole fraction reads the boundary layer of the feed's inlet condition.
* **Sharp fronts:** no upwinding where a convective coefficient is not a constant (`IC_WEAK` refuses it), so a front
  narrower than the mesh leaves oscillations behind it under `IC_STRONG` -- they fade behind an isothermal adsorption
  front and go with refinement; with an energy balance and almost no axial conduction they stay, node to node, in the
  temperature and the loadings (DAESLV_molcycle). A consistent artificial diffusion written in the model removes
  them: `c |v| h` on the gas dispersion and `c eps Cp C |v| h` on the conduction, `h` the node spacing (DAESLV_molcycle
  `diffusion`; `c = 1/2` is what first-order upwinding carries). On 10 x 4 and 20 x 4 elements with `c = 0.25 .. 0.5`:
  the temperature's ripple behind the front 2.4 and 0.7 K -> below 0.1 K, the indicators within 5e-4 of each other,
  30 to 50% fewer integration steps; the sharp features at the inlet are smeared (first order). On the temperature
  alone it is not enough on 10 x 4. Not in the library: the model writes it.
* **`SAT_ENERGY` on convective models**, no `FFModel::bdiff`, fixed transition times, explicit maps only in ODESLV,
  a fixed time-varying input refused under the method of lines, KINSOL an opt-in in OCFESLV: as in 5.2.0. The gaps
  listed under 5.1.0 stand.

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
