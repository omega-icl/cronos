#!/usr/bin/env python3
"""check_daeslv_mol.py -- a model distributed in space on DAESLV, from Python (MoL phases 7'b-6c, 7).

The declared model is the PDE; DAESLV integrates its semi-discretisation by the method of lines. The checks
mirror the C++ gates (DAESLV_molpde, DAESLV_moltime) with closed forms where one exists:
  (A) a rod with a Dirichlet inlet p: DAESLV's output = OCFESLV's, forward = adjoint = central difference in p;
  (B) a TIME-VARYING inlet g(t) collocated in t: one gradient row per declared DOF, = central differences;
  (C) a TRANSITION u(tau+) = u(tau-)/2 on a zero-flux rod with a source: J and dJ/dp = closed forms, exact on
      any mesh (a uniform field is in the operator's kernel);
  (D) the semi-discrete system's unknowns and the fields' nodes, from semidiscrete_states / semidiscrete_nodes;
  (E) nonlinear functions of horizon integrals; (F) a trajectory output; (G) a transition reading an input;
  (H) a moving mesh (set_moving_mesh, FFModel.MovingMesh, moving_mesh, reset_moving_mesh): Burgers against Cole-Hopf;
  (I) a map given (set_coordinate_map, reset_coordinate_map, EqnOptions.reference_frame): Burgers on an analytic map.
  (J) the solution read at a point (eval_solution, eval_coordinate_map, val_time): x the physical coordinate on a
      moving mesh and on a map; the same call on OCFESLV.
  (K) reductions in space of reductions in t: the integral over space of the square of a profile integrated over t,
      an evaluation in space of an integral over t, a parameter times a reduction -- DAESLV and OCFESLV.
  (L) constants by name: a constant of the model given at solve, as on OCFESLV and a pointwise model -- with or without
      a declared value, beside an input over t, through FFDAESLV.
"""
import math, os, sys
for d in reversed(os.environ.get("CRONOS_PYPATH", "").split(":")):
    if d and d not in sys.path:
        sys.path.insert(0, d)
from pymcpp import FFGraph, FFVar, FFPartial, FFIntegral, FFEval, exp as ffexp, sqrt as ffsqrt, sin as ffsin, cos as ffcos
from cronos import FFDom, FFModel, DAESLV, OCFESLV, CollocationOptions, FFDAESLV

npass = nfail = 0
def check(cond, what):
    global npass, nfail
    print("  %s  %s" % ("PASS" if cond else "FAIL", what))
    if cond: npass += 1
    else: nfail += 1
def rel(a, b):
    return abs(a - b) / max(1., abs(b))

OpP, OpI = FFPartial(), FFIntegral()
ALPHA, TEND = 0.1, 1.
TI = FFDom.ALL - FFDom.LB
ZI = FFDom.ALL - FFDom.LB - FFDom.UB
Role = FFModel.EqnRole
io, ib, ii = FFModel.EqnOptions(Role.INTERIOR), FFModel.EqnOptions(Role.BOUNDARY), FFModel.EqnOptions(Role.INITIAL)

def tight(S):
    o = S.options.SOLVE
    if isinstance(S, DAESLV):
        o.RTOL = o.ATOL = o.RTOLS = o.ATOLS = o.RTOLB = o.ATOLB = 1e-10
        o.NMAX = 20000
        o.VERBOSE = 0
    else:
        o.RES_TOL = 1e-12
    S.options.DISPLAY_LEVEL = 0

def rod(cls, inlet="param", nodes_t=3):
    """The rod u_t = ALPHA u_zz on z in [0,1], u(t,0) = inlet (a parameter p or a time-varying g(t)), u_z(t,1) = 0,
    u(0,z) = p (1-z)^2 (consistent with both boundary conditions, so the solution is smooth and J stays linear in
    p; with g(t) the initial field is 0); output J = int_0^1 u dz at TEND.  Returns (S, p_or_g, (t, z, u))."""
    G = FFGraph()
    t, z, u = G.add_var("t"), G.add_var("z"), G.add_var("u")
    S = cls(G)
    S.add_domain(t, FFDom(0., TEND, 2, FFDom.LGR, nodes_t))
    S.add_domain(z, FFDom(0., 1., 3, FFDom.LGL, 5))
    S.set_evolution_domain(t)
    S.add_state(u, [t, z], ref=0.5)
    if inlet == "param":
        w = G.add_var("p"); S.add_input(w, ref=1.)
    else:
        w = G.add_var("g"); S.add_input(w, [t], ref=1., type=FFDom.LGL, n_node=3)   # 3 levels per stage
    S.add_equation(OpP(u, t) - OpP(ALPHA * OpP(u, z), z), [t, z], [TI, ZI], io)
    S.add_equation(u - w,     [t, z], [TI, FFDom.LB], ib)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.UB], ib)
    S.add_equation(u - (w * (1. - z) * (1. - z) if inlet == "param" else 0.), [t, z], [FFDom.LB, FFDom.ALL], ii)
    S.add_output(OpI(u, z), [t], point=[TEND])
    if cls is DAESLV:
        S.options.INTERFACE.IMPOSITION = CollocationOptions.IC_STRONG
        S.options.INTERFACE.SAT_SIGMA0 = 10.
    tight(S)
    return S, w, (t, z, u)

# ---- (A) Dirichlet inlet p: DAESLV == OCFESLV, forward == adjoint == central difference
print("(A) a rod with a Dirichlet inlet p, on DAESLV and on OCFESLV")
P = 0.7
S, p, (t, z, u) = rod(DAESLV)
check(S.setup(), "DAESLV setup of the PDE  (%s)" % (S.extract_error() or "ok"))
check(S.solve({p: P}) == DAESLV.NORMAL, "solve({p: P})")
J = S.val_function()[0]
O, po, _ = rod(OCFESLV, nodes_t=6)                      # OCFESLV at time order 6: the gap is its time error
check(O.setup(), "OCFESLV setup of the same declaration")
check(O.solve({po: P}) == OCFESLV.NORMAL, "OCFESLV solve({p: P})")
Jo = O.val_function()[0]
print("  J: DAESLV %.6e  OCFESLV %.6e  rel %.2e" % (J, Jo, rel(J, Jo)))
check(rel(J, Jo) < 1e-4, "DAESLV's output = OCFESLV's at time order 6, to 1e-4")
check(S.solve_fsens({p: P}) == DAESLV.NORMAL, "solve_fsens({p: P})")
gf = S.val_function_gradient()[0][0]                     # one row per parameter, one column per output
check(S.solve_asens({p: P}) == DAESLV.NORMAL, "solve_asens({p: P})")
ga = S.val_function_gradient()[0][0]
h = 1e-4
S.solve({p: P + h}); Jp = S.val_function()[0]
S.solve({p: P - h}); Jm = S.val_function()[0]
fd = (Jp - Jm) / (2 * h)
print("  dJ/dp: fwd %.6e  adj %.6e  FD %.6e" % (gf, ga, fd))
check(rel(gf, ga) < 1e-8, "forward = adjoint, to 1e-8")
check(rel(gf, fd) < 1e-6, "forward = central difference, to 1e-6")
# J is linear in p: dJ/dp = J/p exactly
check(rel(gf, J / P) < 1e-8, "dJ/dp = J/p (J linear in p), to 1e-8")

# ---- (B) a time-varying inlet g(t): one gradient row per DOF, each = a central difference
print("(B) a time-varying Dirichlet inlet g(t), 3 LGL levels on each of 2 stages")
S, g, (t, z, u) = rod(DAESLV, inlet="tv")
check(S.setup(), "setup  (%s)" % (S.extract_error() or "ok"))
dofs = S.input_dofs(g)
check(len(dofs) == 6, "6 declared DOFs for g (3 levels x 2 stages): %d" % len(dofs))
vals = [1. + 0.3 * k for k in range(len(dofs))]
check(S.solve_fsens({g: vals}) == DAESLV.NORMAL, "solve_fsens({g: [values by DOF]})")
J0 = S.val_function()[0]
gf = [r[0] for r in S.val_function_gradient()]            # one row per declared DOF of g, in input_dofs order
check(S.solve_asens({g: vals}) == DAESLV.NORMAL, "solve_asens({g: [values by DOF]})")
ga = [r[0] for r in S.val_function_gradient()]
check(len(gf) == len(dofs) and len(ga) == len(dofs), "one gradient row per declared DOF, forward and adjoint")
fd, h = [], 1e-4
for k in range(len(dofs)):
    vp = list(vals); vp[k] += h; S.solve({g: vp}); Jp = S.val_function()[0]
    vm = list(vals); vm[k] -= h; S.solve({g: vm}); Jm = S.val_function()[0]
    fd.append((Jp - Jm) / (2 * h))
scale = max(1e-12, max(abs(v) for v in fd))
e_fa = max(abs(a - b) for a, b in zip(gf, ga)) / scale
e_fd = max(abs(a - b) for a, b in zip(gf, fd)) / scale
for k in range(len(dofs)):
    print("  DOF %d: fwd %.4e  adj %.4e  FD %.4e" % (k, gf[k], ga[k], fd[k]))
print("  max scaled: adj-fwd %.2e  fwd-FD %.2e" % (e_fa, e_fd))
check(e_fa < 1e-8, "adjoint = forward, to 1e-8 scaled by the largest gradient")
check(e_fd < 1e-5, "forward = central differences, to 1e-5 scaled")

# ---- (C) a transition on the field: closed forms exact on any mesh
print("(C) a transition u(tau+) = u(tau-)/2 at tau = 0.5 on a zero-flux rod with a source p e^-t")
TAU, PS = 0.5, 0.7
eT, eTau = math.exp(-TEND), math.exp(-TAU)
Jex  = 0.5 * (1. + PS * (1. - eTau)) + PS * (eTau - eT)
dJex = 0.5 * (1. - eTau) + eTau - eT
def rod_tr():
    G = FFGraph()
    t, z, u, p = G.add_var("t"), G.add_var("z"), G.add_var("u"), G.add_var("p")
    S = DAESLV(G)
    S.add_domain(t, FFDom(0., TEND, 2, FFDom.LGR, 3))
    S.add_domain(z, FFDom(0., 1., 3, FFDom.LGL, 5))
    S.set_evolution_domain(t)
    S.add_state(u, [t, z], ref=1.)
    S.add_input(p, ref=1.)
    S.add_equation(OpP(u, t) - OpP(ALPHA * OpP(u, z), z) - p * ffexp(-t), [t, z], [TI, ZI], io)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.LB], ib)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.UB], ib)
    S.add_equation(u - 1.,    [t, z], [FFDom.LB, FFDom.ALL], ii)
    S.add_transition([0.5 * u], [u], t, TAU)
    S.add_output(OpI(u, z), [t], point=[TEND])
    S.options.INTERFACE.IMPOSITION = CollocationOptions.IC_STRONG
    S.options.INTERFACE.SAT_SIGMA0 = 10.
    tight(S)
    return S, p
S, p = rod_tr()
check(S.setup(), "setup with a transition  (%s)" % (S.extract_error() or "ok"))
check(S.solve({p: PS}) == DAESLV.NORMAL, "solve")
J = S.val_function()[0]
check(S.solve_fsens({p: PS}) == DAESLV.NORMAL, "solve_fsens across the stop")
gf = S.val_function_gradient()[0][0]
check(S.solve_asens({p: PS}) == DAESLV.NORMAL, "solve_asens across the stop")
ga = S.val_function_gradient()[0][0]
print("  J %.8e (closed form %.8e)   dJ/dp fwd %.8e adj %.8e (closed form %.8e)" % (J, Jex, gf, ga, dJex))
check(rel(J, Jex) < 1e-8, "J = closed form, to 1e-8")
check(rel(gf, dJex) < 1e-8 and rel(ga, dJex) < 1e-8, "dJ/dp = closed form, forward and adjoint, to 1e-8")

# ---- (D) the semi-discrete system
print("(D) the semi-discrete system's unknowns and the field's nodes")
S, p, (t, z, u) = rod(DAESLV)
check(S.setup(), "setup  (%s)" % (S.extract_error() or "ok"))
xc = S.semidiscrete_states()
nodes = S.semidiscrete_nodes(u)
print("  %d semi-discrete unknowns; u has %d nodes" % (len(xc), len(nodes)))
check(len(xc) == S.nx() and len(xc) > 0, "semidiscrete_states has nx entries")
check(len(nodes) == 15, "u has 15 nodes on 3 LGL(5) elements (each element owns its end nodes): %d" % len(nodes))
cols = [c for c, _ in nodes]
zs = [coord[z] for _, coord in nodes]
check(all(0 <= c < len(xc) for c in cols) and len(set(cols)) == len(cols), "node columns valid and distinct")
check(all(zs[i+1] >= zs[i] - 1e-12 for i in range(len(zs) - 1)) and abs(zs[0]) < 1e-14 and abs(zs[-1] - 1.) < 1e-14,
      "node coordinates non-decreasing from 0 to 1 (mesh order, the interface nodes doubled)")

# ---- (E) nonlinear functions of horizon integrals: on the zero-flux rod with u0 = 1 and source p e^-t the
#      inventory is J(t) = 1 + p (1 - e^-t) exactly, so A = int J dt, B = int J^2 dt, sqrt A and A/B are closed
print("(E) nonlinear functions of horizon integrals: A, sqrt A, A/B with B = int (int u dz)^2 dt")
PE = 0.7; e1, e2 = math.exp(-TEND), math.exp(-2. * TEND)
Ae, dAe = 1. + PE * e1, e1
Be = (1 + PE) ** 2 - 2 * PE * (1 + PE) * (1 - e1) + PE * PE * (1 - e2) / 2.
dBe = 2 * (1 + PE) - 2 * (1 + 2 * PE) * (1 - e1) + PE * (1 - e2)
Fe = [Ae, math.sqrt(Ae), Ae / Be]
dFe = [dAe, dAe / (2 * math.sqrt(Ae)), (dAe * Be - Ae * dBe) / (Be * Be)]
def rod_nl():
    G = FFGraph()
    t, z, u, p = G.add_var("t"), G.add_var("z"), G.add_var("u"), G.add_var("p")
    S = DAESLV(G)
    S.add_domain(t, FFDom(0., TEND, 2, FFDom.LGR, 3))
    S.add_domain(z, FFDom(0., 1., 3, FFDom.LGL, 5))
    S.set_evolution_domain(t)
    S.add_state(u, [t, z], ref=1.)
    S.add_input(p, ref=1.)
    S.add_equation(OpP(u, t) - OpP(ALPHA * OpP(u, z), z) - p * ffexp(-t), [t, z], [TI, ZI], io)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.LB], ib)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.UB], ib)
    S.add_equation(u - 1.,    [t, z], [FFDom.LB, FFDom.ALL], ii)
    J = OpI(u, z); A = OpI(J, t); B = OpI(J * J, t)
    S.add_output(A); S.add_output(ffsqrt(A)); S.add_output(A / B)
    S.options.INTERFACE.IMPOSITION = CollocationOptions.IC_STRONG
    S.options.INTERFACE.SAT_SIGMA0 = 10.
    tight(S)
    return S, p
S, p = rod_nl()
check(S.setup() and S.nf() == 3, "three nonlinear outputs set up (nf = 3)  (%s)" % (S.extract_error() or "ok"))
check(S.solve({p: PE}) == DAESLV.NORMAL, "solve")
F = list(S.val_function())
check(S.solve_fsens({p: PE}) == DAESLV.NORMAL, "solve_fsens")
dF = list(S.val_function_gradient()[0])
check(S.solve_asens({p: PE}) == DAESLV.NORMAL, "solve_asens")
dA = list(S.val_function_gradient()[0])
print("  A %.8e sqrtA %.8e A/B %.8e   d/dp fwd %.6e %.6e %.6e" % (F[0], F[1], F[2], dF[0], dF[1], dF[2]))
check(max(rel(a, b) for a, b in zip(F, Fe)) < 1e-8, "values = closed forms, to 1e-8")
check(max(rel(a, b) for a, b in zip(dF, dFe)) < 1e-8, "forward gradients = closed forms, to 1e-8")
check(max(rel(a, b) for a, b in zip(dA, dFe)) < 1e-6, "adjoint gradients = closed forms, to 1e-6")

# ---- (F) trajectories and (G) a transition reading an input, on the same rod: u(t,z) = 1 + p (1 - e^-t) at every node
print("(F) trajectories and (G) a transition reading an input")
PF, RF, TAUF = 0.7, 0.6, 0.5
def rod_fg(variant):
    G = FFGraph()
    t, z, u, p, r = G.add_var("t"), G.add_var("z"), G.add_var("u"), G.add_var("p"), G.add_var("r")
    S = DAESLV(G)
    S.add_domain(t, FFDom(0., TEND, 2, FFDom.LGR, 3))
    S.add_domain(z, FFDom(0., 1., 3, FFDom.LGL, 5))
    S.set_evolution_domain(t)
    S.add_state(u, [t, z], ref=1.)
    S.add_input(p, ref=1.)
    if variant == 1:
        S.add_input(r, ref=1.)
    S.add_equation(OpP(u, t) - OpP(ALPHA * OpP(u, z), z) - p * ffexp(-t), [t, z], [TI, ZI], io)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.LB], ib)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.UB], ib)
    S.add_equation(u - 1.,    [t, z], [FFDom.LB, FFDom.ALL], ii)
    if variant == 0:
        S.add_output(FFEval()(u, {z: 1}, {z: 1.}), [t], masks=[FFDom.ALL])     # a trajectory of u(t, 1)
    else:
        S.add_transition([r * u], [u], t, TAUF)
        S.add_output(OpI(u, z), [t], point=[TEND])
    S.options.INTERFACE.IMPOSITION = CollocationOptions.IC_STRONG
    S.options.INTERFACE.SAT_SIGMA0 = 10.
    tight(S)
    return S, p, r
S, p, r = rod_fg(0)
check(S.setup(), "a trajectory output sets up  (%s)" % (S.extract_error() or "ok"))
check(S.solve_fsens({p: PF}) == DAESLV.NORMAL, "solve_fsens")
F, Gf = list(S.val_function()), list(S.val_function_gradient()[0])
tk = [0., 0.5, 1.]
check(len(F) == 3 and max(rel(F[i], 1. + PF * (1. - math.exp(-tk[i]))) for i in range(3)) < 1e-8,
      "u(t_k, 1) at the 3 stage times = 1 + p (1 - e^-t_k), to 1e-8")
check(max(abs(Gf[i] - (1. - math.exp(-tk[i]))) for i in range(3)) < 1e-8, "d u(t_k, 1) / dp = 1 - e^-t_k, to 1e-8")
S, p, r = rod_fg(1)
check(S.setup(), "a transition reading an input sets up  (%s)" % (S.extract_error() or "ok"))
e5, e1 = math.exp(-TAUF), math.exp(-TEND)
for name, solve in (("forward", S.solve_fsens), ("adjoint", S.solve_asens)):
    check(solve({p: PF, r: RF}) == DAESLV.NORMAL, "solve, %s" % name)
    J, G = S.val_function()[0], S.val_function_gradient()
    check(rel(J, RF * (1. + PF * (1. - e5)) + PF * (e5 - e1)) < 1e-8
          and rel(G[0][0], RF * (1. - e5) + e5 - e1) < 1e-6 and rel(G[1][0], 1. + PF * (1. - e5)) < 1e-6,
          "u(tau+) = r u(tau-): J, dJ/dp and dJ/dr = closed forms (%s)" % name)

# ---- (H) a moving mesh: Burgers u_t + u u_x = EPS u_xx, u = 0 at both ends, u(0,x) = sin(2 pi x) + sin(pi x)/2, on 10
#      elements of 8 Gauss-Lobatto nodes, CLOSURE_GALERKIN, TAU 2, SIGMA 1 (DAESLV_molburger_elem (H), from Python).
#      Measured at t = 0.25: max error 1.7e-3 on the fixed mesh, 2.4e-6 on the moving one (bound 1e-5).
EPS, TB, NB = 1e-2, 0.25, 10
def burger(moving, pinned=(), equi=False):
    G = FFGraph()
    t, x, u = G.add_var("t"), G.add_var("x"), G.add_var("u")
    S = DAESLV(G)
    S.add_domain(t, FFDom(0., TB, 25, FFDom.LGR, 2))
    S.add_domain(x, FFDom(0., 1., NB, FFDom.LGL, 8))
    S.set_evolution_domain(t)
    S.add_state(u, [t, x])
    S.add_equation(OpP(u, t) + u * OpP(u, x) - EPS * OpP(u, {x: 2}), [t, x], [TI, ZI], io)
    S.add_equation(u - (ffsin(2. * math.pi * x) + 0.5 * ffsin(math.pi * x)), [t, x], [FFDom.LB, FFDom.ALL], ii)
    S.add_equation(u, [t, x], [TI, FFDom.LB], ib)
    S.add_equation(u, [t, x], [TI, FFDom.UB], ib)
    S.update_ref(u, lambda c: math.sin(2. * math.pi * c[x]) + 0.5 * math.sin(math.pi * c[x]))
    if moving:
        mm = FFModel.MovingMesh()
        mm.TAU = 2.; mm.SIGMA = 1.; mm.STATES = [u]; mm.PINNED = set(pinned)
        if equi: mm.INITIAL = FFModel.MovingMesh.EQUIDISTRIBUTED
        S.set_moving_mesh(x, mm)
    S.options.INTERFACE.IMPOSITION = CollocationOptions.IC_STRONG
    S.options.INTERFACE.CLOSURE = CollocationOptions.CLOSURE_GALERKIN
    S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = 1e-8
    S.options.SOLVE.NMAX = 20000; S.options.SOLVE.VERBOSE = 0; S.options.DISPLAY_LEVEL = 0
    burger.t = t                                 # the evolution variable of the model just declared, for (J)
    return S, x, u
def cole_hopf(t, x, eps=EPS):
    """u = int (x-y)/t K dy / int K dy, K = exp(-((x-y)^2/(2t) + U0(y))/(2 eps)): the midpoint rule over +-L"""
    U0 = lambda y: (1. - math.cos(2. * math.pi * y)) / (2. * math.pi) + (1. - math.cos(math.pi * y)) / (2. * math.pi)
    L, n = math.sqrt(2. * t * (0.7 + 90. * eps)), 4000
    ys = [x - L + 2. * L * (i + 0.5) / n for i in range(n)]
    F = [(x - y) ** 2 / (2. * t) + U0(y) for y in ys]
    Fm = min(F)
    K = [math.exp(-(f - Fm) / (2. * eps)) for f in F]
    return sum((x - y) / t * k for y, k in zip(ys, K)) / sum(K)
def burger_error(S, x, u):
    """max |u - Cole-Hopf| at the nodes at TB; the node's x from the boundaries (the map is affine per element)"""
    last = S.val_state()[-1]
    s = S.moving_mesh(x)
    b = [k / NB for k in range(NB + 1)] if not s else \
        [v if isinstance(v, float) else last[S.semidiscrete_nodes(v)[0][0]] for v in s]
    err = 0.
    for col, c in S.semidiscrete_nodes(u):
        e = min(NB - 1, max(0, int(math.floor(NB * c[x] - 1e-9))))
        xk = b[e] + (b[e + 1] - b[e]) * (NB * c[x] - e)
        err = max(err, abs(last[col] - cole_hopf(TB, xk)))
    return err, b
mm = FFModel.MovingMesh()
check(mm.EQUATION == FFModel.MovingMesh.MMPDE5 and mm.TAU.cst() and mm.TAU.num().val == 1. and mm.SIGMA.num().val == 1.
      and mm.STATES == [] and mm.PINNED == set() and mm.INITIAL == FFModel.MovingMesh.DECLARED,
      "MovingMesh(): MMPDE5, TAU 1, SIGMA 1, no states, nothing pinned, the declared start")
Gt = FFGraph(); w = Gt.add_var("w")
mm.TAU = w; mm.SIGMA = 0.5
check(not mm.TAU.cst() and mm.TAU.id == w.id and mm.SIGMA.num().val == 0.5, "MovingMesh: TAU and SIGMA take an FFVar or a float")
S, x, u = burger(False)
check(S.setup() and S.solve({}) == DAESLV.NORMAL and S.moving_mesh(x) == [], "Burgers, fixed mesh: solved; moving_mesh(x) is empty")
ef, _ = burger_error(S, x, u)
S, x, u = burger(True)
check(S.moving_mesh(x) == [], "moving_mesh(x) is empty before setup()")
check(S.setup(), "Burgers, set_moving_mesh: sets up  (%s)" % (S.extract_error() or "ok"))
s = S.moving_mesh(x)
check(len(s) == NB + 1 and s[0] == 0. and s[-1] == 1. and all(isinstance(v, FFVar) for v in s[1:-1]),
      "moving_mesh(x): the ends 0. and 1., the %d interior boundaries states" % (NB - 1))
check(S.solve({}) == DAESLV.NORMAL, "Burgers, moving mesh: solved")
em, b = burger_error(S, x, u)
Sm, xm, um, tm, bm = S, x, u, burger.t, b       # kept for (J)
check(all(b[k] < b[k + 1] for k in range(NB)) and max(abs(b[k] - k / NB) for k in range(NB + 1)) > 0.05,
      "the boundaries at t = %g moved, in order  (%s)" % (TB, " ".join("%.3f" % v for v in b)))
check(em < 1e-5 and ef > 1e2 * em, "max error at t = %g: moving %.1e < 1e-5, fixed %.1e (the same nodes)" % (TB, em, ef))
S, x, u = burger(True, equi=True)
ok = S.setup() and S.solve({}) == DAESLV.NORMAL
e0, _ = burger_error(S, x, u) if ok else (1., None)
s0 = [v if isinstance(v, float) else S.val_state()[0][S.semidiscrete_nodes(v)[0][0]] for v in S.moving_mesh(x)] if ok else []
check(ok and max(abs(v - k / NB) for k, v in enumerate(s0)) > 0.05 and e0 < 1e-5,
      "INITIAL = EQUIDISTRIBUTED: the boundaries start at rest (s_1 = %.4f), max error at t = %g %.1e" % (s0[1] if s0 else -1., TB, e0))
S, x, u = burger(True, pinned=[5])
check(S.setup() and S.moving_mesh(x)[5] == 0.5 and isinstance(S.moving_mesh(x)[4], FFVar), "PINNED {5}: s_5 = 0.5, a number")
nxp = S.nx()
S.reset_moving_mesh()
check(S.setup() and S.moving_mesh(x) == [] and S.nx() < nxp, "reset_moving_mesh: a fixed mesh again (%d -> %d unknowns)" % (nxp, S.nx()))

# ---- (I) the map given: Burgers at EPS_I = 5e-2 on 10 x 8 (DAESLV_molmove (A), (D)) with x = xi + a t xi (1 - xi), a = 1/2 --
#      no unknown of the mesh; the error against Cole-Hopf at the node's place X(TI_END, xi). A state w with the row w - x = 0:
#      written in the reference frame it is xi at every node, else X.  Measured: 1.3e-9 on the map, 2.6e-9 on the fixed mesh.
EPS_I, TI_END, AM = 5e-2, 0.5, 0.5
def burger_map(map, refw=None, cls=DAESLV):
    """map: None the fixed mesh; 'id' the identity given as a map; 'X' the analytic map, J taken; 'XJ' the same, J given.
    refw: None no w; True / False w - x = 0 written in the reference frame or not.  Returns (S, x, u, w)"""
    G = FFGraph()
    t, x, u, w = G.add_var("t"), G.add_var("x"), G.add_var("u"), G.add_var("w")
    S = cls(G)
    S.add_domain(t, FFDom(0., TI_END, 10, FFDom.LGR, 2 if cls is DAESLV else 6))
    S.add_domain(x, FFDom(0., 1., 10, FFDom.LGL, 8))
    S.set_evolution_domain(t)
    S.add_state(u, [t, x])
    S.add_equation(OpP(u, t) + u * OpP(u, x) - EPS_I * OpP(u, {x: 2}), [t, x], [TI, ZI], io)
    S.add_equation(u - (ffsin(2. * math.pi * x) + 0.5 * ffsin(math.pi * x)), [t, x], [FFDom.LB, FFDom.ALL], ii)
    S.add_equation(u, [t, x], [TI, FFDom.LB], ib)
    S.add_equation(u, [t, x], [TI, FFDom.UB], ib)
    S.update_ref(u, lambda c: math.sin(2. * math.pi * c[x]) + 0.5 * math.sin(math.pi * c[x]))
    if refw is not None:
        S.add_state(w, [t, x])
        o = FFModel.EqnOptions(Role.INTERIOR); o.reference_frame = refw
        S.add_equation(w - x, [t, x], [FFDom.ALL, FFDom.ALL], o)
    X = x + AM * t * x * (1. - x)
    if map == "id":  S.set_coordinate_map(x, 1. * x)
    elif map == "X":  S.set_coordinate_map(x, X)
    elif map == "XJ": S.set_coordinate_map(x, X, 1. + AM * t * (1. - 2. * x))
    S.options.INTERFACE.IMPOSITION = CollocationOptions.IC_STRONG
    S.options.INTERFACE.CLOSURE = CollocationOptions.CLOSURE_GALERKIN
    if cls is DAESLV:
        S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = 1e-10
        S.options.SOLVE.NMAX = 20000; S.options.SOLVE.VERBOSE = 0
    else:
        S.options.SOLVE.MARCHING = True; S.options.SOLVE.RES_TOL = 1e-11; S.options.SOLVE.MAX_ITER = 60
    S.options.DISPLAY_LEVEL = 0
    burger_map.t = t                             # the evolution variable of the model just declared, for (J)
    return S, x, u, w
def nodal(S, x, v):
    last = S.val_state()[-1]
    return [(c[x], last[col]) for col, c in S.semidiscrete_nodes(v)]
xmap = lambda xi: xi + AM * TI_END * xi * (1. - xi)
U = {}
for map in (None, "id", "X", "XJ"):
    S, x, u, w = burger_map(map)
    check(S.setup() and S.solve({}) == DAESLV.NORMAL, "Burgers, %s: solved" % {None: "fixed mesh", "id": "the identity map",
          "X": "x = xi + a t xi (1 - xi)", "XJ": "the same map, J given"}[map])
    U[map] = nodal(S, x, u)
dif = lambda a, b: max(abs(p[1] - q[1]) for p, q in zip(U[a], U[b]))
check(dif(None, "id") < 1e-8, "the identity map = the fixed mesh, to 1e-8 (%.1e)" % dif(None, "id"))
check(dif("X", "XJ") < 1e-8, "J taken = J given, to 1e-8 (%.1e)" % dif("X", "XJ"))
ef = max(abs(v - cole_hopf(TI_END, xi, EPS_I)) for xi, v in U[None])
em = max(abs(v - cole_hopf(TI_END, xmap(xi), EPS_I)) for xi, v in U["X"])
check(em < 1e-8, "the map: max error at t = %g against Cole-Hopf at X(t, xi) %.1e < 1e-8 (fixed mesh %.1e)" % (TI_END, em, ef))
for refw in (True, False):
    S, x, u, w = burger_map("X", refw)
    ok = S.setup() and S.solve({}) == DAESLV.NORMAL
    W = nodal(S, x, w) if ok else []
    want = (lambda xi: xi) if refw else xmap
    err = max(abs(v - want(xi)) for xi, v in W) if W else 1.
    where, what = ("in the reference frame", "xi") if refw else ("in the physical frame", "X(t, xi)")
    check(ok and err < 1e-10, "w - x = 0 %s: w = %s at every node (%.1e)" % (where, what, err))
S.reset_coordinate_map()
check(S.setup() and S.solve({}) == DAESLV.NORMAL and max(abs(v - xi) for xi, v in nodal(S, x, w)) < 1e-10
      and max(abs(p[1] - q[1]) for p, q in zip(nodal(S, x, u), U[None])) < 1e-8,
      "reset_coordinate_map: the fixed mesh again (w = x = xi, u as on the fixed mesh)")

# ---- (J) the solution read at a point: S.eval_solution(u, {t: .., x: ..}), x the PHYSICAL coordinate as on a fixed mesh
#      (reference_frame=True: the declared one, where the nodes stay); S.eval_coordinate_map(x, {t: .., x: xi}): where a
#      declared point is; S.val_time(): the stage times.  On the moving mesh of (H) (kept: Sm), then on the analytic map
#      of (I), DAESLV against OCFESLV.  Measured: at the nodes' images 4e-15; on 101 uniform x at t = 0.25 5.2e-6
#      (as the reference coordinate: 0.78); OCFESLV - DAESLV on the map 9e-8.
def refused(call, key):
    try:
        call()
    except ValueError as e:
        return key in str(e)
    return False
S, x, u, t = Sm, xm, um, tm
T = S.val_time()
check(len(T) == len(S.val_state()) == 26 and T[0] == 0. and abs(T[-1] - TB) < 1e-15,
      "val_time(): the %d stage times, one per row of val_state()" % len(T))
last, dref, dphys = S.val_state()[-1], 0., 0.
for k, (col, c) in enumerate(S.semidiscrete_nodes(u)):
    sd = {x: FFDom.PLUS if k and k % 8 == 0 else FFDom.MINUS}     # the first node of an element: the element starting there
    X = S.eval_coordinate_map(x, {t: TB, x: c[x]}, sd)
    dref = max(dref, abs(S.eval_solution(u, {t: TB, x: c[x]}, sd, True) - last[col]))
    dphys = max(dphys, abs(S.eval_solution(u, {t: TB, x: X}, side=sd) - last[col]))
check(dref < 1e-13, "moving mesh, reference_frame=True: at the declared nodes, val_state (%.1e)" % dref)
check(dphys < 1e-12, "... the physical coordinate (the default): at the image of each node, the nodal value (%.1e)" % dphys)
s = [v if isinstance(v, float) else S.eval_solution(v, {t: TB}) for v in S.moving_mesh(x)]
check(s == bm, "an element boundary (a lumped state): eval_solution(s_k, {t: T}) is its entry of val_state")
grid = [i / 100. for i in range(101)]
eg = max(abs(S.eval_solution(u, {t: TB, x: xx}) - cole_hopf(TB, xx)) for xx in grid)
er = max(abs(S.eval_solution(u, {t: TB, x: xx}, reference_frame=True) - cole_hopf(TB, xx)) for xx in grid)
check(eg < 5e-5 and er > 1e3 * eg, "on 101 uniform x at t = %g: max error %.1e < 5e-5; read as the reference coordinate %.1e" % (TB, eg, er))
check(abs(S.eval_solution(u, {t: T[10], x: 0.4}) - cole_hopf(T[10], 0.4)) < 5e-5, "... at another stage time (t = %g)" % T[10])
check(refused(lambda: S.eval_solution(u, {t: 0.123, x: 0.5}), "is not a time the solve kept"), "refused by name: a time the solve did not keep")
check(refused(lambda: S.eval_solution(u, {t: TB, x: 1.5}), "outside the image"), "refused by name: a point outside the image of the direction")
check(refused(lambda: S.eval_solution(u, {x: 0.5}), "has no time"), "refused by name: a point with no time")
S, x, u, w = burger_map("X");  t = burger_map.t
S.options.OUTPUT.RESRECORD = 3                   # three records per stage: two inside it, and its end
O, xo, uo, wo = burger_map("X", cls=OCFESLV);  to = burger_map.t
ok = S.setup() and S.solve({}) == DAESLV.NORMAL and O.setup() and O.solve({}) == OCFESLV.NORMAL
T, Tr = (S.val_time(), list(S.results_solve.t)) if ok else ([], [])
check(len(T) == 11 == len(S.val_state()) and len(Tr) > 30 and abs(Tr[1] - TI_END / 30.) < 1e-14
      and abs(S.eval_solution(u, {t: Tr[1], x: 0.3}) - cole_hopf(Tr[1], 0.3, EPS_I)) < 1e-6,
      "with records (OUTPUT.RESRECORD = 3): val_time() the %d stage times; eval_solution reads a record, at a time of results_solve.t" % len(T))
dm = max(abs(S.eval_coordinate_map(x, {t: TI_END, x: xx}) - xmap(xx)) + abs(O.eval_coordinate_map(xo, {to: TI_END, xo: xx}) - xmap(xx))
         for xx in grid) if ok else 1.
check(ok and dm < 1e-13, "the analytic map, DAESLV and OCFESLV: eval_coordinate_map = xi + a t xi (1 - xi) (%.1e)" % dm)
ed = max(abs(S.eval_solution(u, {t: TI_END, x: xx}) - cole_hopf(TI_END, xx, EPS_I)) for xx in grid) if ok else 1.
eo = max(abs(O.eval_solution(uo, {to: TI_END, xo: xx}) - cole_hopf(TI_END, xx, EPS_I)) for xx in grid) if ok else 1.
do = max(abs(O.eval_solution(uo, {to: TI_END, xo: xx}) - S.eval_solution(u, {t: TI_END, x: xx})) for xx in grid) if ok else 1.
er = max(abs(O.eval_solution(uo, {to: TI_END, xo: xx}, reference_frame=True) - cole_hopf(TI_END, xx, EPS_I)) for xx in grid) if ok else 0.
check(ed < 1e-6 and eo < 1e-6 and do < 1e-6 and er > 1e-2,
      "... eval_solution at the physical x: DAESLV %.1e, OCFESLV %.1e, one against the other %.1e (as the reference coordinate %.1e)" % (ed, eo, do, er))
check(ok and refused(lambda: O.eval_solution(uo, {to: TI_END, xo: -0.2}), "outside the image"), "OCFESLV refuses a point outside the image, by name")
mg, mt = (O.march_grid(), O.march_trajectory()) if ok else ([], [])
check(len(mg) == 11 and len(mt) == 10 and mt[0]["t0"] == 0. and abs(mt[-1]["t1"] - TI_END) < 1e-15,
      "OCFESLV.march_grid, march_trajectory: the 10 windows of the march (not bound until 30 Nov 2026: a docstring ran over them)")

# ---- (K) reductions in space of reductions in t (1 Dec 2026), on the rod of (E): u(t,z) = 1 + p (1 - e^-t) at every
#      node, so I = int_0^T u dt = (1 + p) T - p (1 - e^-T) at every z.  None of the three set up on DAESLV before; on
#      OCFESLV the second gave 0 (monolithic).
print("(K) reductions in space of reductions in t: int (int u dt)^2 dz, (int u dt)(z = .3), p int u(.3) dt")
OpE = FFEval()
PK = 0.7; IK = (1. + PK) * TEND - PK * (1. - math.exp(-TEND)); dIK = TEND - (1. - math.exp(-TEND))
FK, dFK = [IK * IK, IK, PK * IK], [2. * IK * dIK, dIK, IK + PK * dIK]
def rod_k(cls):
    G = FFGraph()
    t, z, u, p = G.add_var("t"), G.add_var("z"), G.add_var("u"), G.add_var("p")
    S = cls(G)
    S.add_domain(t, FFDom(0., TEND, 2, FFDom.LGR, 3 if cls is DAESLV else 7))
    S.add_domain(z, FFDom(0., 1., 3, FFDom.LGL, 5))
    S.set_evolution_domain(t)
    S.add_state(u, [t, z], ref=1.)
    S.add_input(p, ref=1.)
    S.add_equation(OpP(u, t) - OpP(ALPHA * OpP(u, z), z) - p * ffexp(-t), [t, z], [TI, ZI], io)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.LB], ib)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.UB], ib)
    S.add_equation(u - 1.,    [t, z], [FFDom.LB, FFDom.ALL], ii)
    S.add_output(OpI(OpI(u, t) * OpI(u, t), z))
    S.add_output(OpE(OpI(u, t), z, 0.3))
    S.add_output(p * OpI(OpE(u, z, 0.3), t))
    S.options.INTERFACE.IMPOSITION = CollocationOptions.IC_STRONG
    if cls is DAESLV: S.options.INTERFACE.SAT_SIGMA0 = 10.
    else: S.options.SOLVE.MARCHING = False
    tight(S)
    return S, p
S, p = rod_k(DAESLV)
ok = S.setup() and S.nf() == 3
check(ok, "DAESLV: the three outputs set up (nf = 3)  (%s)" % (S.extract_error() or "ok"))
ok = ok and S.solve_fsens({p: PK}) == DAESLV.NORMAL
F, dF = (list(S.val_function()), list(S.val_function_gradient()[0])) if ok else ([0.] * 3, [0.] * 3)
ok = ok and S.solve_asens({p: PK}) == DAESLV.NORMAL
dA = list(S.val_function_gradient()[0]) if ok else [0.] * 3
print("  DAESLV  %.8e %.8e %.8e   d/dp fwd %.6e %.6e %.6e" % tuple(F + dF))
check(ok and max(rel(a, b) for a, b in zip(F, FK)) < 1e-8, "DAESLV: values = closed forms, to 1e-8")
check(ok and max(rel(a, b) for a, b in zip(dF, dFK)) < 1e-7 and max(rel(a, b) for a, b in zip(dA, dFK)) < 1e-6,
      "DAESLV: forward and adjoint gradients = closed forms, to 1e-7 and 1e-6")
O, po = rod_k(OCFESLV)
ok = O.setup() and O.solve({po: PK}) == OCFESLV.NORMAL
Fo = list(O.val_function()) if ok else [0.] * 3
print("  OCFESLV %.8e %.8e %.8e" % tuple(Fo))
check(ok and max(rel(a, b) for a, b in zip(Fo, FK)) < 1e-7, "OCFESLV (monolithic, time order 7): values = closed forms, to 1e-7")

# ---- (K, continued) a spatial part that reads more than its reductions (2 Dec 2026): a parameter and the state made of
#      an evaluation in space beside the integral -- setup threw "missing variable".  With U = u(T) = 1 + p (1 - e^-T):
#      (p int u dz + u(.3))(T) = U (p + 1).
def rod_k2():
    G = FFGraph()
    t, z, u, p = G.add_var("t"), G.add_var("z"), G.add_var("u"), G.add_var("p")
    S = DAESLV(G)
    S.add_domain(t, FFDom(0., TEND, 2, FFDom.LGR, 3))
    S.add_domain(z, FFDom(0., 1., 3, FFDom.LGL, 5))
    S.set_evolution_domain(t)
    S.add_state(u, [t, z], ref=1.)
    S.add_input(p, ref=1.)
    S.add_equation(OpP(u, t) - OpP(ALPHA * OpP(u, z), z) - p * ffexp(-t), [t, z], [TI, ZI], io)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.LB], ib)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.UB], ib)
    S.add_equation(u - 1.,    [t, z], [FFDom.LB, FFDom.ALL], ii)
    S.add_output(OpE(p * OpI(u, z) + OpE(u, z, 0.3), t, TEND))
    S.options.INTERFACE.IMPOSITION = CollocationOptions.IC_STRONG
    S.options.INTERFACE.SAT_SIGMA0 = 10.
    tight(S)
    return S, p
UK = 1. + PK * (1. - math.exp(-TEND))
try:
    S, p = rod_k2()
    ok = S.setup() and S.solve_fsens({p: PK}) == DAESLV.NORMAL
    Fk, dFk = (S.val_function()[0], S.val_function_gradient()[0][0]) if ok else (0., 0.)
except Exception as e:
    ok, Fk, dFk = False, 0., 0.
check(ok and rel(Fk, UK * (PK + 1.)) < 1e-8 and rel(dFk, (1. - math.exp(-TEND)) * (PK + 1.) + UK) < 1e-7,
      "DAESLV: (p int u dz + u(.3))(T) and its gradient = closed forms (%.8e, %.8e)" % (Fk, dFk))

# ---- (L) constants by name (2 Dec 2026): u_t = a u_zz + p e^-t, zero flux, u(0,z) = 1 + cos(pi z)/2, a a CONSTANT.
#      int u dz (T) = 1 + p (1 - e^-T) whatever a; int u^2 dz (T) = (1 + p (1 - e^-T))^2 + e^(-2 a pi^2 T)/8.  The method of
#      lines composed the DECLARED value into its rows as a number -- 0 where none was declared, silently -- refused a
#      value by name, and refused any constant beside an input over t.
print("(L) constants by name")
def rod_l(cls, aval, tvar=False):
    G = FFGraph()
    t, z, u, p, a, g = [G.add_var(n) for n in "tzupag"]
    S = cls(G)
    S.add_domain(t, FFDom(0., TEND, 8, FFDom.LGR, 3))
    S.add_domain(z, FFDom(0., 1., 2, FFDom.LGL, 6))
    S.set_evolution_domain(t)
    S.add_state(u, [t, z], ref=1.)
    S.add_input(p, ref=1.)
    if tvar: S.add_input(g, [t], ref=0., type=FFDom.LGL, n_node=1)
    S.set_constant([a], [aval] if aval is not None else [])
    S.add_equation(OpP(u, t) - a * OpP(u, {z: 2}) - p * ffexp(-t) - (0. * g if tvar else 0.), [t, z], [TI, ZI], io)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.LB], ib)
    S.add_equation(OpP(u, z), [t, z], [TI, FFDom.UB], ib)
    S.add_equation(u - 1. - 0.5 * ffcos(math.pi * z), [t, z], [FFDom.LB, FFDom.ALL], ii)
    S.add_output(OpI(u, z), [t], point=[TEND])
    S.add_output(OpI(u * u, z), [t], point=[TEND])
    S.options.INTERFACE.IMPOSITION = CollocationOptions.IC_STRONG
    if cls is OCFESLV: S.options.SOLVE.MARCHING = False
    tight(S)
    return S, p, a, g, G
PL = 0.7
def solve_l(cls, aval, by_name, tvar=False):
    """(int u, int u^2) at T, or the first line of the reason it failed"""
    try:
        S, p, a, g, G = rod_l(cls, aval, tvar)
        if not S.setup(): return "setup refused"
        vals = {p: [PL]}
        if tvar: vals[g] = [0.] * 8
        if by_name is not None: vals[a] = [by_name]
        st = S.solve(vals)
        return tuple(S.val_function()[:2]) if st == cls.NORMAL else "solve failed"
    except Exception as e:
        return str(e).splitlines()[0]
def exact_l(aval):
    U = 1. + PL * (1. - math.exp(-TEND))
    return U, U * U + math.exp(-2. * aval * math.pi**2 * TEND) / 8.
r01  = solve_l(DAESLV, None, .1)                 # no value declared, 0.1 by name
r01d = solve_l(DAESLV, .1, .1)                   # 0.1 declared, 0.1 by name
r02  = solve_l(DAESLV, None, .2)
r02d = solve_l(DAESLV, .1, .2)                   # 0.1 declared, 0.2 by name: the value by name
rnone = solve_l(DAESLV, .1, None)                # declared, not given
rtv  = solve_l(DAESLV, .1, .1, tvar=True)        # beside an input over t
o01  = solve_l(OCFESLV, None, .1)
print("  DAESLV  a = .1 by name %s; declared .1 and .1 by name %s" % (r01, r01d))
print("  DAESLV  a = .2 by name %s; declared .1 and .2 by name %s" % (r02, r02d))
print("  DAESLV  declared, not given: %s;  beside an input over t: %s" % (rnone, rtv))
print("  OCFESLV a = .1 by name %s" % (o01,))
num = lambda r: isinstance(r, tuple)
check(num(r01) and all(rel(x, y) < 2e-4 for x, y in zip(r01, exact_l(.1))), "a = .1 by name, none declared: the closed forms")
check(num(r02) and all(rel(x, y) < 2e-4 for x, y in zip(r02, exact_l(.2))), "a = .2 by name, none declared: the closed forms")
check(num(r01d) and num(r02d) and r01d == r01 and r02d == r02, "a declared value is overridden by the value by name")
check(not num(rnone) and "missing" in rnone and "a" in rnone, "a constant not given is refused at the solve, as on OCFESLV")
check(num(rtv) and num(r01) and all(rel(x, y) < 1e-8 for x, y in zip(rtv, r01)), "a constant beside an input over t: the same, to the integrator's tolerance")
check(num(o01) and num(r01) and all(rel(x, y) < 2e-4 for x, y in zip(o01, r01)), "DAESLV = OCFESLV on the same call, to its collocation in t")
# through FFDAESLV: p in map 1, the constant in map 2
try:
    S, p, a, g, G = rod_l(DAESLV, None)
    ok = S.setup()
    P, A = G.add_var("P"), G.add_var("A")
    Y = FFDAESLV()({p: [P]}, {a: [A]}, S)
    yv = G.eval(Y, [P, A], [PL, .2])
    rows, cols, dY = G.fdiff(Y, [P])
    dv = G.eval(dY, [P, A], [PL, .2])
    dJ = [v for r, c, v in zip(rows, cols, dv) if r == 0]
    yd = (yv[0], yv[1], dJ[0] if dJ else float("nan"))
except Exception as e:
    ok, yd = False, str(e).splitlines()[0]
print("  FFDAESLV at p = .7, a = .2: %s" % (yd,))
check(ok and num(r02) and isinstance(yd, tuple) and rel(yd[0], r02[0]) < 1e-9 and rel(yd[1], r02[1]) < 1e-9
      and rel(yd[2], 1. - math.exp(-TEND)) < 1e-6, "FFDAESLV with the constant in map 2: the solve's values, d int u dz/dp")

print("\ncheck_daeslv_mol: %d passed, %d failed -- %s" % (npass, nfail, "FAILURES" if nfail else "ALL PASS"))
sys.exit(1 if nfail else 0)
