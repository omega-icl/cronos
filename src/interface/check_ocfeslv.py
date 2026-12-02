# %% [markdown]
# # CRONOS Python bindings -- `OCFESLV` check
#
# Exercises `cronos.OCFESLV`: a PDE solved monolithic and marching against closed
# forms (the model of `MIXED_red`), the causality refusal, forward and adjoint
# sensitivities of an output with respect to a control, the input vectors
# (`set_input_values`, `sample_input`, `get_input_values`) and their guards, and the
# options. Run as a script, it exits with status 1 on any failure.

# %%
import math
import os
import sys

for d in reversed(os.environ.get("CRONOS_PYPATH", "").split(":")):
    if d and d not in sys.path:
        sys.path.insert(0, d)

import numpy as np
import pymcpp
from pymcpp import FFGraph, FFPartial, FFIntegral, FFEval
from cronos import FFDom, FFModel, OCFESLV

npass = nfail = 0


def check(cond, what):
    """Record and print one check."""
    global npass, nfail
    print("  %s  %s" % ("PASS" if cond else "FAIL", what))
    if cond:
        npass += 1
    else:
        nfail += 1


OpP, OpI, OpE = FFPartial(), FFIntegral(), FFEval()
Role = FFModel.EqnRole

# %% [markdown]
# ## A. Heat equation, monolithic and marching, against closed forms
#
# u_t = a u_zz on (0,1] x (0,1), u = 0 at z = 0 and z = 1, u(0,z) = sin(pi z):
# u = exp(-a pi^2 t) sin(pi z), a = 1/4. Outputs: u(1, 1/2) = exp(-a pi^2) and
# the double integral (2/pi)(1 - exp(-a pi^2)) / (a pi^2).

# %%
A = 0.25
E1 = math.exp(-A * math.pi**2)
II = 2. / math.pi * (1. - E1) / (A * math.pi**2)


def heat(marching):
    G = FFGraph()
    t, z, u = G.add_var("t"), G.add_var("z"), G.add_var("u(t,z)")
    S = OCFESLV(G)
    S.add_domain(t, FFDom([0., 0.4, 1.], FFDom.LGR, 8))
    S.add_domain(z, FFDom(0., 1., 4, FFDom.LGL, 7))
    S.set_evolution_domain(t)
    S.add_state(u, [t, z], ref=0.5)
    T_NO_LB, Z_INT = FFDom.ALL - FFDom.LB, FFDom.ALL - FFDom.LB - FFDom.UB
    S.add_equation(OpP(u, t) - A * OpP(u, {z: 2}), [t, z], [T_NO_LB, Z_INT], OCFESLV.EqnOptions(Role.INTERIOR))
    S.add_equation(u, [t, z], [T_NO_LB, FFDom.LB], OCFESLV.EqnOptions(Role.BOUNDARY))
    S.add_equation(u, [t, z], [T_NO_LB, FFDom.UB], OCFESLV.EqnOptions(Role.BOUNDARY))
    S.add_equation(u - pymcpp.sin(math.pi * z), [t, z], [FFDom.LB, FFDom.ALL], OCFESLV.EqnOptions(Role.INITIAL))
    S.add_output(OpE(u, {t: 1, z: 1}, {t: 1., z: .5}))
    S.add_output(OpI(u, {t: 1, z: 1}))
    S.options.SOLVE.MARCHING = marching
    S.options.SOLVE.RES_TOL = 1e-12
    S.options.DISPLAY_LEVEL = 0
    ok = S.setup()
    var, inp = S.init()
    rep = S.solve(var, inp)
    return S, ok, rep, var


for marching in (False, True):
    mode = "marching" if marching else "monolithic"
    S, ok, rep, var = heat(marching)
    f = S.val_functions()
    print("  %-10s %r  f = %s" % (mode, rep, f))
    check(ok and rep.converged and S.is_marching() == marching, "%s: setup, solve converged" % mode)
    check(abs(f[0] - E1) < 1e-6 and abs(f[1] - II) < 1e-6, "%s: u(1,1/2) and the double integral == closed forms (1e-6)" % mode)
check(isinstance(var, np.ndarray) and var.size == S.n_colloc_sta(), "init: var is a NumPy array of n_colloc_sta() entries")

# %% [markdown]
# ## B. The causality refusal
#
# The value of a STATE at a point of the evolution direction cannot feed an
# equation of the solve that produces it.

# %%
G = FFGraph()
t, x, s = G.add_var("t"), G.add_var("x(t)"), G.add_var("s")
B = OCFESLV(G)
B.add_domain(t, FFDom(0., 1., 2, FFDom.LGR, 4))
B.set_evolution_domain(t)
B.add_state(x, [t], ref=1.)
B.add_state(s, [], ref=.5)
B.add_equation(OpP(x, t) + .7 * x, [t], [FFDom.ALL - FFDom.LB], OCFESLV.EqnOptions(Role.INTERIOR))
B.add_equation(x - 1., [t], [FFDom.LB], OCFESLV.EqnOptions(Role.INITIAL))
B.add_equation(s - OpE(x, t, 1.), [], [], OCFESLV.EqnOptions(Role.INTERIOR))
B.add_output(s)
B.options.DISPLAY_LEVEL = 0
check(not B.setup(), "setup() refuses a state evaluation inside an equation  (%s)" % B.setup_status)

# %% [markdown]
# ## C. Sensitivities of an output with respect to a control
#
# x' = -p x, x(0) = 1, output x(1) = exp(-p); p a scalar control:
# dx(1)/dp = -exp(-p), by forward and adjoint sensitivity analysis.

# %%
G = FFGraph()
t, x, p = G.add_var("t"), G.add_var("x(t)"), G.add_var("p")
C = OCFESLV(G)
C.add_domain(t, FFDom(0., 1., 4, FFDom.LGR, 6))
C.set_evolution_domain(t)
C.add_state(x, [t], ref=1.)
C.add_input(p, ref=0.7)
C.add_equation(OpP(x, t) + p * x, [t], [FFDom.ALL - FFDom.LB], OCFESLV.EqnOptions(Role.INTERIOR))
C.add_equation(x - 1., [t], [FFDom.LB], OCFESLV.EqnOptions(Role.INITIAL))
C.add_output(OpE(x, t, 1.))
C.register_control(p)
C.options.SOLVE.RES_TOL = 1e-12
C.options.DISPLAY_LEVEL = 0
check(C.setup(), "setup() with a control")
var, inp = C.init()
C.set_input_values(p, [0.7], inp)
check(C.get_input_values(p, inp) == [0.7] and C.encode_controls(inp) == [0.7], "set / get_input_values, encode_controls")
for name, solve in (("forward", C.solve_fsens), ("adjoint", C.solve_asens)):
    v = var.copy()
    ok = solve(v, inp)
    J = C.sens_jacobian()
    print("  %s: sens_jacobian %s = %s" % (name, J.shape, J.ravel()))
    check(ok and J.shape == (1, 1) and abs(J[0, 0] + math.exp(-0.7)) < 1e-8, "%s: dx(1)/dp == -exp(-0.7) (1e-8)" % name)

# %% [markdown]
# ## D. Inputs: functions of the coordinates, the array guards, and the by-name solve

# %%
G = FFGraph()
t, x, w = G.add_var("t"), G.add_var("x(t)"), G.add_var("w(t)")
D = OCFESLV(G)
D.add_domain(t, FFDom(0., 1., 4, FFDom.LGR, 3))
D.set_evolution_domain(t)
D.add_state(x, [t], ref=0.)
D.add_input(w, [t], ref=0.)
D.add_equation(OpP(x, t) - w, [t], [FFDom.ALL - FFDom.LB], OCFESLV.EqnOptions(Role.INTERIOR))
D.add_equation(x, [t], [FFDom.LB], OCFESLV.EqnOptions(Role.INITIAL))
D.add_output(OpE(x, t, 1.))
D.options.DISPLAY_LEVEL = 0
D.setup()
var, inp = D.init()
D.sample_input(w, lambda c: 2. * c[t], inp)          # w(t) = 2t  ->  x(1) = 1
rep = D.solve(var, inp)
check(rep.converged and abs(D.val_functions()[0] - 1.) < 1e-10, "sample_input w = 2t: x(1) == 1")
offsets = np.array(D.node_colloc(w)).ravel()          # node offsets within an element (the first one)
t_nodes = np.array([e * 0.25 + o for e in range(4) for o in offsets])   # element-major, node-inner
check(np.allclose(D.get_input_values(w, inp), 2. * t_nodes), "get_input_values == 2 t at the input's collocation nodes")
for what, call, err in [
        ("var of the wrong size", lambda: D.solve(np.zeros(D.n_colloc_sta() + 1), inp), ValueError),
        ("var of dtype int", lambda: D.solve(np.zeros(D.n_colloc_sta(), dtype=int), inp), TypeError),
        ("var as a list", lambda: D.solve([0.] * D.n_colloc_sta(), inp), TypeError),
        ("non-contiguous var", lambda: D.solve(np.zeros(2 * D.n_colloc_sta())[::2], inp), ValueError)]:
    try:
        call()
        check(False, "%s refused" % what)
    except err:
        check(True, "%s refused (%s)" % (what, err.__name__))

# by name, as ODESLV and DAESLV: a number, a list over input_dofs / input_coordinates, or a callable
# of the coordinates -- the same function sample_input took above
check(D.solve({w: lambda coord: 2. * coord[t]}) == OCFESLV.NORMAL and abs(D.val_function()[0] - 1.) < 1e-10,
      "solve by name {w: f(coord)}: x(1) == 1, as sample_input")
check(np.array_equal(np.array(D.val_state()), var), "by name == in place, bit for bit (the solution)")
check(D.last_report().converged, "last_report: the SolveReport of the by-name solve")
f_call = list(D.val_function())
D.solve({w: [2. * c[t] for c in D.input_coordinates(w)]})
check(list(D.val_function()) == f_call, "a list over input_coordinates == the callable")
# sensitivities BY NAME (phase 7), the surface DAESLV and ODESLV have: x(1) = int_0^1 w dt is linear in w, so
# dx(1)/dw_k is the integral of DOF k's basis function -- the rows sum to 1 -- and a central difference is exact
vals = [2. * c[t] for c in D.input_coordinates(w)]
check(D.solve_fsens({w: vals}) == OCFESLV.NORMAL, "solve_fsens by name {w: [values by DOF]}")
G = D.val_function_gradient()
check(len(G) == len(D.input_dofs(w)) and all(len(r) == 1 for r in G), "one gradient row per declared DOF of w, one column per output")
check(abs(sum(r[0] for r in G) - 1.) < 1e-10, "the rows sum to 1 (d int w dt / dw_k = the basis integrals)")
check(D.solve_asens({w: vals}) == OCFESLV.NORMAL, "solve_asens by name")
Ga = D.val_function_gradient()
check(max(abs(a[0] - b[0]) for a, b in zip(G, Ga)) < 1e-10, "adjoint = forward, to 1e-10")
k, h = len(vals) // 2, 1e-4
vp = list(vals); vp[k] += h; D.solve({w: vp}); fp = D.val_function()[0]
vm = list(vals); vm[k] -= h; D.solve({w: vm}); fm = D.val_function()[0]
check(abs((fp - fm) / (2 * h) - G[k][0]) < 1e-8, "a row = the central difference on its DOF, to 1e-8")
for what, inputs, must in [
        ("a missing input", {}, "missing: w(t)"),
        ("a wrong count", {w: [1., 2.]}, "w(t) has "),
        ("a DofIndex-style callable", {w: lambda dof: float(dof.element[t])}, "input_dofs(w(t))")]:
    try:
        D.solve(inputs)
        check(False, "%s refused" % what)
    except ValueError as e:
        check(must in str(e), "%s refused, naming it" % what)

# %% [markdown]
# ## E. Options and equation options

# %%
o = OCFESLV.Options()
print("  SOLVE.MARCHING", o.SOLVE.MARCHING, "| SOLVE.RES_TOL", o.SOLVE.RES_TOL, "| REDUCE.ORDER", o.REDUCE.ORDER)
check(isinstance(o, FFModel.Options), "OCFESLV.Options extends FFModel.Options")
eo = OCFESLV.EqnOptions(Role.INTERFACE)
check(isinstance(eo, FFModel.EqnOptions) and not eo.participate_in_classification,
      "OCFESLV.EqnOptions extends FFModel.EqnOptions; an INTERFACE row never enters classification")

# %% [markdown]
# ## add_output index and blk_fct

# %%
_FA = FFGraph(); _t7, _z7, _u7 = _FA.add_var("t"), _FA.add_var("z"), _FA.add_var("u")
_S7 = OCFESLV(_FA)
_S7.add_domain(_t7, FFDom(0., 1., 2, FFDom.LGR, 3)); _S7.add_domain(_z7, FFDom(0., 1., 2, FFDom.LGL, 4)); _S7.set_evolution_domain(_t7)
_S7.add_state(_u7, [_t7, _z7], ref=0.)
_NLB = FFDom.ALL - FFDom.LB; _INN = FFDom.ALL - FFDom.LB - FFDom.UB; _P = FFPartial(); _R = OCFESLV.EqnRole
_S7.add_equation(_P(_u7, _t7) - 0.1 * _P(_u7, {_z7: 2}), [_t7, _z7], [_NLB, _INN], OCFESLV.EqnOptions(_R.INTERIOR))
_S7.add_equation(_u7, [_t7, _z7], [_NLB, FFDom.LB], OCFESLV.EqnOptions(_R.BOUNDARY))
_S7.add_equation(_u7 - 1., [_t7, _z7], [_NLB, FFDom.UB], OCFESLV.EqnOptions(_R.BOUNDARY))
_S7.add_equation(_u7, [_t7, _z7], [FFDom.LB, FFDom.ALL], OCFESLV.EqnOptions(_R.INITIAL))
_j0 = _S7.add_output(_u7, [_t7, _z7], point=[1., .5])
_j1 = _S7.add_output(_u7, [_z7], masks=[FFDom.ALL], at={_t7: 1.})
_j2 = _S7.add_output(_u7, [_t7, _z7], point=[.5, .5])
_S7.options.DISPLAY_LEVEL = 0
check((_j0, _j1, _j2) == (0, 1, 2), "add_output returns the index: 0, 1, 2 (%s)" % str((_j0, _j1, _j2)))
check(_S7.setup(), "the model with two point outputs and a profile sets up")
_bb = [_S7.blk_fct(k) for k in (_j0, _j1, _j2)]
check(_bb[0] == (0, 1) and _bb[1][0] == 1 and _bb[1][1] > 1 and _bb[2] == (1 + _bb[1][1], 1),
      "blk_fct(index): the point outputs take one value, the profile its nodes, consecutively (%s)" % str(_bb))

# %% [markdown]
# ## AUTO.HYP_CLOSURE off: an open outflow face is refused (2026-10-07)
#
# Scalar advection u_t + a u_z = 0 (a = 1), exact u = (z - a t)^2: inflow condition at z = 0, outflow at z = 1.  With the
# automatic closure on, the outflow face is closed and the solution exact; with it off and the face left open, the
# system would be under-determined -- setup() refuses (status HYP_CLOSURE_MISSING) instead of solving it silently wrong.

# %%
def advection(hyp_closure):
    G = FFGraph(); t, z, u, a = G.add_var("t"), G.add_var("z"), G.add_var("u"), G.add_var("a")
    P, E, R = FFPartial(), FFEval(), OCFESLV.EqnRole
    NLB, INN = FFDom.ALL - FFDom.LB, FFDom.ALL - FFDom.LB - FFDom.UB
    S = OCFESLV(G)
    S.add_domain(t, FFDom(0., .25, 2, FFDom.LGR, 3)); S.add_domain(z, FFDom(0., 1., 4, FFDom.LGL, 4))
    S.set_evolution_domain(t)
    S.add_state(u, [t, z], ref=0.); S.add_input(a, ref=1.)
    S.add_equation(P(u, t) + a * P(u, z), [t, z], [NLB, INN], OCFESLV.EqnOptions(R.INTERIOR))
    S.add_equation(u - z * z, [t, z], [FFDom.LB, FFDom.ALL], OCFESLV.EqnOptions(R.INITIAL))
    S.add_equation(u - a * a * t * t, [t, z], [NLB, FFDom.LB], OCFESLV.EqnOptions(R.BOUNDARY))   # inflow at z = 0
    S.add_output(E(u, {t: 1, z: 1}, {t: .25, z: .5}))
    S.options.AUTO.HYP_CLOSURE = hyp_closure
    S.options.SOLVE.MARCHING = False; S.options.DISPLAY_LEVEL = 0
    return S

_H1 = advection(True)
_ok1 = _H1.setup()
_v1 = float("nan")
if _ok1:
    _var, _inp = _H1.init(); _rep = _H1.solve(_var, _inp); _v1 = _H1.val_functions()[0]
check(_ok1 and abs(_v1 - .25 ** 2) < 1e-8,
      "AUTO.HYP_CLOSURE on: the outflow face is closed, u(.25,.5) exact (|err| = %.1e)" % abs(_v1 - .25 ** 2))
_H0 = advection(False)
_ok0 = _H0.setup()
check(not _ok0 and _H0.setup_status.name == "HYP_CLOSURE_MISSING",
      "AUTO.HYP_CLOSURE off, outflow face open: setup() refuses (%s)" % _H0.setup_status)

# %% [markdown]
# ### Backends requested explicitly
# `SOLVE_SPQR`, `DET_SPQR` and `DET_EIGEN` exist in every build (2026-10-09).  Requested in a build without that
# backend, setup() refuses with `BACKEND_UNAVAILABLE` -- it used to be a compile error (SOLVE_SPQR) or a silently
# skipped check (DET_*).  In a build with it, the same model sets up as usual.

# %%
import cronos as _cr
_be = _cr.build_info()["backends"]
check(hasattr(OCFESLV.Options, "SOLVE_SPQR") and hasattr(OCFESLV.Options, "DET_SPQR")
      and hasattr(OCFESLV.Options, "DET_EIGEN"), "SOLVE_SPQR, DET_SPQR, DET_EIGEN exist in every build")
for _what, _field, _value, _have in (
        ("SOLVE.FACTORIZATION = SOLVE_SPQR", "SOLVE", OCFESLV.Options.SOLVE_SPQR, _be["SPQR"]),
        ("DETERMINACY.BACKEND = DET_SPQR", "DETERMINACY", OCFESLV.Options.DET_SPQR, _be["SPQR"]),
        ("DETERMINACY.BACKEND = DET_EIGEN", "DETERMINACY", OCFESLV.Options.DET_EIGEN, _be["Eigen"])):
    _B = advection(True)
    if _field == "SOLVE": _B.options.SOLVE.FACTORIZATION = _value
    else:                 _B.options.DETERMINACY.BACKEND = _value
    _okb = _B.setup()
    if _have:
        check(_okb and _B.setup_status.name == "OK", "%s, backend built in: setup() succeeds (%s)" % (_what, _B.setup_status))
    else:
        check(not _okb and _B.setup_status.name == "BACKEND_UNAVAILABLE",
              "%s, backend NOT built in: setup() refuses (%s)" % (_what, _B.setup_status))

# %% [markdown]
# ## eval_solution: states and inputs, both solve modes, and the side at an element boundary
#
# `eval_colloc` is deliberately NOT bound: after a solve `eval_solution` is the entry point, and
# under marching the point itself selects the window (`OUTPUT.MARCH_STORE`), so the whole field is
# readable rather than only the last window.

# %%
def heatw(marching):
    """A diffusion model with a distributed input, solved monolithically or by marching."""
    G = FFGraph()
    t, z, u, w = G.add_var("t"), G.add_var("z"), G.add_var("u(t,z)"), G.add_var("w(t)")
    S = OCFESLV(G)
    S.add_domain(t, FFDom(0., 0.4, 2, FFDom.LGR, 4))
    S.add_domain(z, FFDom(0., 1., 4, FFDom.LGL, 5))
    S.set_evolution_domain(t)
    S.add_state(u, [t, z], ref=0.5)
    S.add_input(w, [t], ref=1.25)
    T_NO_LB, Z_INT = FFDom.ALL - FFDom.LB, FFDom.ALL - FFDom.LB - FFDom.UB
    S.add_equation(OpP(u, t) - 0.05 * w * OpP(u, {z: 2}), [t, z], [T_NO_LB, Z_INT], OCFESLV.EqnOptions(Role.INTERIOR))
    S.add_equation(u, [t, z], [T_NO_LB, FFDom.LB], OCFESLV.EqnOptions(Role.BOUNDARY))
    S.add_equation(u, [t, z], [T_NO_LB, FFDom.UB], OCFESLV.EqnOptions(Role.BOUNDARY))
    S.add_equation(u - pymcpp.sin(math.pi * z), [t, z], [FFDom.LB, FFDom.ALL], OCFESLV.EqnOptions(Role.INITIAL))
    S.options.DISPLAY_LEVEL = 0
    S.options.SOLVE.MARCHING = marching
    S.setup()
    var, inp = S.init()
    S.solve(var, inp)
    return S, t, z, u, w


Sm, t_, z_, u_, w_ = heatw(False)
Sr, _, _, _, _ = heatw(True)
early, late = {t_: 0.1, z_: 0.5}, {t_: 0.35, z_: 0.5}
check(abs(Sm.eval_solution(u_, early) - Sr.eval_solution(u_, early)) < 1e-6
      and abs(Sm.eval_solution(u_, late) - Sr.eval_solution(u_, late)) < 1e-6,
      "eval_solution: a state agrees between the monolithic and marching solves, in BOTH windows")
check(abs(Sr.eval_solution(w_, {t_: 0.1}) - 1.25) < 1e-12 and abs(Sr.eval_solution(w_, {t_: 0.35}) - 1.25) < 1e-12,
      "eval_solution: an INPUT is readable too, in either window")

# the side at an element boundary: a real jump under IC_WEAK, none under the exact modes
def sides(imposition):
    """Evaluate at z = 0.25, an element boundary, from each side; returns (default, plus, minus)."""
    G = FFGraph()
    t, z, u = G.add_var("t"), G.add_var("z"), G.add_var("u(t,z)")
    S = OCFESLV(G)
    S.add_domain(t, FFDom(0., 0.4, 2, FFDom.LGR, 4))
    S.add_domain(z, FFDom(0., 1., 4, FFDom.LGL, 5))
    S.set_evolution_domain(t)
    S.add_state(u, [t, z], ref=0.5)
    T_NO_LB, Z_INT = FFDom.ALL - FFDom.LB, FFDom.ALL - FFDom.LB - FFDom.UB
    S.add_equation(OpP(u, t) - 0.05 * OpP(u, {z: 2}), [t, z], [T_NO_LB, Z_INT], OCFESLV.EqnOptions(Role.INTERIOR))
    S.add_equation(u, [t, z], [T_NO_LB, FFDom.LB], OCFESLV.EqnOptions(Role.BOUNDARY))
    S.add_equation(u, [t, z], [T_NO_LB, FFDom.UB], OCFESLV.EqnOptions(Role.BOUNDARY))
    S.add_equation(u - pymcpp.sin(math.pi * z), [t, z], [FFDom.LB, FFDom.ALL], OCFESLV.EqnOptions(Role.INITIAL))
    S.options.DISPLAY_LEVEL = 0
    S.options.INTERFACE.IMPOSITION = imposition
    S.setup()
    var, inp = S.init()
    S.solve(var, inp)
    pt = {t: 0.3, z: 0.25}
    return (S.eval_solution(u, pt), S.eval_solution(u, pt, side={z: FFDom.PLUS}),
            S.eval_solution(u, pt, side={z: FFDom.MINUS}))


d_w, p_w, m_w = sides(OCFESLV.Options.IC_WEAK)
d_s, p_s, m_s = sides(OCFESLV.Options.IC_STRONG)
check(abs(p_w - m_w) > 1e-8, "eval_solution(side): the two traces differ under IC_WEAK (%.1e)" % abs(p_w - m_w))
check(abs(p_s - m_s) < 1e-10, "eval_solution(side): the traces agree under IC_STRONG (%.1e)" % abs(p_s - m_s))
check(abs(d_w - p_w) < 1e-14, "eval_solution(side): the default side is unchanged by the new argument")
check(abs(p_w - p_s) < 1e-4, "eval_solution(side): weak and strong agree to the discretisation error (%.1e)" % abs(p_w - p_s))

# %% [markdown]
# ## Homotopy / continuation
#
# `add_homotopy` and `continuation_report` were unreachable from Python in v5.0.0 while their
# options were bound and documented, so the gap was invisible from the options alone.  These
# checks cover both overloads, the documented waypoint idiom on top of the map form, the report,
# the per-stage cap, the reset and the error paths.

# %%
def homotopy(form):
    """A heat model whose diffusivity is scaled by a homotopy input, driven by `form`."""
    G = FFGraph()
    t, z, u, lam = G.add_var("t"), G.add_var("z"), G.add_var("u(t,z)"), G.add_var("lam")
    S = OCFESLV(G)
    S.add_domain(t, FFDom(0., 1., 2, FFDom.LGR, 6))
    S.add_domain(z, FFDom(0., 1., 4, FFDom.LGL, 7))
    S.set_evolution_domain(t)
    S.add_state(u, [t, z], ref=0.5)
    T_NO_LB, Z_INT = FFDom.ALL - FFDom.LB, FFDom.ALL - FFDom.LB - FFDom.UB
    S.add_equation(OpP(u, t) - A * lam * OpP(u, {z: 2}), [t, z], [T_NO_LB, Z_INT], OCFESLV.EqnOptions(Role.INTERIOR))
    S.add_equation(u, [t, z], [T_NO_LB, FFDom.LB], OCFESLV.EqnOptions(Role.BOUNDARY))
    S.add_equation(u, [t, z], [T_NO_LB, FFDom.UB], OCFESLV.EqnOptions(Role.BOUNDARY))
    S.add_equation(u - pymcpp.sin(math.pi * z), [t, z], [FFDom.LB, FFDom.ALL], OCFESLV.EqnOptions(Role.INITIAL))
    S.add_output(OpE(u, {t: 1, z: 1}, {t: 1., z: .5}))
    S.options.SOLVE.RES_TOL = 1e-12
    S.options.DISPLAY_LEVEL = 0
    S.add_input(lam, [], ref=1.0)
    ok = S.setup()
    form(S, lam)                       # the overload under test, AFTER setup()
    S.options.HOMOTOPY.ENABLE = True
    var, inp = S.init()
    rep = S.solve(var, inp)
    return S, ok, rep, S.val_functions()[0]


S, ok, rep, f_ramp = homotopy(lambda S, lam: S.add_homotopy(lam, 0.1, 1.0))
cr = S.continuation_report()
check(ok and rep.converged, "homotopy: setup, solve converged under continuation")
check(cr.converged and cr.failed_stage == -1 and cr.solves >= 1 and cr.iterations >= 1,
      "continuation_report: converged, no failed stage, solves/iterations counted")
check(len(cr.stage) == 1 and cr.stage[0].stage == 0 and cr.stage[0].nparam == 1
      and cr.stage[0].converged and abs(cr.stage[0].s_reached - 1.) < 1e-12,
      "continuation_report: one stage, one parameter, s reached 1")

_, _, _, f_map = homotopy(lambda S, lam: S.add_homotopy(lam, lambda s: 0.1 + 0.9 * s))
check(abs(f_map - f_ramp) < 1e-10, "add_homotopy(map): the same ramp as a callable  (1e-10)")


def waypoints(v):
    """The documented idiom: a list of values interpolated in the map, v[i] at s = i/(n-1)."""
    return lambda s: float(np.interp(s, np.linspace(0., 1., len(v)), v))


_, _, _, f_vec = homotopy(lambda S, lam: S.add_homotopy(lam, waypoints([0.1, 1.0])))
check(abs(f_vec - f_ramp) < 1e-10, "waypoint idiom: [a, b] interpolated gives the ramp's solution  (1e-10)")

_, _, _, f_way = homotopy(lambda S, lam: S.add_homotopy(lam, waypoints([0.1, 0.4, 1.0])))
check(abs(f_way - f_ramp) < 1e-8, "waypoint idiom: a bent path reaches the same solution  (1e-8)")


def staged(S, lam):
    S.add_homotopy(lam, 0.1, 1.0, stage=0)
    S.set_homotopy_cap(0, 0.25)


S2, _, rep2, _ = homotopy(staged)
cr2 = S2.continuation_report()
check(rep2.converged and cr2.solves >= 4,
      "set_homotopy_cap: a 0.25 cap takes at least four steps (%d)" % cr2.solves)
S2.reset_homotopy()
check(S2.continuation_report() is not None, "reset_homotopy: accepted after a run")

G3 = FFGraph()
t3, u3, q3 = G3.add_var("t"), G3.add_var("u(t)"), G3.add_var("q")
S3 = OCFESLV(G3)
S3.add_domain(t3, FFDom(0., 1., 1, FFDom.LGR, 4))
S3.set_evolution_domain(t3)
S3.add_state(u3, [t3], ref=1.)
S3.add_equation(OpP(u3, t3) + u3, [t3], [FFDom.ALL - FFDom.LB], OCFESLV.EqnOptions(Role.INTERIOR))
S3.add_equation(u3 - 1., [t3], [FFDom.LB], OCFESLV.EqnOptions(Role.INITIAL))
S3.options.DISPLAY_LEVEL = 0
S3.setup()
for what, call, err in [
        ("add_homotopy on a variable that is not an input", lambda: S3.add_homotopy(q3, 0., 1.), ValueError),
        ("add_homotopy(map) on a state", lambda: S3.add_homotopy(u3, lambda s: s), ValueError)]:
    try:
        call()
        check(False, "%s refused" % what)
    except err:
        check(True, "%s refused (%s)" % (what, err.__name__))

# %% [markdown]
# ## Sums and functions of integrals in an output
#
# An output is assembled element by element and summed: exact for a sum of integrals of one kind. Anything else is
# either lifted into a hidden state (what is in-solve; the integral over t and space as the integral over t of that
# state) or composed over its integrals (what exists after the solve only). `x = z t` on 3 x 2 elements: with
# `B = int int x = 1/4`, `K = int x(., .3) dt = .15`, `C = int (int x dt)^2 dz = 1/12`.

# %%
def sums(outs, marching):
    G9 = FFGraph(); t9, z9, x9 = G9.add_var("t"), G9.add_var("z"), G9.add_var("x")
    S9 = OCFESLV(G9); S9.set_evolution_domain(t9)
    S9.add_domain(t9, FFDom(0., 1., 3, FFDom.LGR, 4)); S9.add_domain(z9, FFDom(0., 1., 2, FFDom.LGL, 3))
    S9.add_state(x9, [t9, z9])
    S9.add_equation(OpP(x9, t9) - z9, [t9, z9], [FFDom.ALL - FFDom.LB, FFDom.ALL], OCFESLV.EqnOptions(Role.INTERIOR))
    S9.add_equation(x9, [t9, z9], [FFDom.LB, FFDom.ALL], OCFESLV.EqnOptions(Role.INITIAL))
    B9 = OpI(OpI(x9, t9), z9); K9 = OpI(OpE(x9, z9, .3), t9); C9 = OpI(pymcpp.sqr(OpI(x9, t9)), z9)
    for o in outs(B9, K9, C9, x9, t9, z9): S9.add_output(o)
    S9.options.SOLVE.MARCHING = marching; S9.options.DISPLAY_LEVEL = 0
    try:
        if not S9.setup(): return None
        v9, i9 = S9.init()
        return list(S9.val_functions()) if S9.solve(v9, i9).converged else None
    except Exception:
        return None

def close(got, want):
    return got is not None and len(got) == len(want) and max(abs(a - b) for a, b in zip(got, want)) < 1e-9

lifted = lambda B, K, C, x, t, z: [pymcpp.sqr(B), 2. * B + 1., B * K, OpE(2. * OpI(x, z) + 1., t, 1.)]
composed = lambda B, K, C, x, t, z: [C + K, pymcpp.exp(C), C / B]
for marching in (False, True):
    how = "marching" if marching else "monolithic"
    check(close(sums(lifted, marching), [1. / 16., 1.5, .0375, 2.]),
          "%s: B^2, 2 B + 1, B K, (2 int x dz + 1)(t = 1) = 1/16, 3/2, .0375, 2" % how)
    check(close(sums(composed, marching), [1. / 12. + .15, math.exp(1. / 12.), 1. / 3.]),
          "%s: C + K, exp(C), C / B = 1/12 + .15, e^(1/12), 1/3" % how)

# %% [markdown]
# ## Summary

# %%
print("\ncheck_ocfeslv: %d passed, %d failed -- %s" % (npass, nfail, "FAILURES" if nfail else "ALL PASS"))
if __name__ == "__main__" and "ipykernel" not in sys.modules and nfail:
    sys.exit(1)
