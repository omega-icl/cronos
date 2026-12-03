#!/usr/bin/env python
# coding: utf-8

# # Burgers' Equation on a Moving Mesh
# 
# Burgers' equation steepens a smooth initial profile into a front whose width shrinks with the
# viscosity $\varepsilon$:
# $$\begin{align*}
#   \frac{\partial u}{\partial t} + u\,\frac{\partial u}{\partial x} &= \varepsilon\,\frac{\partial^2 u}{\partial x^2}, && (t,x) \in (0,0.5]\times(0,1) \\
#   u(t,0) = u(t,1) &= 0, && t \in (0,0.5] \\
#   u(0,x) &= \sin(2\pi x) + \tfrac12 \sin(\pi x), && x \in [0,1]
# \end{align*}$$
# On a **fixed** mesh of 10 elements the front soon becomes narrower than an element, and the error grows.
# A **moving** mesh keeps the same 10 elements but moves their boundaries towards the front as it forms.
# 
# This notebook solves the same model both ways by the method of lines on `DAESLV`, and compares them.
# (The C++ driver `test/DAESLV/DAESLV_molburger_mesh` declares the same model.)

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
from pymcpp import FFGraph, FFPartial, sin
from cronos import FFDom, FFModel, DAESLV, CollocationOptions


# ## The model, and the one call that moves the mesh
# 
# The model is declared **as on a fixed mesh**: one state $u(t,x)$, the PDE, the initial and the boundary
# conditions, with 10 elements of 8 Gauss-Lobatto nodes in $x$. The viscosity is a symbol, `eps`, declared a
# **constant** of the model with its value. The time domain has 50 elements of
# 0.01: the integrator steps on its own, and the ends of the elements are where the solution is recorded.
# 
# For the moving mesh there is one more call, `set_moving_mesh`. At `setup()` the library then writes what
# moves the mesh:
# 
# * the interior element boundaries $s_1,\dots,s_{N-1}$ become states, started at the declared ones; the nodes
#   move with them (the map from the declared mesh is affine in each element), and the model is rewritten
#   in the moving coordinate;
# * a **monitor** -- here the arc length $\sqrt{1 + u_x^2}$ of the state named in `STATES` -- is averaged over each
#   element, and smoothed over neighbouring elements by `SIGMA`;
# * each boundary relaxes, over the time `TAU`, towards the mesh on which every element holds the same
#   integral of the monitor (MMPDE5): elements shrink where $u$ is steep.
# 
# Both runs use the Galerkin closure at the element boundaries (`CLOSURE_GALERKIN`), which keeps the
# moving mesh accurate as the front sharpens.

# In[2]:


TF, NT = 0.5, 50                    # the horizon, and the output times: the ends of the NT elements in t

def burger(eps, N=10, moving=False, at_rest=False):
    """Burgers' equation by the method of lines, on N elements of 8 nodes: returns the solver, and t, x and u.
    at_rest: the moving mesh starts at rest for the initial profile, instead of on the declared elements"""
    G = FFGraph()
    t, x, u, Eps = G.add_var("t"), G.add_var("x"), G.add_var("u"), G.add_var("eps")
    S = DAESLV(G)
    S.add_domain(t, FFDom(0., TF, NT, FFDom.LGR, 2))
    S.add_domain(x, FFDom(0., 1., N, FFDom.LGL, 8))
    S.set_evolution_domain(t)
    S.set_constant([Eps], [eps])    # the viscosity: a constant of the model, with its value
    S.add_state(u, [t, x])

    OpP = FFPartial()
    ALL, LB, UB, Role = FFDom.ALL, FFDom.LB, FFDom.UB, FFModel.EqnRole
    S.add_equation(OpP(u, t) + u*OpP(u, x) - Eps*OpP(u, {x: 2}), [t, x], [ALL-LB, ALL-LB-UB], Role.INTERIOR)
    S.add_equation(u - (sin(2*np.pi*x) + 0.5*sin(np.pi*x)),      [t, x], [LB, ALL],           Role.INITIAL)
    S.add_equation(u,                                            [t, x], [ALL-LB, LB],        Role.BOUNDARY)
    S.add_equation(u,                                            [t, x], [ALL-LB, UB],        Role.BOUNDARY)
    S.update_ref(u, lambda c: np.sin(2*np.pi*c[x]) + 0.5*np.sin(np.pi*c[x]))

    if moving:                      # the one call
        mm = FFModel.MovingMesh()
        mm.TAU, mm.SIGMA, mm.STATES = 2., 1., [u]
        if at_rest:
            mm.INITIAL = FFModel.MovingMesh.EQUIDISTRIBUTED
        S.set_moving_mesh(x, mm)

    S.options.INTERFACE.IMPOSITION = CollocationOptions.IC_STRONG
    S.options.INTERFACE.CLOSURE    = CollocationOptions.CLOSURE_GALERKIN
    S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = 1e-8
    S.options.SOLVE.NMAX = 20000
    S.options.SOLVE.VERBOSE = 0
    S.options.DISPLAY_LEVEL = 0

    S.setup()
    status = S.solve({Eps: [eps]})  # the constant by name, as every input
    print("%s mesh, eps = %g, %d elements, %d unknowns: %s" % ("moving" if moving else "fixed", eps, N, S.nx(), status))
    return S, t, x, u


# In[3]:


eps = 1e-2
Sf, t,  x,  u  = burger(eps)
Sm, tm, xm, um = burger(eps, moving=True)


# ## Reading the results
# 
# `S.eval_solution(u, {t: tk, x: xv})` is the value of $u$ at the time `tk` and the place `xv`. The time is a stage
# time, which `S.val_time()` lists: here the ends of the 50 elements in $t$. The place is the physical $x$, on
# the fixed mesh and on the moving one alike: $u$ is interpolated within the element that holds `xv` at that time.
# 
# Two more calls say where the mesh is:
# 
# * `S.moving_mesh(x)` lists the element boundaries, lowest first: a number where a boundary is fixed (the two
#   ends), its state where it moves, and `S.eval_solution(s, {t: tk})` is where a moving boundary `s` is at `tk`.
#   On a fixed mesh the list is empty.
# * `S.semidiscrete_nodes(u)` lists the nodes of $u$ as pairs `(column, coordinates)`: the node's column in
#   `val_state()`, and where the node was **declared**, `coordinates[x]`. On the moving mesh a node keeps its
#   declared coordinate as a label while it moves: `S.eval_coordinate_map(x, {t: tk, x: z})` is where the node
#   declared at `z` is at `tk`, and `S.eval_solution(u, {t: tk, x: z}, reference_frame=True)` is $u$ at that node --
#   `reference_frame=True` says that `z` is the declared coordinate, not the place.

# In[4]:


def profile(S, t, x, u, tk, xs):
    """u at the time tk, at the places xs"""
    return np.array([S.eval_solution(u, {t: tk, x: xv}) for xv in xs])

def nodes(S, t, x, u, tk):
    """Where the nodes of u are at the time tk, and u there"""
    declared = [coordinates[x] for _, coordinates in S.semidiscrete_nodes(u)]          # where each node was declared
    xk = [S.eval_coordinate_map(x, {t: tk, x: z}) for z in declared]                    # where it is at tk
    uk = [S.eval_solution(u, {t: tk, x: z}, reference_frame=True) for z in declared]    # u at the node
    return np.array(xk), np.array(uk)

def boundaries(S, t, x, tk):
    """The element boundaries at the time tk, lowest first (none on a fixed mesh)"""
    return [s if isinstance(s, float) else S.eval_solution(s, {t: tk}) for s in S.moving_mesh(x)]

def results(S, t, x, u):
    """The nodes at each output time, {tk: (x, u)}, and the element boundaries, one row (tk, s_0, .., s_N) per time"""
    times = [round(tk, 10) for tk in S.val_time()]             # rounded: they are the keys of the dictionary
    sol   = {tk: nodes(S, t, x, u, tk) for tk in times}
    mesh  = np.array([[tk] + boundaries(S, t, x, tk) for tk in times])
    return sol, mesh

fixed, _     = results(Sf, t, x, u)
moving, mesh = results(Sm, tm, xm, um)
times = sorted(fixed)
print(len(times), "output times;", len(fixed[times[0]][0]), "nodes;", mesh.shape[1] - 1, "element boundaries")


# ## The solutions
# 
# The profiles every 0.1: the front forms near $x = 0.6$ and steepens. The lines are $u$ read on 400 places
# (`profile`), the dots are the nodes.

# In[5]:


show = [tk for tk in times if np.isclose(tk * 10, round(tk * 10))]     # t = 0, 0.1, ..., 0.5
xs = np.linspace(0., 1., 400)
fig, axes = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
for ax, model, sol, title in [(axes[0], (Sf, t, x, u), fixed, "fixed mesh"), (axes[1], (Sm, tm, xm, um), moving, "moving mesh")]:
    for k, tk in enumerate(show):
        ax.plot(xs, profile(*model, tk, xs), "-", lw=1, color="C%d" % k, label="t = %.1f" % tk)
        ax.plot(*sol[tk], ".", ms=3, color="C%d" % k)
    ax.set_title(title)
    ax.set_xlabel("x")
axes[0].set_ylabel("u")
axes[1].legend()

plt.show()


# ## The moving mesh
# 
# The element boundaries against time, over the solution: they gather at the front within the first
# few hundredths and follow it.

# In[6]:


def plot_mesh(ax, sol, mesh):
    """The element boundaries against t, over the solution u(t, x)"""
    ts = sorted(sol)
    x = np.concatenate([sol[t][0] for t in ts])
    u = np.concatenate([sol[t][1] for t in ts])
    t = np.concatenate([np.full(len(sol[t][0]), t) for t in ts])
    cs = ax.tricontourf(x, t, u, levels=30, cmap="coolwarm")
    plt.colorbar(cs, ax=ax, label="u")
    for j in range(1, mesh.shape[1]):
        ax.plot(mesh[:, j], mesh[:, 0], "k-", lw=1)
    ax.set_xlabel("x")
    ax.set_ylabel("t")
    ax.set_title("element boundaries of the moving mesh")

fig, ax = plt.subplots(figsize=(6, 4.5))
plot_mesh(ax, moving, mesh)

plt.show()


# ## How accurate?
# 
# Burgers' equation has an exact solution (Cole-Hopf): $u = -2\varepsilon\,\varphi_x/\varphi$, where $\varphi$
# solves the heat equation $\varphi_t = \varepsilon\,\varphi_{xx}$ from $\varphi(0,x) = \exp(-U_0(x)/2\varepsilon)$, $U_0$ the
# integral of $u_0$. On the whole line this is one integral, evaluated here by quadrature, as in the C++ tests.

# In[7]:


def U0(y):
    return (1 - np.cos(2*np.pi*y)) / (2*np.pi) + (1 - np.cos(np.pi*y)) / (2*np.pi)

def exact(t, x, eps):
    """Cole-Hopf: u(t,x) = int (x-y)/t K(y) dy / int K(y) dy, K = exp(-((x-y)^2/(2t) + U0(y)) / (2 eps))"""
    if t == 0:
        return np.sin(2*np.pi*x) + 0.5*np.sin(np.pi*x)
    L = np.sqrt(2*t*(0.7 + 90*eps))                     # the kernel is below e^-45 further away
    y = x - L + 2*L*np.linspace(0, 1, 4001)
    F = (x - y)**2 / (2*t) + U0(y)
    K = np.exp(-(F - F.min()) / (2*eps))
    return np.trapezoid((x - y) / t * K, y) / np.trapezoid(K, y)

def max_error(sol, t, eps):
    x, u = sol[t]
    return max(abs(ui - exact(t, xi, eps)) for xi, ui in zip(x, u))

err_fixed  = [max_error(fixed, tk, eps)  for tk in times]
err_moving = [max_error(moving, tk, eps) for tk in times]
for tk in (0.25, 0.5):
    k = times.index(tk)
    print("t = %.2f   max |u - exact|:  fixed %.1e   moving %.1e" % (tk, err_fixed[k], err_moving[k]))


# In[8]:


fig, ax = plt.subplots(figsize=(6, 4))

ax.semilogy(times[1:], err_fixed[1:], label="fixed mesh")
ax.semilogy(times[1:], err_moving[1:], label="moving mesh")
ax.set_xlabel("t")
ax.set_ylabel("max |u - exact| at the nodes")
ax.legend()

plt.show()


# Both runs have the same 80 nodes. On the fixed mesh the error climbs to about $10^{-2}$ while the front
# crosses an element; on the moving mesh it stays near $10^{-6}$.
# 
# A closer look at $t = 0.3$, near the fixed mesh's worst: the moving mesh has put its nodes in the front, and
# the error at each node shows what that buys. The thin lines are the two solutions between their nodes.

# In[9]:


tk = 0.3
xf = np.linspace(0.45, 0.75, 400)
fig, axes = plt.subplots(1, 2, figsize=(13, 4))

axes[0].plot(xf, [exact(tk, xv, eps) for xv in xf], "k-", lw=1, label="exact")
axes[0].plot(xf, profile(Sf, t, x, u, tk, xf),     "C0-", lw=0.6)
axes[0].plot(xf, profile(Sm, tm, xm, um, tk, xf),  "C1-", lw=0.6)
axes[0].plot(*fixed[tk],  "o", ms=5, mfc="none", color="C0", label="fixed mesh nodes")
axes[0].plot(*moving[tk], ".", ms=6, color="C1", label="moving mesh nodes")
axes[0].set_xlim(0.45, 0.75)
axes[0].set_ylabel("u")
axes[0].set_title("t = 0.3: the front")

for sol, mk, name in [(fixed, "o", "fixed mesh"), (moving, ".", "moving mesh")]:
    xn, un = sol[tk]
    axes[1].semilogy(xn, [abs(ui - exact(tk, xi, eps)) + 1e-16 for xi, ui in zip(xn, un)], mk, ms=4, label=name)

axes[1].set_ylim(1e-11, 1e-1); axes[1].set_ylabel("|u - exact| at the node")
axes[1].set_title("t = 0.3: the error at each node")

for ax in axes:
    for s in boundaries(Sm, tm, xm, tk):
        ax.axvline(s, color="C1", lw=0.5, ls="--")      # the moving element boundaries
    ax.set_xlabel("x")
    ax.legend()

plt.show()


# ## Starting the mesh at rest
# 
# The moving mesh above starts on the declared elements, which are equally spaced. The initial profile is not
# uniform, so the mesh equation is not at rest at $t = 0$: within the first hundredths the boundaries rush towards
# the mesh it prefers -- the kinks at the bottom of the trajectories. How fast is set by `TAU` and the number of
# elements, about $N^2 W/\tau$.
# 
# `MovingMesh.INITIAL = EQUIDISTRIBUTED` starts the boundaries **at rest** instead: where every mesh equation has
# zero rate for the initial profile. They are solved for at $t = 0$, together with the initial condition of $u$,
# which is read on that mesh. In `burger()` above this is the `at_rest` argument.

# In[10]:


Se, te, xe, ue = burger(eps, moving=True, at_rest=True)
rest, mesh_rest = results(Se, te, xe, ue)

print("boundaries at t = 0:", " ".join("%.3f" % s for s in mesh_rest[0, 1:]))
for name, S, m in [("declared start", Sm, mesh), ("start at rest ", Se, mesh_rest)]:
    speed = np.abs(m[1, 1:] - m[0, 1:]).max() / (m[1, 0] - m[0, 0])
    print("%s: %d integration steps; largest boundary speed over [0, 0.01]: %.2f" % (name, S.stats_solve.numSteps, speed))
for tk in (0.25, 0.5):
    print("t = %.2f   max |u - exact|:  declared start %.1e   start at rest %.1e" % (tk, max_error(moving, tk, eps), max_error(rest, tk, eps)))


# In[11]:


fig, axes = plt.subplots(1, 2, figsize=(13, 4.5), sharey=True)

plot_mesh(axes[0], moving, mesh)
axes[0].set_title("declared start")

plot_mesh(axes[1], rest, mesh_rest)
axes[1].set_title("start at rest")

plt.show()


# Started at rest, the boundaries leave $t = 0$ already gathered where the initial profile is steep, with no
# start-up rush, and the integrator takes fewer steps. The accuracy later on is the same: by then the declared start
# has caught up. The gain is larger where the start-up rush has to be resolved by the time discretisation itself,
# as with `OCFESLV`'s collocation in time.
# 
# The mesh at rest is the mesh **of the initial profile**, not of the solution to come. A fast mesh moves on as the
# front forms; a slow one (a large `TAU`) keeps its nodes where $u_0$ was steep, which can be worse than the
# uniform start.

# ## A sharper front: $\varepsilon = 0.002$
# 
# With five times less viscosity the front becomes five times narrower. On the same 10 elements the fixed
# mesh cannot carry it at all: the integrator stops shortly after $t = 0.2$, as the front forms (IDAS says
# so in its message, and `solve` returns a failure). The moving mesh carries on to $t = 0.5$.

# In[12]:


eps2 = 2e-3
Sf2, t2,  x2,  u2  = burger(eps2)
Se2, te2, xe2, ue2 = burger(eps2, moving=True, at_rest=True)
print("the fixed mesh: the solve reached t = %.2f, of the stage times up to %.2f" % (Sf2.val_time()[len(Sf2.val_state()) - 1], Sf2.val_time()[-1]))

moving2, mesh2 = results(Se2, te2, xe2, ue2)
for tk in (0.25, 0.5):
    print("t = %.2f   max |u - exact| on the moving mesh: %.1e" % (tk, max_error(moving2, tk, eps2)))


# In[13]:


fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))

for k, tk in enumerate(show):
    axes[0].plot(xs, profile(Se2, te2, xe2, ue2, tk, xs), "-", lw=1, color="C%d" % k, label="t = %.1f" % tk)
    axes[0].plot(*moving2[tk], ".", ms=3, color="C%d" % k)

axes[0].set_xlabel("x")
axes[0].set_ylabel("u")
axes[0].set_title("moving mesh, eps = 0.002")
axes[0].legend()

plot_mesh(axes[1], moving2, mesh2)

plt.show()


# Five of the eleven boundaries end up between $x = 0.63$ and $0.77$, around the front. The error, a few $10^{-4}$, is now set by how many
# elements there are rather than by where they are: with 16 elements (`burger(2e-3, 16, moving=True)`) the moving mesh is
# back near $2\cdot 10^{-6}$, while the fixed mesh of 16 elements still fails.
