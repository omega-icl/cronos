To launch Jupyter Lab with uv:
```bash
uv run --with jupyter jupyter lab
```
To run a notebook from the command line, its executed copy written beside it:
```bash
uv run --with jupyter jupyter nbconvert --to notebook --execute ODESLV_tutorial.ipynb --output ODESLV_tutorial_run.ipynb
```
To get a notebook as a Python script:
```bash
uv run --with jupyter jupyter nbconvert --to script ODESLV_tutorial.ipynb
```

The notebooks import `pymcpp` and `cronos`: the modules must be on the Python path, or linked in this folder.

The tutorials introduce one class each:

| notebook | what it shows |
|---|---|
| `FFModel_tutorial` | a model declared with `FFModel` and analysed before any solver: order and index reduction, the classification of each block, on algebraic systems, ODEs, a transition, DAEs of index 1 to 3 and parabolic, elliptic and hyperbolic PDEs |
| `ODESLV_tutorial` | two batch reactors in series integrated with `ODESLV` (SUNDIALS CVODES): trajectories, forward and adjoint sensitivities, the network embedded in a DAG as `FFODESLV` |
| `DAESLV_tutorial` | a vented batch reactor, an index-2 DAE, integrated with `DAESLV` (SUNDIALS IDAS): index reduction, consistent initialisation, forward and adjoint sensitivities against a closed form, `FFDAESLV` and parallel scenarios |
| `OCFESLV_tutorial` | nonlinear heat conduction in a rod with a heater schedule, by space-time collocation with `OCFESLV`: monolithic and marching solves, the field read with `eval_solution`, sensitivities to a time-varying control, `FFOCFESLV` |

The applications solve one model by several routes:

| notebook | what it shows |
|---|---|
| `MOL_tutorial` | the heated rod of `OCFESLV_tutorial`, the same declaration solved by the method of lines on `DAESLV` and compared with `OCFESLV`: the field, convergence in time, sensitivities |
| `PSA_tutorial` | breakthrough in a non-isothermal two-component adsorption column, by the method of lines or by space-time collocation, chosen by one switch: breakthrough curves, sensitivities, the effect of the affinity |
| `MovingMesh_tutorial` | Burgers' equation on a fixed and on a moving mesh (`set_moving_mesh`) under the method of lines, against the exact solution; the mesh started at rest, and a sharper front |

`MOL_tutorial` and `PSA_tutorial` need CRONOS 5.2.0 or later (the method of lines on `DAESLV`, sensitivities by
name on `OCFESLV`, the collocation options at `options.INTERFACE` on both solvers).

`MovingMesh_tutorial` needs CRONOS 5.3.0 or later (`set_moving_mesh`, `eval_solution` and `val_time` on `DAESLV`,
the Galerkin closure `INTERFACE.CLOSURE`).

A model learnt from data:

| notebook | what it shows |
|---|---|
| `NeuralODE_tutorial` | a neural ODE of a non-isothermal batch reactor, learnt from trajectories sampled every 5 s: a Kolmogorov-Arnold network as the right-hand side of `ODESLV` (`FFKANFit`), the misfit as the solver's output, trained with PyTorch's Adam on its adjoint gradient through `FFODESLV`; the trained network as data (`KAN`, `FFKAN`) in a new `ODESLV`, on test trajectories |

`NeuralODE_tutorial` needs CRONOS 5.3.1 or later (adjoint gradients taken backward, through the adjoint of the
network: 5.3.0 runs it about six times slower), and PyTorch for its optimizer: `uv run --group neural --with jupyter
jupyter lab` installs it (the `neural` group of `pyproject.toml`).
