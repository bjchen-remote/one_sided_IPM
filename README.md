# One-Sided IPM on Overlapping Grids

**English** · [简体中文](README.zh-CN.md)

A MATLAB solver for the one-sided incompressible porous media (IPM) problem. A Cartesian grid resolves the density near the wall, while a polar grid carries the solution into the far field. Both regions use quintic B-splines for the Poisson solve, velocity recovery and upwind transport. An optional research module computes linearized responses and slow modes on a fixed grid.

[Quick start](#quick-start) · [Linearized operators](#linearized-operators) · [Reference test](#reference-test) · [Numerical method](#numerical-method) · [Restart a run](#restart-a-run)

![Active Cartesian and polar grids in the unit half-disk, alongside a log-scale plot of streamfunction and velocity errors for three grid resolutions.](docs/figs/green-check.webp)

*An independent check of the Poisson solver.* The left panel shows the active grids of the coarsest test case. The right panel compares the numerical solution with a reflected Green function reference at three resolutions. This test isolates the elliptic problem at a single instant.

## Quick start

Open the repository root in MATLAB. Use a MATLAB installation with Java and a C++ compiler for the native sampling kernel. On the first run, [main.m](main.m) builds the local MEX file. To inspect the configuration without compiling or solving, call `main('config')`.

```matlab
c = main('config');
c.run.tauEnd = 0.01;
c.run.wallSeconds = 60;
c.run.outputDir = 'result/quickstart';
[summary, state, ctx] = main(c);
disp(summary.status)
```

On MATLAB R2026a with Apple Silicon, a fresh run reached `target_reached` in three accepted steps. The time budget applies to the solver. The initial build takes place before the solver starts.

For a longer experiment on the default medium grid, use a separate output directory.

```matlab
c = main('config');
c.run.tauEnd = 5;
c.run.outputDir = 'result/medium_0_5';
[summary, state, ctx] = main(c);
```

## Linearized operators

Run the [operator demo](research/study_demo.m) on a coarse grid. It uses the built-in Gaussian initial condition and requires no checkpoint.

```matlab
addpath(fullfile(pwd, 'research'));
[op, s, ctx, report] = study_demo();
assert(report.poissonForBoth == 1)
```

For each projected perturbation `v`, `[Jv, Av, e] = op.apply(v)` computes the projected and material responses with one Poisson solve. Reuse `e` in `op.pair(e, e)` to evaluate the quadratic term without another solve.

The Gaussian evolves in time. Its instantaneous response cannot establish a steady-state spectrum. For slow modes, check the residual of your own base state first. The [operator guide](research/README.md) shows how to construct the linearization and call [ipm_modes](research/ipm_modes.m). Run [test_study](tests/test_study.m) to check the operators and recover a known decay rate in a four-dimensional system.

## Reference test

Run the [Green function test](tests/test_fem_green.m) to reproduce the error measurements in the figure. The [reference data](tests/reference/fem_green_reference.json) ship with the repository.

```matlab
addpath(fullfile(pwd, 'tests'));
report = test_fem_green();
assert(report.passed)
disp(max(report.errors, [], 3))
```

The test uses two source functions, 1 and x, on a unit half-disk. Each entry below is the largest absolute error across the reference points and both sources, rounded to three significant figures. The grid parameter n sets the Cartesian spacing to 0.4/n.

| n | Streamfunction | Horizontal velocity | Vertical velocity |
| ---: | ---: | ---: | ---: |
| 24 | 1.61e−7 | 1.42e−4 | 1.88e−6 |
| 48 | 6.82e−10 | 3.59e−5 | 6.31e−9 |
| 80 | 2.39e−11 | 1.29e−5 | 7.70e−10 |

The horizontal velocity converges more slowly near the corners where the source ends. The [validation notes](docs/VALIDATION.md) distinguish these local errors from the accuracy of a full time-dependent trajectory.

## Numerical method

| Stage | Implementation |
| --- | --- |
| [Grid exchange](src/+ipm_cr/+mesh/exchange.m) | A stepped Cartesian boundary overlaps the polar annulus. Each grid evolves its own active nodes and obtains ghost values from the other grid. |
| [Poisson solve](src/+ipm_cr/+space/poisson.m) | The weak form uses the full source on the native nodes. A homogeneous Dirichlet-to-Neumann condition closes the outer circle. |
| [Time stepping](src/+ipm_cr/step.m) | Classical RK4 advances the solution with a default CFL number of 0.4. The solver records stage diagnostics and tracks crossings of spline knots. |
| [Mesh adaptation](src/+ipm_cr/remesh.m) | The controller follows the wall-connected contours at 25% and 80% of the main peak. The vertical profile passes through the peak. A 25% change in either direction at either level triggers a new mesh. |

Each mesh update preserves the gauge and clocks, rebuilds the spatial operators and evaluates the full right-hand side. The default geometry is `medium`. Use `c.method.geometry.preset` to select `coarse` or `fine`.

## Restart a run

`main(c)` resumes from the last accepted state when the output directory contains a compatible checkpoint and `c.run.resume` is true. Relative paths resolve from the directory containing `main.m`. Use a fresh folder when changing the initial density, mesh or numerical method.

- `latest.json` identifies the accepted checkpoint and its checksum.
- `history.csv` records the evolution of the diagnostics.
- `mesh/` and `data/` store mesh events and native field data when enabled.

## Migrating older scripts

The `main(c)` entry point is unchanged. To sample a field, call `ctx.sample(s, x, y)`. To refresh a state, use `s = ctx.refresh(s)`. Start a new output directory after upgrading because the checkpoint source identity has changed. See the [migration table](docs/CLEANUP.md) for the remaining API changes.

## Further reading

The [usage guide](docs/USAGE.md), [architecture](docs/ARCHITECTURE.md), [method requirements](docs/MAINLINE_REQUIREMENTS.md), [reproducibility notes](REPOSITORY.md) and [server guide](server/README.md) provide additional detail in Chinese. The [algorithm report](test/ALGORITHM_REPORT.tex) documents earlier configurations.
