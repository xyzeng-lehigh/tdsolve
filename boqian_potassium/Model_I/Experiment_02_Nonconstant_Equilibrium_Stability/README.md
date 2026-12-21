# Experiment 02 — Nonconstant Equilibrium Stability

**Model I (positive degradation) | 21 December 2026 | Completed numerical audit; local repository integration pending.**

## Scope and conclusion

Reference: *ChatGPT-Pro Potassium Report 11 28 2026*, Example 2, printed pp. 111–113 (PDF pp. 114–116), equations (10)–(15). Theorem 2.4 in `Potassium_Model (3).pdf` provides the context of nonconstant disease-free limiting equilibria; the prescribed transverse stability benchmark is a further analysis in the Report, not a direct application of Theorem 2.5, which concerns constant equilibria. The experiments support negative and positive principal transverse growth rates for two prescribed nonconstant equilibria. A locally supercritical healthy-cell density is not sufficient to imply spatial instability. Finite radial simulations do not prove nonlinear stability for arbitrary perturbations, the full PDE theorem, or nonradial stability.

## Model and initial conditions

Use the four-component model (u,i,V,P), with reaction terms `-theta*h(P)*u*V`, `-delta*i+theta*h(P)*u*V`, `-gamma3*V+b*delta*h(P)*i-theta*h(P)*u*V`, and `-gamma4*P+a*delta*i`. Only V and P diffuse. The domain is the unit disk with radial symmetry and homogeneous Neumann conditions. Parameters: theta=4/3, delta=a=1, b=4, d3=d4=0.1, gamma3=gamma4=1, h(P)=3/(3+exp(P)).

```
q(r) = 1 + (1-r^2)^2
Delta q = 8*(2*r^2-1)
A_ell(r) = (1+ell)/(2-ell)*(1+ell-0.1*Delta q/q)
v_ell(r) = A_ell(r)*q(r)/(1+ell)
(u,i,V,P)(0) = (A_ell, epsilon*v_ell, epsilon*q, 0)
```

The exact principal temporal rates of the linearized (i,V) subsystem are ell=-0.1 and +0.1. Indeed, the subsystem is `i_t=-i+A_ell*V`, `V_t=0.1*Delta V+3*i-(1+A_ell)*V`; `(v_ell,q)` is a positive eigenmode. The full linearization additionally has neutral healthy-cell directions. The initial data initialize the transverse subsystem in its principal mode, not the entire four-component eigenvector. The stable profile has continuous maximum 0.557142857 > 0.5 (the homogeneous threshold), yet its principal transverse rate is negative.

The new C++ initialization is activated only when `V.init_ell` is present. Input `theta=1` is the cell-density scale, not the infection coefficient; `B1.grow_neg_virus=4/3` is the latter. Stored B1 and B2 therefore equal u and i. B3 is a passive cell-fraction bookkeeping variable, initialized to 1-B1-B2. `B2.grow_block=0`, `B1.grow_block=V.burst_block=1`, `P.slope=0.5`, `P.threshold=log(3)`, and no `ie_ratio` or time delay are used. The `init_ell` branch returns before the old virus seed branches. Its archived source is in `Source/`; this is evidence, not a replacement instruction for future source versions.

## Numerical design and results

Six baseline runs: both signs, epsilon=1e-3,1e-4,1e-5, Nx=100, dt=0.01. Eight refinement runs: both signs, epsilon=1e-4, Nx=200,400 at dt=0.01 and dt=0.005,0.0025 at Nx=100. All terminate at T=30; nominal output interval 0.25. The amplitude, resolution and time choices are additional audit design decisions. All fits use log(max V(t)/max V(0)) on saved cell centers. All four windows [0,5], [5,10], [10,20], [20,30] are retained in the CSV. At finite perturbation size, nonlinear depletion/inhibition and discretization both affect the fitted rates; refinement need not monotonically reduce error relative to the continuum linear rate.

| epsilon | Stable rate [0,5] | Unstable rate [0,5] |
|---|---:|---:|
| 1e-3 | -0.1011326608 | 0.0981827599 |
| 1e-4 | -0.1000567174 | 0.0998739921 |
| 1e-5 | -0.0999488798 | 0.1000433355 |

The independent sparse block matrix eigenvalues agree with the Report to eight decimal places. At Nx=800 they are -0.0999998024 and +0.1000001873 (last displayed digit differs slightly from the local LR eigensolver result, +0.1000001872). A shift-invert solve near the exact rate, a positive eigenvector and residual checks identify the principal discrete eigenvalue. Observed spatial eigenvalue convergence order is approximately 2; this is not a proof of the full nonlinear solver's convergence order.

All 14 archived runs were independently parsed: terminal time 30, nonnegative stored components, finite values, fixed radius 1, maximum initial discrepancy 2.22e-16, maximum cell-fraction balance discrepancy 8.55e-14. The archived diagnostic table and independently regenerated table agree to maximum absolute difference 1.12e-13 (rounding; not a PDE error estimate). All 14 logs contain startup banners only, not detailed nonlinear convergence histories.

## Folder guide

| Path | Contents |
|---|---|
| `Stable/`, `Unstable/` | Six original amplitude runs |
| `Resolution/` | Eight original refinement runs |
| `Analysis/All_14_Runs_Diagnostics.csv` | Original local diagnostics, unchanged |
| `Analysis/Independent_14_Runs_Diagnostics.csv` | Independent diagnostics from the archive |
| `Analysis/Diagnostic_Reconciliation.csv` | Columnwise maximum absolute differences |
| `Analysis/Independent_Eigenvalues.csv` | Eight independently calculated spectral rates, residuals, observed order |
| `Figures/` | Five regenerated figures |
| `Source/TDSolveSacado.cc` | Original source snapshot, unchanged |
| `Original_File_Manifest.csv` | All 58 original files, sizes and hashes |
| `Experiment_02_Numerical_Verification_Report.pdf` | Final English report |

## Local build and replay evidence

User terminal outputs dated 21 December 2026 establish two successful independent macOS builds (AppleClang 15.0.0.15000309, Accelerate BLAS/LAPACK, OpenMP 5.0). The baseline Git commit was `1dcc947` on `p110-experiments`, with an uncommitted initialization addition to `src/TDSolveSacado.cc`. The two executable SHA-256 digests were both:

```
ea02451e44142bd20381b96e1bb4265cc570652c4fc0f41d2ab43e47e4fa8f4a
```

Local rerun of Experiment 02 with the independently rebuilt solver: 14/14 configurations, 42/42 input/solution/radius files identical. Backward compatibility for Experiment 01: 17/17 configurations, 51/51 files identical. TDSolve returns 1 at normal completion; that code alone is not a success test. These replay claims are based on the supplied terminal outputs, not a second inspection of the replay directories in this archive. The supplied ZIP contains original runs and the source snapshot, not either executable or replay directories. No binary was executed in the independent archive audit.

## Reproduce

From the experiment folder (Python 3.9+):

```bash
python -m pip install -r requirements.txt
python reanalyze.py
python eigenvalues.py
```

Both analysis scripts were executed successfully during the independent archive audit. From the repository root, using the matching source version:

```bash
EXP2_BUILD=$(mktemp -d /tmp/tdsolve_exp02_build.XXXXXX)
cmake -S . -B "$EXP2_BUILD" -DCMAKE_CXX_EXTENSIONS=Off -DCMAKE_CXX_COMPILER=/usr/bin/c++
cmake --build "$EXP2_BUILD" --target TumorDynRun -j 4
```

From the experiment folder, replay into a new directory outside this archive:

```bash
python replay.py --solver /absolute/path/to/TumorDynRun --output /absolute/path/to/new_runs
```

The packaged replay helper implements the locally tested procedure and writes per-file hash comparisons, but this new helper itself has not been run against a TDSolve binary in the archive audit. Cross-platform bitwise identity is not guaranteed. GitHub publication remains deferred until all seven Model I experiments are complete.
