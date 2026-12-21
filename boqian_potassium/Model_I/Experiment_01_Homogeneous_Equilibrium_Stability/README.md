# Experiment 01 — Homogeneous Equilibrium Stability

**Model I (positive degradation)** | Source, numerical and reproducibility audit, 21 December 2026

**Scope:** Theorem 2.5(1)–(2) of `Potassium_Model (3).pdf` (21 December 2026), with finite-time critical observations relevant to Theorem 2.5(3), and convergence observations related to Theorem 2.4. Report: *ChatGPT-Pro Potassium Report 11 28 2026*, printed pp. 110–111 (PDF pp. 113–114), Example 1. This is a radial simulation on the unit disk; it does not test angular perturbations or establish the full PDE theorem. The dedicated nonlinear critical-scaling study remains Experiment 04.

## Start here

- `Experiment_01_Numerical_Verification_Report.pdf`: compact English explanation and principal evidence.
- `05_Figures/Independent/`: plots regenerated from the archived numerical records.
- `09_Independent_Audit/Primary_9_Runs_Independent_Diagnostics.csv`: independently calculated quantities for the nine principal runs.
- `04_Original_Results/`: untouched historical CSV and Excel summaries.
- `Original_File_Manifest.csv`: every one of the 95 original files, its new location, byte count and SHA-256 digest. The original files were copied byte-for-byte; no raw observations were edited.

## Model and parameters

Let (u,i,V,P) = (phi1,phi2,phi3,phi4). The equations used as the theoretical reference are

```
u_t = -theta*h(P)*u*V
i_t = -delta*i + theta*h(P)*u*V
V_t = d3*Delta V - gamma3*V + b*delta*h(P)*i - theta*h(P)*u*V
P_t = d4*Delta P - gamma4*P + a*delta*i
```

Domain: unit disk; homogeneous Neumann boundary conditions for V and P. Report parameters: theta=4/3, delta=1, a=1, b=4, d3=d4=0.1, gamma3=gamma4=1, h(P)=3/(3+exp(P)), h(0)=3/4. Equilibrium healthy-cell density is denoted a0 (distinct from potassium production coefficient a). R0=3*a0/(1+a0), lambda_plus=(-2-a0+sqrt(a0^2+12*a0))/2. Initial data (a0,0,epsilon*q(r),0), q(r)=1+(1-r^2)^2. Baseline Nx=100, dt=0.01, output spacing nominally 0.25.

| a0 | R0 | lambda_plus | Terminal time | Epsilon |
|---:|---:|---:|---:|---|
| 0.25 | 0.6 | -0.25 | 15 | 1e-3, 1e-4, 1e-5 |
| 0.5 | 1 | 0 | 150 | 1e-3, 1e-4, 1e-5 |
| 1 | 1.5 | 0.3027756377 | 100 | 1e-3, 1e-4, 1e-5 |

All 20 archived inputs were checked for their parameter values. Solver fields `theta`, `B1.grow_neg_virus`, `P.slope`, etc. do not have the same names as the paper. In post-processing, the stored B1 and B2 fractions are multiplied by input `theta` (=a0), and V and P are read directly. This reproduces the original diagnostics and the prescribed initial state. The precise C++ implementation, including the mapping of `P.slope=0.5` to kappa=1, and the `init_eps` implementation, was verified against the local C++ source on 21 December 2026. The input files contain `init_num` as well; the archived smooth-seed data confirm the prescribed profile at the stored initial time. The original scripts are archival, not evidence of the exact compiled executable.

## Diagnostics and findings

S(t)=max_r i + max_r V; D(t)=max(max_r i,max_r V,max_r P); E(t)=max(D(t),max_r |u-a0|). Maxima are over saved cell centers, and time-dependent diagnostics use saved snapshots. These are discrete approximations, not exact continuum suprema. Exit time is linearly interpolated at the first crossing E=0.05. Two explicit rate windows [8,12] and [10,15] are both reported to avoid concealing fitting sensitivity. The stable late-window rates are -0.251298, -0.250561, -0.250479 for decreasing epsilon. The unstable rates at epsilon=1e-5 are 0.300289 and 0.301827, respectively (0.313% relative error for the latter). Exit-time regression yields 3.299901909 versus theory 3.302775638 (0.0870% error). These selected tests support the predicted stability classification. The original unstable fits, which have larger errors, remain visible in the historical tables; their exact windows were not established from the uploaded scripts. At criticality, the T=150 runs are finite-time observations, not a confirmed square-root asymptotic law. Final profiles are labeled terminal, not exact asymptotic equilibria.

All 20 solution files and radius files were parsed: finite values, nonnegative stored four-component concentrations, fixed radius, requested terminal times reached. All 17 smooth-seed runs match their initial virus profile to roundoff. The largest observed discrepancy for the independently compared primary-summary quantities is 3.56e-15 (exit-time rounding); this is not an estimate of PDE discretization error. The stored cell fractions B1+B2+B3 differ from 1 by at most approximately 3.05e-13. Spatial and temporal sensitivity tests use Nx=100,200,400 at dt=0.01 and dt=0.01,0.005,0.0025 at Nx=100 for epsilon=1e-4. The baseline runs are in the primary case folders. Small variations in the rate do not establish a formal convergence order. The 19 available `report` files contain only solver startup banners, not detailed convergence logs; the subcritical epsilon=1e-3 run has no report file. No report was fabricated.

## Directory guide

| Directory | Contents |
|---|---|
| `01_Subcritical_R0_0.6/` | Three subcritical amplitude runs |
| `02_Critical_R0_1/` | Three preliminary critical runs (T=150) |
| `03_Supercritical_R0_1.5/` | Three supercritical amplitude runs |
| `04_Original_Results/` | Original numerical summaries and comparison workbook |
| `05_Figures/Original/` | Four original main figures, retained unmodified |
| `05_Figures/Independent/` | Seven newly generated plots from existing data |
| `06_Resolution_Sensitivity/` | Spatial and temporal refinement runs |
| `07_Original_Scripts_and_Settings/` | Original scripts and ignore rules, for provenance; legacy paths intentionally unmodified |
| `08_Supplementary_Radial_Modes_Experiment_06/` | Three legacy radial-mode runs with localized seeds, separate from smooth amplitude sweep; not full-disk mode verification |
| `09_Independent_Audit/` | Independent diagnostics, direct comparisons and radial eigenvalue formula checks |

Inside each simulation folder, `input.hcl`, `sol.dat`, `rad.dat`, and (where supplied) `report` retain the solver's filenames to preserve reproducibility. Folder names uniquely identify the parameter regime and perturbation or resolution. The legacy mode CSVs and plots are preserved; continuous radial eigenvalues were independently recalculated using zeros of J1. The original discrete spectral rates and fitted modal projections were not independently reconstructed. The critical legacy high-mode deviations reach about 0.078 in absolute rate; treat these as preliminary, not validated high-mode accuracy. Full disk modes, other geometries and angular perturbations remain for Experiments 05/06.

## Reproduction

From this directory, with Python and the dependencies in `requirements.txt` installed:

```bash
python reanalyze.py
```

This was executed on the supplied archive and reproduces the independent CSVs and plots. It does not rerun TDSolve. To replay the 17 smooth-seed configurations with a compatible, already-built local executable in a **new** directory outside this archive:

```bash
python replay.py --solver /absolute/path/to/TumorDynRun --output /absolute/path/to/new_runs
```

The replay helper was written for the existing command-line interface; full solver execution was subsequently verified locally. The Git branch, solver build provenance and exact source mapping were verified locally. Do not infer numerical authenticity or full theorem verification merely from data consistency. The original branch and all historical records should remain intact. GitHub publication was pending at the time of this audit (21 December 2026).

## Verified source implementation and reproducibility

Verification date: 21 December 2026.

### Source implementation

The four reaction equations were checked against the local C++ source. The variable conversion is:

    phi1 = a0 * B1
    phi2 = a0 * B2
    phi3 = V
    phi4 = P

The input theta denotes a0, while B1.grow_neg_virus denotes the infection coefficient 4/3.

P.slope=0.5 corresponds to kappa=1.
P.threshold=log(3) gives h(P)=3/(3+exp(P)).
V.init_eps implements epsilon*(1+(1-r^2)^2).

The source confirms a fixed domain, no cell motion, radial finite-volume diffusion with weight r^(dimension-1), and homogeneous Neumann boundary conditions.

### Build provenance

- Branch: p110-experiments
- Source commit: 473e10a
- Initialization commit: 891057f
- Upstream commit: 151209d
- Platform: macOS
- Compiler: AppleClang 15.0.0.15000309
- BLAS/LAPACK: Apple Accelerate
- OpenMP: 5.0
- Build system: CMake
- C++ extensions: Off

Fresh build commands (from the repository root):

```bash
AUDIT_BUILD=$(mktemp -d /tmp/tdsolve_exp01_build.XXXXXX)
cmake -S . -B "$AUDIT_BUILD" -DCMAKE_CXX_EXTENSIONS=Off -DCMAKE_CXX_COMPILER=/usr/bin/c++
cmake --build "$AUDIT_BUILD" --target TumorDynRun -j 4
```

The original and independently rebuilt executables have identical SHA-256:

    55147b094b8f6b858c570930c26247f12980191a5016e36dacd2c4851afb808e

### Reproducibility results

| Verification | Result |
|---|---|
| Original executable | 17/17 configurations |
| Independently rebuilt executable | 17/17 configurations |
| Original replay file comparisons | 51/51 identical |
| Rebuilt replay file comparisons | 51/51 identical |
| Total file comparisons | 102/102 identical |
| Executable SHA-256 comparison | Identical |

The solver returns 1 at normal completion in main/TumorDyn.cc. Numerical outputs were therefore validated independently of the exit code.

Bitwise reproducibility was established in the tested local environment. The three legacy radial-mode runs are excluded from this replay claim. Numerical verification does not replace mathematical proof.

