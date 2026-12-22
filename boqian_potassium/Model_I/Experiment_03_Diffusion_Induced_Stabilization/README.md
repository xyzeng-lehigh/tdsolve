# Experiment 03 — Diffusion-Induced Stabilization

Model I (positive degradation) | 21 December 2026 | Independent archive audit and local reproducibility evidence

## Scope and conclusion

Reference: *ChatGPT-Pro Potassium Report 11 28 2026*, printed p. 113 (PDF p. 116), Optional extension: diffusion-induced stabilization, equations (16)–(17). The manuscript `Potassium_Model (3).pdf` (21 December 2026), Theorem 2.4, supplies the equilibrium-family context. This is an extension beyond the homogeneous-equilibrium Theorem 2.5, not a direct test of that theorem or a proof of nonlinear critical stability.

On the unit disk with radial symmetry, fix q(r)=1+(1-r^2)^2 and A_c(r)=0.5[1-0.1 Delta q/q], where Delta q=8(2r^2-1). The equilibrium is (A_c,0,0,0), and initial data are (A_c,epsilon A_c q,epsilon q,0) in manuscript order (u,i,V,P). Only virus diffusion d3 varies among matched cases. The model uses theta=4/3, delta=a=1, b=4, d4=0.1, gamma3=gamma4=1, h(P)=3/(3+exp(P)); V and P have homogeneous Neumann flux. The transverse linearization is i_t=-i+A_c V, V_t=d3 Delta V+3i-(1+A_c)V. Neutral healthy-cell directions remain in the full linearization.

The scalar threshold operator H=d3 Delta_N+2A_c-1 has a zero principal eigenvalue at d3=0.1 because Hq=0 and q>0. Its principal eigenvalue strictly decreases with d3 (Rayleigh quotient; equality would force a constant principal eigenfunction, inconsistent with nonconstant A_c). The transverse temporal eigenvalue lambda has the same sign, not necessarily the same magnitude. In the independent numerical computation the temporal rates at Nx=800 are approximately +0.0237941090, +0.0000001926, -0.0145224467 at d3=0.05, 0.1, 0.2. The critical positive discrete rate tends to zero with observed second-order spatial refinement. The PDE simulations support growth at low diffusion and decay at high diffusion for small perturbations. At finite amplitude, critical solutions may decay; the experiment does not establish nonlinear critical stability or asymptotic convergence to the original healthy-cell profile. Radial simulations do not test angular perturbations.

## Configuration and diagnostics

All runs use T=100; baseline Nx=100, dt=0.01, nominal output spacing 0.25. The nine amplitude runs use epsilon=1e-3,1e-4,1e-5 at each of three diffusion coefficients. Six spatial refinements use Nx=200,400 at baseline dt and epsilon=1e-4. Six temporal refinements use dt=0.005,0.0025 at baseline Nx and epsilon=1e-4. All 21 configurations are distinct. Refinement settings and fit windows were selected for this numerical study, not prescribed in full by the Report.

Use log(max_r V(t)/max_r V(0)), where the maximum is over saved cell centers. Fits use all saved snapshots within [0,5], [5,20], [20,40], [40,60], [60,100] (inclusive to floating-point tolerance), preserving duplicate terminal snapshots and the original fitting convention. A terminal header can have dt=0; this is not a zero integration step. Noncritical groups share the critical initial mode, so early slopes include mode adjustment. Late slopes can reflect nonlinear effects. At epsilon=1e-5, fits on [20,40] are approximately +0.023490, -0.000181, -0.014649. Compare to matched Nx=100 temporal eigenvalues; noncritical relative errors are about 1.32% and 0.97%. Absolute error is used at criticality. The low-diffusion epsilon=1e-3 run peaks at 1.6661 times its initial virus maximum at t=25.5 and ends at 0.2264 times its initial maximum: a finite-amplitude turnover, not a contradiction to local linear instability. The B1 profile is nonincreasing at all saved times; this is consistent with healthy-cell consumption but does not isolate individual nonlinear mechanisms.

## Source and discretization

`Source/TDSolveSacado.cc` is the original uploaded source snapshot, not a complete build tree. Compared byte-content-wise with Experiment 02's archived source, the only changes are the initialization comment and allowing init_ell=0.0. The formula for A_ell remains fixed with 0.1 in its construction, independent of input virus diffusion. B1 and B2 are fractions multiplied by the solver's input `theta` (=1 here), not the manuscript infection coefficient (4/3, `B1.grow_neg_virus`). B3 is an additional cell bookkeeping variable, initialized to 1-B1-B2; B1+B2+B3 is conserved to roundoff. `P.slope=0.5`, threshold=log(3), and block scales 1 for infection and virus production, 0 for B2 loss, give the model's logistic h(P) in the previously audited solver. `V.init_eps` and `V.init_ell=0` select the benchmark branch before legacy `init_num` initialization. Domain is fixed, no cell motion; radial face fluxes use r weighting in dimension 2; zero flux at the origin and outer boundary. The independent spectral operator uses annular cell-center weights r and face flux differences, with zero boundary flux.

## Files and reproduction

- `Low_Diffusion_d3_0.05/`, `Critical_Diffusion_d3_0.10/`, `High_Diffusion_d3_0.20/`: three amplitude runs each, original input.hcl, sol.dat, rad.dat, report.
- `Resolution/`: 12 additional refinement runs, unchanged.
- `Analysis/`: original three CSVs plus independently recalculated diagnostics, eigenvalues, reconciliation tables and additional peak/depletion diagnostics.
- `Figures/`: six regenerated plots from archived data and theoretical profiles.
- `Source/`: C++ snapshot; use the matching full tdsolve checkout to compile.
- `Original_File_Manifest.csv`: original ZIP path, archived path, bytes, SHA-256 for all 88 supplied files. All original files are preserved byte-for-byte, including the source at its new relative location.
- `Experiment_03_Numerical_Verification_Report.pdf`: English report.

Install dependencies from `requirements.txt` in your Python environment. Run from this folder:

```bash
python eigenvalues.py
python reanalyze.py
python replay.py --solver /absolute/path/to/TumorDynRun --output /absolute/path/to/new_runs
```

The first script uses an independent symmetric tridiagonal reduction of the radial spectrum and scalar root solve for lambda, rather than the original sparse nonsymmetric eigs call. The second script reads the original archived data, reconciles all original diagnostics and saves figures without changing original files. Both were actually executed on the uploaded archive. The replay script requires a compatible compiled executable and a new output directory outside the archive; its CLI was tested here, but solver execution with this new helper was not tested in the audit environment. The original local replay commands were actually executed by the researcher, as evidenced by terminal output. The program normally returns 1 at the end of main/TumorDyn.cc; a matching return code is insufficient without validating data.

## Audit and provenance

Independent archive audit: 21/21 configurations passed; maximum initial error 2.22e-16; cell fraction balance error 5.75e-13; radius error 0; minimum component 0. All 21 reached T=100, with matched initial arrays identical at equal Nx and epsilon. Maximum absolute discrepancy with original 21-run diagnostics 9.91e-17; baseline reconciliation 9.03e-17. Independent eigenvalues agree with original values to within 2.66e-11; maximum independent residual 6.06e-11. These are reconciliation and algebraic residual metrics, not PDE discretization errors. The report logs contain startup banners, not detailed Newton histories.

Local build/replay evidence from researcher terminal screenshots (not rerun in this archive environment): branch p110-experiments, base commit 157feeb (Experiment 02), with two-line working-tree source modification. macOS, AppleClang 15.0.0.150000309, Apple Accelerate BLAS/LAPACK, OpenMP 5.0, CMake, C++ extensions off. Both independent builds of TumorDynRun have reported SHA-256:

```
7ea1b4d6868584dc0ff8c93fb6cbd69630b36b6e74b47d2e214150d3a4a1a788
```

Build from repository root using `cmake -S . -B /new/build -DCMAKE_CXX_EXTENSIONS=Off -DCMAKE_CXX_COMPILER=/usr/bin/c++` then `cmake --build /new/build --target TumorDynRun -j 4`. The local replay passed 21/21 configurations and 63/63 input/solution/radius file comparisons; backward compatibility passed 17/17 Experiment 01 configurations (excluding three legacy radial modes) and 14/14 Experiment 02 configurations, 93/93 files. No replay outputs or binaries were supplied in this ZIP; those claims are based on local evidence rather than an independent binary run here. No cross-platform bitwise guarantee is asserted. No Git commit or upload performed by the archive audit.
