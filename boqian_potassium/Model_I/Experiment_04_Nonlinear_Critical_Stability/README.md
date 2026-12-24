# Experiment 04 — Nonlinear Critical Stability

**Model I: smooth potassium-regulated viral dynamics with positive virus and potassium decay**  
**Date:** 2026-12-23  
**Target:** Theorem 2.5(3) (critical stability), with Theorem 2.4 (convergence to the equilibrium manifold), in the authoritative manuscript `Potassium_Model (3).pdf`, Section 2, pp. 3–5. The numerical protocol follows the companion `ChatGPT-Pro Potassium Report 11 28 2026.pdf`, Section 21, Example 3 (printed p. 114; PDF p. 117).

## 1. Mathematical problem

The physical variables are B1 (healthy cells), B2 (infected cells), V (virus) and P (potassium). The model is

```text
B1_t = -theta h(P) B1 V
B2_t =  theta h(P) B1 V - delta B2
V_t  = d3 Laplacian(V) - gamma3 V + b delta h(P) B2 - theta h(P) B1 V
P_t  = d4 Laplacian(P) - gamma4 P + a delta B2
```

on the radially symmetric unit disk, with Neumann/no-flux conditions for V and P. Cells do not move or diffuse. The parameters are theta=4/3, delta=1, b=4, a=1, d3=d4=0.1, gamma3=gamma4=1, kappa=1, P_s=ln(3), c0=0.5. The decreasing sigmoid h(P)=3/(3+exp(P)) gives h(0)=3/4. At the critical equilibrium E=(0.5,0,0,0),

`R0 = b theta B1* h(0)^2 / (gamma3 + theta B1* h(0)) = 1.`

Theorem 2.5(3) predicts an O(sqrt(epsilon)) uniform-in-time excursion for admissible small perturbations. The homogeneous calibration also predicts B1* - B1(infinity) = sqrt(epsilon/2) + O(epsilon); its coefficient is not assumed for spatially variable perturbations. The transient time scale is epsilon^(-1/2).

## 2. Initial conditions and numerical settings

Both families have B1(0)=0.5, B2(0)=P(0)=0. The input `theta = 0.5` is the physical cell-density scale, not the mathematical infection rate. Multiply the stored B1/B2 fractions by 0.5 to recover physical densities. V and P are unscaled.

- Homogeneous: V(r,0)=epsilon (`V.init_uniform = 1`).
- Heterogeneous: V(r,0)=epsilon[1+(1-r^2)^2] (`V.init_uniform = 0`).
- The heterogeneous peak is 2 epsilon in the continuum, so the two tests share an amplitude parameter, not equal supremum-norm perturbations.
- Fixed radius 1, dimension 2, framework 3, prob_id 3, delays disabled, direct linear solve, assemble=1, time_method=0.
- Baseline Nx=100, dt=0.01, newton_iter=100, newton_tol=1e-14, original RHS cutoff 1e-12.

| epsilon | T | Tfreq | Stored snapshots |
|---:|---:|---:|---:|
| 1e-2 | 200 | 0.5 | 402 |
| 1e-3 | 650 | 1 | 652 |
| 1e-4 | 2000 | 2 | 1002 |
| 1e-5 | 6500 | 5 | 1302 |

The existing histories contain one identical duplicate terminal-time snapshot per run. Mean depletion is D(t)=0.5-area-weighted mean(B1(t)); maximum depletion is 0.5-min(B1(T)); sampled maximum excursion is the maximum componentwise difference from the initial equilibrium over saved times and radial cells. t90 is the first crossing of 90% of D(T), interpolated between snapshots. These are finite-grid, finite-time diagnostics.

## 3. Run families and source provenance

Preserve all original simulation files and logs. The recorded workflow contains 27 TDSolve executions: 8 baseline, 3 short Newton-tolerance pilots, 2 long Newton-tolerance comparisons, 4 original temporal refinements, 2 RHS-cutoff comparisons, 4 refined temporal refinements, and 4 refined spatial refinements. Comparison tables may reuse baseline rows; do not count those rows as new executions.

- Baseline input: `Homogeneous/eps_*/input.hcl` and `Heterogeneous/eps_*/input.hcl`.
- `Resolution/`: retain all tolerance, RHS, temporal and spatial run directories as created.
- `Source/TDSolveSacado_before.cc`: pre-experiment source snapshot.
- `Source/TDSolveSacado.cc`: baseline source; optional uniform perturbation was added while preserving the existing default.
- `Source/RHS_Refined/TDSolveSacado.cc`: separate solver source, changing the RHS skip threshold from TOL_ZERO (1e-12) to 1e-16 for potassium only.
- `Source/RHS_Refined/RHS_Cutoff_Change.patch`: minimal change record; do not apply to the main repository as part of archival.
- The refined solver was built separately at `~/Documents/TDSolve_Exp04_RHS_Refined/build/TumorDynRun`. The original repository was not modified by that refinement.
- A return code of 1 was observed for completed runs with this executable; completeness was assessed using output snapshots and final times, not the code alone.
- The separate source snapshots are not a complete independent build tree. Retain the main repository revision and build metadata locally.

The smallest-amplitude refinement uses T=6500, cut-off 1e-16, temporal steps 0.01/0.005/0.0025 at Nx=100, and meshes 100/200/400 at dt=0.01. Refinements only cover epsilon=1e-5.

## 4. Main quantitative findings

| Observable | Homogeneous | Heterogeneous |
|---|---:|---:|
| Original mean-depletion exponent (all four) | 0.492697 | 0.491595 |
| Original mean-depletion exponent (smallest two) | 0.498018 | 0.497814 |
| Original excursion exponent (smallest two) | 0.498018 | 0.498672 |
| t90 exponent (all four) | -0.504146 | -0.504700 |
| Refined time order (mean depletion) | 0.901980 | 0.946815 |
| Refined spatial order (mean depletion) | Not diagnostic | 1.994461 |
| Refined D(T)/sqrt(epsilon), epsilon=1e-5 | 0.705907422 | 0.814914491 |
| Refined vs independent D(T) relative error | 0.0002933% | 0.0003427% |

Tightening Newton tolerance alone produced no changes in the reported long-time metrics. Reducing the direct-solve RHS cutoff improved terminal virus residuals by factors of 15.67 (homogeneous) and 61.50 (heterogeneous) at epsilon=1e-5, while relative mean-displacement changes were below 0.1%. Temporal refinement after the correction shows near-first-order behavior; nonuniform spatial refinement shows near-second-order behavior for the selected observable. The uniform case has no genuine spatial variation, so the measured spatial order is not informative.

Independent numerical reference: adaptive SciPy BDF, rtol=1e-10, atol=1e-13, ODE N=1 and annular FV N=100. Compare at the same T. Independent T-to-2T changes were 0.001781% (homogeneous) and 0.000295% (heterogeneous) for epsilon=1e-5. The independent extended-time results do not represent TDSolve runs.

## 5. Analysis and figures

The final report is `Experiment_04_Numerical_Verification_Report.pdf`.

`Analysis/` contains the original baseline diagnostics, eight histories, scaling exponents, long-tolerance comparison, original temporal comparison, RHS-cutoff comparison, refined temporal comparison and refined spatial comparison. Additional files:

- `Critical_Time_Scaling.csv`: first-crossing t90 diagnostics and fitted time exponents, computed from existing histories.
- `Review_SHA256.csv`: byte count and SHA-256 of all 30 files in the supplied review archive. The manifest deliberately excludes the newly generated files and raw solutions.

`Figures/Exp04_Postprocess_20261223_231230/` contains the seven original figures and the corresponding independent-reference, scaling-order and refinement-order tables. Do not delete or replace the original plots.

`Figures/Report_Supplement/` contains the newly labelled version of Figure 2 (refined marker in legend) and Figure 8 (critical time scaling). Both are derived from existing CSVs, with no solver rerun.

The independent reference archive (`Experiment_04_Independent_Reference.zip`) and the original numerical workflow scripts should be preserved separately if already available. The local Downloads copies `exp04_refined_spatial.py` and `exp04_postprocess.py` can be copied into `Scripts/` for provenance; the first invokes the solver, so do not run it merely to check the final archive.

## 6. Read-only archival verification

From the experiment root, run:

```bash
python3 audit_exp04.py
```

This standard-library-only script checks SHA-256 against the supplied review package, reconciles the baseline histories with stored diagnostics, recomputes selected slopes and prints the inventory of local raw run directories. It also checks whether every discovered input directory has nonempty sol.dat, rad.dat and report files. It does not launch TDSolve, build software, write files, reparse every raw snapshot, or commit to Git. If it prints REVIEW, inspect filenames and data before publication; do not rerun simulations automatically.

## 7. Interpretation and limitations

The results support the nonlinear critical square-root stability estimate, the homogeneous asymptotic coefficient, and critical time scaling. Small transverse components B2, V and P coexist with a persistent healthy-cell shift along the equilibrium manifold. The experiment does not prove Theorem 2.5(3) for all admissible perturbations. Sampled extrema are not exact continuous suprema; the refined solver was not run across all four amplitudes; independent extended-time checks do not certify T=infinity; radial tests do not test angular perturbations.

The uploaded review archive did not contain the raw solutions, simulation inputs or logs; their full content was not re-audited while producing this report. Preserve the local originals. The eight histories and derived tables were reconciled, the source differences were checked, and the independent 2T summary was compared. No additional simulations were run during final report preparation.
