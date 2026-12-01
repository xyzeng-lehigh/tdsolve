# shichen_potassium — numerical study of the potassium model

Python scripts that run TDSolve's potassium model (`prob_id = 3`, `framework = 3`) with
the parameters of the paper *Well-posedness and stability of a reaction-diffusion model
for potassium-regulated viral dynamics* and analyse the output.

Nothing in TDSolve is changed. Everything lives in this folder: the scripts only write
input files in the format of `manual/doc/potassium.tex`, call `TumorDynRun` and read
`sol.dat`. Results are written to `runs/`, which Git ignores (see `.gitignore` here).

## Layout

| Path | Contents |
|---|---|
| `scripts/mu_study.py` | **Main tool.** Growth rate λ₊(μ) of each radial Neumann mode vs the theory of Sec. 2.5 (Thm 2.9) |
| `scripts/tdplot.py` | Plots and tables for any run: profiles, integrals, max/min, space-time map, fitted rates |
| `scripts/sweep_gamma.py` | Varies γ₃ (virus decay) and γ₄ (potassium decay), everything else fixed |
| `scripts/modes_mu.py` | Older single-run mode analysis (slab, continuous modes); superseded by `mu_study.py` |
| `inputs/` | Hand-written example input files |
| `runs/` | Output of the scripts (not under version control) |

## Requirements

TDSolve built with `sh build_cmake.sh` in the top folder (this creates `TumorDynRun`
there; the scripts find it automatically, or set `TDS_EXE=/path/to/TumorDynRun`), and
Python 3 with numpy, scipy and matplotlib.

## Usage

Run the commands from this folder (`shichen_potassium/`).

```
# modes k = 0..8 of one run (disk of radius 1)
python3 scripts/mu_study.py modes  --dim 2 --R 1

# first non-constant mode for several domain radii
python3 scripts/mu_study.py radius --dim 2 --R-list 0.2 0.25 0.3 0.4 0.6 1 2

# other parameters, in the notation of the paper
python3 scripts/mu_study.py modes --dim 3 --b 6 --gamma3 2 --d3 0.05

# gamma3 / gamma4 study
python3 scripts/sweep_gamma.py

# plots of a single run (any folder with input.hcl and sol.dat)
python3 scripts/tdplot.py run runs/mu_study/modes_dim2_R1 --fit 2 10
```

`python3 scripts/mu_study.py -h` lists all options and the parameter mapping.

## Parameter mapping (paper → input file)

| Paper | Input file |
|---|---|
| θ (infection rate) | `B1/grow_neg_virus` (`B1/grow_block = 1`) |
| δ | `B2/grow_neg` (`B2/grow_block = 0`) |
| b | `V/burst` (`V/burst_block = 1`) |
| a | `P/burst` |
| d₃, γ₃ | `V/diffusion`, `V/grow_neg` |
| d₄, γ₄ | `P/diffusion`, `P/grow_neg` |
| h(p) = 1/(1+e^{κ(p−φₛ)}) | `P/slope = κ/2`, `P/threshold = φₛ` |
| c₀ | `theta` (outside the block; no `ie_ratio`, so ρ = 1) |
| no time delay | `global/enable_delay = 0` |

The code stores B₁, B₂, B₃ as fractions; the paper's densities are c₀ times these.
Note that the code's `theta` is the cell density c₀, not the paper's infection rate θ.

## Numerical notes

* TDSolve's initial condition is fixed: φ₁ = c₀, φ₂ = φ₄ = 0, and N_V viruses in the
  innermost mesh interval. This point source excites every mode.
* The solution is projected onto the eigenvectors of TDSolve's own discrete radial
  Laplacian, so the modes separate exactly; the discrete eigenvalues differ from the exact
  ones by O(Δr²), and backward Euler changes a rate λ to −ln(1−λΔt)/Δt.
* The perturbation must stay linear and above the solver's absolute tolerances (a Newton
  step is skipped below a residual of 1e-12): `mu_study.py` uses N_V = 1e-9 with
  `newton_tol = 1e-14` if R₀ > 1, and N_V = 1e-5 if R₀ ≤ 1.
* Radially symmetric modes: disk J₀(z r/R) with J₀′(z) = 0 (z₁ ≈ 3.8317), ball
  sin(z r/R)/(z r/R) with tan z = z (z₁ ≈ 4.4934). The values 1.8412 and 2.0816 on p. 15
  of the paper belong to non-radial modes.
