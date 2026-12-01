#!/usr/bin/env python3
"""sweep_gamma.py - vary gamma3 (virus decay) and gamma4 (potassium decay) of
the potassium model (paper Section 2), everything else fixed.

  python3 sweep_gamma.py [--out ../runs/gamma_sweep] [--exe <path to TumorDynRun>]

Needs tdplot.py in the same folder. Each run gets its own sub-folder with
input.hcl and sol.dat; figures and a summary table go to the output folder.

Fixed parameters (code units, ie_ratio absent -> rho = 1, c0 = theta = 1):
  paper theta (B1/grow_neg_virus) = 1, delta = 1, a = 1, b = 4, d3 = d4 = 0.01,
  slab [0, 1] (dimension 1), Nx = 100, dt = 0.02, T = 150.

Experiment A: gamma3 varied, gamma4 = 0.5, P_s = 25 (P never comes close, so
  h = h0 ~ 1). Theory (Thm 2.9): R0 = b h0^2 / (gamma3 + h0) and the integrals
  of B2 and V grow at lambda+ = -(delta+q)/2 + sqrt((delta-q)^2 + 4 b delta h0^2)/2,
  q = gamma3 + h0; threshold R0 = 1 at gamma3* = h0 (b h0 - 1) = 3.
Experiment B: gamma4 varied, gamma3 = 1 (R0 = 2), P_s = 0.5, k = 10 (blocking
  switches on when P exceeds 0.5; P <= a delta c0 / gamma4 by (2.25)).
  Theory: gamma4 does not enter the linearization, so the initial growth rate
  is the same for every gamma4; the final state is not.
"""
import argparse
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tdplot  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402  (style set by tdplot)

TEMPLATE = """prob_id   = 3
framework = 3
dimension = 1
r_0       = 1.0
theta     = 1.0
potassium
  global
    enable_delay = 0.0
  end
  B1
    grow_neg_virus = 1.0
    grow_block     = 1.0
  end
  B2
    grow_neg   = 1.0
    grow_block = 0.0
  end
  P
    grow_neg  = {g4}
    diffusion = 0.01
    slope     = {k}
    threshold = {Ps}
    burst     = 1.0
  end
  V
    grow_neg    = {g3}
    diffusion   = 0.01
    init_num    = 1.0e-5
    burst       = {b}
    burst_block = 1.0
  end
end
Nx = 100
Tinit = 0.0
Tterm = {T}
dt_init = {dt}
dt_max = {dt}
dt_min = {dt}
dt_growth = 1.0
max_iter = 10000000
assemble = 1
time_method = 0
newton_iter = 100
newton_tol = 1.0e-10
lsysType = DIR
lsysPrint = 0
newton_display = 0
silence_screen = 1
Tfreq = 0.5
outputDataFile = sol.dat
radiusDataFile = rad.dat
"""
B, DT, T = 4.0, 0.02, 150.0



def find_exe():
    """TumorDynRun: $TDS_EXE, else the TDSolve top folder above this script
    (the script lives in <TDSolve>/shichen_potassium/scripts/), else ~/tdsolve."""
    if os.environ.get("TDS_EXE"):
        return os.environ["TDS_EXE"]
    d = os.path.dirname(os.path.abspath(__file__))
    for _ in range(4):
        d = os.path.dirname(d)
        for name in ("TumorDynRun", os.path.join("build", "TumorDynRun")):
            if os.path.exists(os.path.join(d, name)):
                return os.path.join(d, name)
    return os.path.expanduser("~/tdsolve/TumorDynRun")

def h0(k, Ps):
    return 1.0 - 1.0 / (1.0 + np.exp(2.0 * k * Ps))


def lam_plus(g3, k, Ps, b=B, delta=1.0, theta=1.0, a=1.0):
    h = h0(k, Ps)
    q = g3 + theta * h * a
    return -(delta + q) / 2 + 0.5 * np.sqrt((delta - q) ** 2 + 4 * b * delta * theta * h * h * a)


def run_case(exe, folder, **p):
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, "input.hcl"), "w") as f:
        f.write(TEMPLATE.format(T=T, dt=DT, b=B, **p))
    with open(os.path.join(folder, "report"), "w") as rep:
        subprocess.run([exe, "-i", "input.hcl"], cwd=folder, stdout=rep, stderr=subprocess.STDOUT)
    run = tdplot.Run(folder)
    if abs(run.t[-1] - T) > 1e-8:
        sys.exit(f"{folder}: run stopped at t = {run.t[-1]}, see {folder}/report")
    return run


def linear_rate(run):
    """Growth rate of int(B2 + V) while the total of B1 is still essentially
    undepleted (by less than 0.1 %) and the values are well above the solver
    tolerance (the Newton iteration stops at an absolute residual of 1e-12)."""
    y = run.integral("B2") + run.integral("V")
    b1 = run.integral("B1")
    lin = (run.t >= 2) & (1 - b1 / b1[0] < 1e-3) & (y > 1e-8)
    idx = np.where(lin)[0]
    if len(idx) < 4:
        return np.nan, (np.nan, np.nan)
    idx = idx[: np.argmax(np.diff(idx) > 1) + 1] if np.any(np.diff(idx) > 1) else idx
    t0, t1 = run.t[idx[0]], min(run.t[idx[-1]], 20.0)
    return tdplot.fit_rate(run.t, y, t0, t1), (t0, t1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=find_exe())
    ap.add_argument("--out", default=os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "runs", "gamma_sweep")))
    args = ap.parse_args()
    out = args.out
    os.makedirs(out, exist_ok=True)
    rows = []

    # ---------------- Experiment A: gamma3
    kA, PsA, g4A = 4.0, 25.0, 0.5
    g3s = [0.0, 1.0, 2.0, 2.5, 3.5, 4.0, 6.0]
    resA = []
    for g3 in g3s:
        run = run_case(args.exe, os.path.join(out, f"A_g3_{g3:g}"), g3=g3, g4=g4A, k=kA, Ps=PsA)
        rate, win = linear_rate(run)
        surv = run.integral("B1")[-1] / run.integral("B1")[0]
        R0 = B * h0(kA, PsA) ** 2 / (g3 + h0(kA, PsA))
        resA.append((g3, R0, rate, lam_plus(g3, kA, PsA), surv, run))
        rows.append(["A", g3, g4A, R0, lam_plus(g3, kA, PsA), rate, f"[{win[0]:g},{win[1]:g}]", surv])

    # ---------------- Experiment B: gamma4
    kB, PsB, g3B = 10.0, 0.5, 1.0
    g4s = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0]
    resB = []
    for g4 in g4s:
        run = run_case(args.exe, os.path.join(out, f"B_g4_{g4:g}"), g3=g3B, g4=g4, k=kB, Ps=PsB)
        rate, win = linear_rate(run)
        surv = run.integral("B1")[-1] / run.integral("B1")[0]
        R0 = B * h0(kB, PsB) ** 2 / (g3B + h0(kB, PsB))
        resB.append((g4, rate, surv, run))
        rows.append(["B", g3B, g4, R0, lam_plus(g3B, kB, PsB), rate, f"[{win[0]:g},{win[1]:g}]", surv])

    # ---------------- table
    head = ["exp", "gamma3", "gamma4", "R0", "lambda+ theory", "rate measured", "fit window", "B1 surviving"]
    with open(os.path.join(out, "summary.csv"), "w") as f:
        f.write(",".join(head) + "\n")
        for r in rows:
            f.write(",".join(str(v) for v in r) + "\n")
    print(f"{'exp':>3} {'g3':>5} {'g4':>5} {'R0':>6} {'lam+':>9} {'measured':>9} {'window':>10} {'B1 surv':>8}")
    for r in rows:
        print(f"{r[0]:>3} {r[1]:5g} {r[2]:5g} {r[3]:6.3f} {r[4]:9.5f} {r[5]:9.5f} {r[6]:>10} {r[7]:8.4f}")

    # ---------------- figure A
    c = tdplot.CAT
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    gg = np.linspace(0, 6.5, 200)
    ax[0].plot(gg, lam_plus(gg, kA, PsA), color=c[0], label="theory λ₊(γ₃) (Thm 2.9)")
    ax[0].plot([r[0] for r in resA], [r[2] for r in resA], "o", color=c[1], ms=7,
               mec="white", mew=1.5, label="TDSolve")
    gs = h0(kA, PsA) * (B * h0(kA, PsA) - 1)
    for a in ax:
        a.axvline(gs, color=tdplot.INK2, lw=1, ls="--")
    ax[0].axhline(0, color=tdplot.INK2, lw=0.8)
    ax[0].annotate("R₀ = 1", (gs, ax[0].get_ylim()[1]), xytext=(4, -12),
                   textcoords="offset points", color=tdplot.INK2, fontsize=9)
    ax[0].set(xlabel="γ₃ (virus decay)", ylabel="initial growth rate", title="Growth rate vs γ₃")
    ax[0].legend(loc="lower left")
    ax[1].plot([r[0] for r in resA], [r[4] for r in resA], "o-", color=c[0], ms=6, mec="white", mew=1.5)
    ax[1].set(xlabel="γ₃ (virus decay)", ylabel=f"∫B1(T) / ∫B1(0)", ylim=(-0.03, 1.05),
              title=f"Uninfected cells left at T = {T:g}")
    fig.savefig(os.path.join(out, "expA_gamma3.png"))
    plt.close(fig)

    # ---------------- figure B
    fig, ax = plt.subplots(1, 3, figsize=(15, 3.8))
    shades = plt.cm.Blues(np.linspace(0.35, 0.95, len(resB)))
    for (g4, rate, surv, run), s in zip(resB, shades):
        y = run.integral("B2")
        ax[0].plot(run.t, np.where(y > 0, y, np.nan), color=s, label=f"γ₄ = {g4:g}")
        ax[1].plot(run.t, run.u["P"].max(1), color=s, label=f"γ₄ = {g4:g}")
    tt = np.linspace(0, 12, 50)
    y0 = resB[0][3].integral("B2")
    i5 = int(np.argmin(abs(resB[0][3].t - 5)))
    ax[0].plot(tt, y0[i5] * np.exp(lam_plus(g3B, kB, PsB) * (tt - 5)), ":", color=c[1], lw=2,
               label="slope λ₊ (theory)")
    ax[0].set(yscale="log", xlabel="t", title="∫B2 dx (log)", xlim=(0, 60))
    ax[0].legend(fontsize=8)
    ax[1].axhline(PsB, color=c[1], lw=1, ls="--")
    ax[1].annotate("threshold Pₛ", (60, PsB), xytext=(-70, 4), textcoords="offset points",
                   color=tdplot.INK2, fontsize=9)
    ax[1].set(xlabel="t", title="max P", xlim=(0, 60))
    ax[2].plot([r[0] for r in resB], [r[2] for r in resB], "o-", color=c[0], ms=6, mec="white", mew=1.5)
    ax[2].set(xlabel="γ₄ (potassium decay)", ylabel="∫B1(T) / ∫B1(0)", ylim=(-0.03, 1.05),
              title=f"Uninfected cells left at T = {T:g}")
    fig.savefig(os.path.join(out, "expB_gamma4.png"))
    plt.close(fig)
    print(f"figures and summary.csv written to {out}/")


if __name__ == "__main__":
    main()
