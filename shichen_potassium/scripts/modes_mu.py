#!/usr/bin/env python3
"""modes_mu.py - growth rate of each Neumann eigenmode, lambda+(mu_k), measured
from ONE TDSolve run of the potassium model (paper Section 2.5, Thm 2.9 and the
remark that lambda+(mu) decreases in mu).

  python3 modes_mu.py <run_dir> [--kmax 8] [--out modes_mu.png]

Idea: near B1 = 1, B2 = P = V = 0 the linearized system decouples into Neumann
modes psi_k: the projections  Y_k(t) = int (B2 + V) psi_k dx  evolve with the
2x2 matrix  [[-delta, beta h0], [rho b theta_e delta h0, -(gamma3 + beta theta_e h0 + d3 mu_k)]]
(code units), so log|Y_k| grows at lambda+(mu_k). The point source of the
initial condition excites every mode. The fit uses the window in which the
total of B1 has dropped by less than 0.1 % (linear regime) and |Y_k| > 1e-11.

Use a SMALL perturbation (V/init_num = 1e-7, Tterm ~ 12, Tfreq = 0.5): with
init_num = 1e-5 the nonlinear terms already shift the rates of the decaying
high modes by a few percent. The remaining difference to the theory, about
lambda^2 dt / 2, is the error of the backward Euler method.

Radially symmetric modes on [0, R] (the code only has radial solutions):
  dimension 1: psi_k = cos(z r/R),             z = k pi
  dimension 2: psi_k = J0(z r/R),               J0'(z) = 0  (z = 0, 3.8317, 7.0156, ...)
  dimension 3: psi_k = sin(z r/R)/(z r/R),      tan z = z   (z = 0, 4.4934, 7.7253, ...)
  and mu_k = (z/R)^2.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tdplot  # noqa: E402
YMIN = 1e-11
import matplotlib.pyplot as plt  # noqa: E402


def radial_zeros(dim, kmax):
    if dim == 1:
        return np.arange(kmax + 1) * np.pi
    from scipy.special import jn_zeros
    from scipy.optimize import brentq
    if dim == 2:
        return np.concatenate([[0.0], jn_zeros(1, kmax)])
    z = [0.0]
    for n in range(1, kmax + 1):   # tan z = z has one root in (n pi, n pi + pi/2)
        z.append(brentq(lambda x: np.tan(x) - x, n * np.pi + 1e-9, n * np.pi + np.pi / 2 - 1e-9))
    return np.array(z)


def psi(dim, z, x):
    if z == 0:
        return np.ones_like(x)
    if dim == 1:
        return np.cos(z * x)
    if dim == 2:
        from scipy.special import j0
        return j0(z * x)
    return np.sin(z * x) / (z * x)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("--kmax", type=int, default=8)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    run = tdplot.Run(args.folder)
    p = run.par
    R = p.get("r_0", 1.0)
    rho = p.get("global/ie_ratio", 1.0)
    beta, delta = p["B1/grow_neg_virus"], p["B2/grow_neg"]
    g3, d3, bV = p.get("V/grow_neg", 0.0), p.get("V/diffusion", 0.0), p["V/burst"]
    k, Ps = p.get("P/slope", 0.0), p.get("P/threshold", 0.0)
    c1 = p.get("B1/grow_block", 1.0)
    cV = p.get("V/burst_block", 0.0)
    if p.get("global/enable_delay", 0.0) != 0 or p.get("B2/grow_block", 0.0) != 0:
        sys.exit("this analysis is for enable_delay = 0 and B2/grow_block = 0")
    H = 1.0 / (1.0 + np.exp(-2.0 * k * (0.0 - Ps))) if k > 0 else 0.0
    h1, hv = 1 - c1 * H, 1 - cV * H        # blocking factors at P = 0
    th = run.c0                             # theta_e

    def lam_plus(mu):
        A = np.array([[-delta, beta * h1],
                      [rho * bV * th * delta * hv, -(g3 + beta * th * h1 + d3 * mu)]])
        return np.max(np.linalg.eigvals(A).real)

    x = run.r / R
    zs = radial_zeros(run.dim, args.kmax)
    b1 = run.integral("B1")
    lin = (run.t >= 2) & (1 - b1 / b1[0] < 1e-3)
    print(f"{run.name}: dimension {run.dim}, R = {R:g}, d3 = {d3:g}, Nx = {len(x)}; "
          f"linear window t in [{run.t[lin][0]:g}, {run.t[lin][-1]:g}]")
    print(f"{'k':>3} {'mu_k':>10} {'d3*mu_k':>8} {'lambda+ theory':>15} {'measured':>10} {'diff':>9}")
    res = []
    for kk, z in enumerate(zs):
        ps = psi(run.dim, z, x)
        ps = ps / np.sqrt((ps * ps) @ run.vol)            # normalized mode
        Y = (run.u["B2"] + run.u["V"]) @ (ps * run.vol)
        m = lin & (np.abs(Y) > YMIN)
        if m.sum() < 4:
            print(f"{kk:3d}  (too few points in the linear window)")
            continue
        rate = np.polyfit(run.t[m], np.log(np.abs(Y[m])), 1)[0]
        mu = (z / R) ** 2
        res.append((kk, mu, lam_plus(mu), rate))
        print(f"{kk:3d} {mu:10.4g} {d3*mu:8.4g} {lam_plus(mu):15.6f} {rate:10.6f} {rate-lam_plus(mu):9.2e}")

    c = tdplot.CAT
    fig, ax = plt.subplots(figsize=(6.5, 4))
    mus = np.linspace(0, max(r[1] for r in res) * 1.05, 300)
    ax.plot(mus, [lam_plus(m) for m in mus], color=c[0], label="theory λ₊(μ)")
    ax.plot([r[1] for r in res], [r[3] for r in res], "o", color=c[1], ms=7, mec="white", mew=1.5,
            label="TDSolve, mode k")
    for kk, mu, _, rate in res:
        ax.annotate(f"k={kk}", (mu, rate), xytext=(5, 5), textcoords="offset points",
                    fontsize=8, color=tdplot.INK2)
    ax.axhline(0, color=tdplot.INK2, lw=0.8)
    ax.set(xlabel="Neumann eigenvalue μ", ylabel="growth rate",
           title=f"Growth rate of mode k (dimension {run.dim}, d₃ = {d3:g})")
    ax.legend()
    out = args.out or os.path.join(args.folder, "modes_mu.png")
    fig.savefig(out)
    print(f"written to {out}")


if __name__ == "__main__":
    main()
