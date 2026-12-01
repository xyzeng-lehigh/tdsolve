#!/usr/bin/env python3
"""tdplot.py - plots and data for TDSolve potassium-model runs.

Works on the output of TumorDynRun (sol.dat) without touching the TDSolve code.
Each run lives in its own folder that holds input.hcl and sol.dat.

Usage
-----
  One run (writes figures and a CSV into <run>/figs/):
    python3 tdplot.py run <run_dir> [--times 0 100 400] [--paper-units] [--fit T0 T1]

  Several runs side by side (e.g. a parameter sweep):
    python3 tdplot.py compare <run_dir1> <run_dir2> ... [--var V] [--labels ...]
                      [--out compare.png] [--fit T0 T1] [--paper-units]

What is computed
----------------
  * Profiles of B1, B2, B3, P, V at chosen output times.
  * Integrals over the domain, int_Omega u dx, with the exact cell volumes of the
    radial mesh: dimension 1 -> 2 dr (the slab [-R, R]), 2 -> 2 pi r dr (disk),
    3 -> 4 pi r^2 dr (ball). "dimension" is read from input.hcl (default 3,
    as in TDSolve).
  * max and min over the domain (their gap shows convergence to a constant).
  * Infection front: the largest r where B1 <= 0.5 (NaN if there is none).
  * --fit T0 T1: exponential rate d/dt log(int u dx) fitted on [T0, T1].
  * --paper-units: B_i are multiplied by c0 = theta*rho/(1+rho) (theta if
    ie_ratio is absent), i.e. cell densities as in the paper instead of fractions.

Only the times written to sol.dat are available; set Tfreq small in input.hcl
for smooth time curves.
"""
import argparse
import csv
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

VARS = ["B1", "B2", "B3", "P", "V"]
COL = {"B1": 1, "B2": 2, "B3": 3, "P": 5, "V": 6}
# categorical slots (fixed order) and line styles as a second encoding
CAT = ["#257de0", "#f47230", "#00b894"]
STYLE = ["-", "--", ":"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"

plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
    "axes.spines.right": False, "lines.linewidth": 1.8, "legend.frameon": False,
    "figure.dpi": 150, "savefig.bbox": "tight",
    "figure.constrained_layout.use": True, "axes.formatter.useoffset": False,
    "axes.formatter.limits": (-3, 4),
})


# ---------------------------------------------------------------- reading
def read_input(path):
    """name = value pairs of input.hcl, including those inside the blocks."""
    pars, block = {}, []
    if not os.path.exists(path):
        return pars
    for line in open(path):
        line = line.split("//")[0].split("#")[0].strip()
        if not line:
            continue
        tok = line.replace("=", " ").replace(":", " ").split()
        if len(tok) == 1:
            block = block[:-1] if tok[0] == "end" else block + [tok[0]]
            continue
        key = "/".join(block[1:] + [tok[0]]) if block else tok[0]
        try:
            pars[key] = float(tok[1])
        except ValueError:
            pars[key] = tok[1]
    return pars


def read_sol(path):
    """Returns times, cell centres, cell faces and data[n] (Nx x 7 array)."""
    lines = [l.split() for l in open(path).read().splitlines()]
    times, data, i, xc, xf = [], [], 1, None, None
    while i < len(lines):
        if len(lines[i]) < 5:
            i += 1
            continue
        t, nx = float(lines[i][0]), int(lines[i][3])
        block = np.array([[float(v) for v in lines[i + 1 + j]] for j in range(nx)])
        xf = np.array([float(lines[i + 1 + nx + j][0]) for j in range(nx + 1)])
        if not times or t != times[-1]:          # final time is written twice
            times.append(t)
            data.append(block)
        xc = block[:, 0]
        i += 2 + 2 * nx
    return np.array(times), xc, xf, data


class Run:
    def __init__(self, folder, paper_units=False):
        self.folder = folder
        self.name = os.path.basename(os.path.normpath(folder))
        self.par = read_input(os.path.join(folder, "input.hcl"))
        sol = os.path.join(folder, self.par.get("outputDataFile", "sol.dat"))
        if not os.path.exists(sol):
            sys.exit(f"no solution file {sol}")
        self.t, self.r, rf, data = read_sol(sol)
        self.dim = int(self.par.get("dimension", 3))
        omega = {1: 2.0, 2: np.pi, 3: 4.0 * np.pi / 3.0}[self.dim]
        self.vol = omega * (rf[1:] ** self.dim - rf[:-1] ** self.dim)
        theta = self.par.get("theta", 1.0)
        rho = self.par.get("global/ie_ratio")
        self.c0 = theta * rho / (1 + rho) if rho is not None else theta
        scale = self.c0 if paper_units else 1.0
        self.u = {v: np.array([d[:, COL[v]] for d in data]) * (scale if v[0] == "B" else 1.0)
                  for v in VARS}
        self.paper_units = paper_units

    def integral(self, v):
        return self.u[v] @ self.vol

    def front(self):
        b1 = self.u["B1"] / (self.c0 if self.paper_units else 1.0)
        out = []
        for row in b1:
            idx = np.where(row <= 0.5)[0]
            out.append(self.r[idx[-1]] if len(idx) else np.nan)
        return np.array(out)


def fit_rate(t, y, t0, t1):
    m = (t >= t0) & (t <= t1) & (y > 0)
    if m.sum() < 2:
        return np.nan
    return np.polyfit(t[m], np.log(y[m]), 1)[0]


# ---------------------------------------------------------------- one run
def plot_run(run, times, fit):
    out = os.path.join(run.folder, "figs")
    os.makedirs(out, exist_ok=True)
    unit = " (density)" if run.paper_units else " (fraction)"
    if not times:
        times = list(run.t[np.linspace(0, len(run.t) - 1, min(5, len(run.t))).astype(int)])
    sel = [int(np.argmin(abs(run.t - tt))) for tt in times]
    shades = plt.cm.Blues(np.linspace(0.35, 0.95, len(sel)))

    # 1. profiles
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    n = sel[-1]
    for k, v in enumerate(["B1", "B2", "B3"]):
        ax[0].plot(run.r, run.u[v][n], STYLE[k], color=CAT[k], label=v)
    ax[0].set(title=f"Cells at t = {run.t[n]:g}", xlabel="r", ylabel="B" + unit)
    ax[0].legend()
    for a, v in zip(ax[1:], ["P", "V"]):
        for s, n in zip(shades, sel):
            y = run.u[v][n]
            a.plot(run.r, np.where(y > 0, y, np.nan), color=s, label=f"t = {run.t[n]:g}")
        a.set(title=v, xlabel="r", yscale="log")
    ax[2].legend(fontsize=8)
    fig.savefig(os.path.join(out, "profiles.png"))
    plt.close(fig)

    # 2. integrals over the domain (small multiples, one scale each)
    fig, ax = plt.subplots(1, 4, figsize=(15, 3.4))
    for a, v in zip(ax, ["B1", "B2", "P", "V"]):
        y = run.integral(v)
        a.plot(run.t, y, color=CAT[0], marker="o" if len(run.t) < 30 else None, ms=3)
        a.set(title=f"∫ {v} dx", xlabel="t")
        if v in ("B2", "V") and np.all(y[1:] > 0):
            a.set_yscale("log")
    fig.savefig(os.path.join(out, "integrals.png"))
    plt.close(fig)

    # 3. max / min over the domain
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.4))
    for a, v in zip(ax, ["B2", "P", "V"]):
        a.plot(run.t, run.u[v].max(1), color=CAT[0], label="max")
        a.plot(run.t, run.u[v].min(1), "--", color=CAT[1], label="min")
        a.set(title=f"max / min of {v}", xlabel="t")
    ax[0].legend()
    fig.savefig(os.path.join(out, "maxmin.png"))
    plt.close(fig)

    # 4. space-time map of B2 and the infection front
    if len(run.t) >= 10:
        fig, ax = plt.subplots(figsize=(6.5, 4))
        pc = ax.pcolormesh(run.r, run.t, run.u["B2"], shading="nearest", cmap="Blues")
        fig.colorbar(pc, ax=ax, label="B2" + unit)
        fr = run.front()
        if np.isfinite(fr).any():
            ax.plot(fr, run.t, color=CAT[1], label="front (B1 = 0.5)")
            ax.legend(loc="lower right")
        ax.set(xlabel="r", ylabel="t", title="Infected cells B2(r, t)")
        ax.grid(False)
        fig.savefig(os.path.join(out, "spacetime_B2.png"))
        plt.close(fig)

    # CSV of the time series
    front = run.front()
    with open(os.path.join(out, "timeseries.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["t"] + [f"int_{v}" for v in VARS] +
                   [f"{s}_{v}" for v in ("B2", "P", "V") for s in ("max", "min")] + ["front_r"])
        for n in range(len(run.t)):
            w.writerow([run.t[n]] + [run.integral(v)[n] for v in VARS] +
                       [g(run.u[v][n]) for v in ("B2", "P", "V") for g in (np.max, np.min)] +
                       [front[n]])

    print(f"{run.name}: dimension {run.dim}, Nx {len(run.r)}, {len(run.t)} output times "
          f"{run.t[0]:g} .. {run.t[-1]:g}, c0 = {run.c0:g}")
    if len(run.t) < 10:
        print("  note: few output times - set Tfreq smaller for smooth time curves"
              " (spacetime_B2.png needs at least 10)")
    print(f"  1 - B1 - B2 - B3: max |.| = {np.abs(1 - sum(run.u[v] for v in ('B1','B2','B3')) / (run.c0 if run.paper_units else 1)).max():.1e}")
    if fit:
        for v in ("B2", "V", "P"):
            print(f"  fitted rate of int {v} on [{fit[0]:g}, {fit[1]:g}]: "
                  f"{fit_rate(run.t, run.integral(v), *fit):.6g}")
    print(f"  written to {out}/: profiles.png integrals.png maxmin.png spacetime_B2.png timeseries.csv")


# ---------------------------------------------------------------- several runs
def plot_compare(runs, var, labels, outfile, fit):
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    if len(runs) <= 3:
        colors, styles = CAT[:len(runs)], STYLE[:len(runs)]
    else:  # ordered sweep: one hue, light -> dark
        colors, styles = plt.cm.Blues(np.linspace(0.35, 0.95, len(runs))), ["-"] * len(runs)
    for run, lab, c, s in zip(runs, labels, colors, styles):
        y = run.integral(var)
        ax[0].plot(run.t, np.where(y > 0, y, np.nan), s, color=c, label=lab)
        ax[1].plot(run.r, run.u[var][-1], s, color=c, label=lab)
        msg = f"{lab}: int {var} at t = {run.t[-1]:g} is {y[-1]:.6g}"
        if fit:
            msg += f", fitted rate on [{fit[0]:g}, {fit[1]:g}] = {fit_rate(run.t, y, *fit):.6g}"
        print(msg)
    ax[0].set(title=f"∫ {var} dx", xlabel="t", yscale="log" if var in ("B2", "V") else "linear")
    ax[1].set(title=f"{var} at the final time", xlabel="r")
    ax[0].legend(fontsize=8)
    fig.savefig(outfile)
    plt.close(fig)
    print(f"written to {outfile}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("run")
    a.add_argument("folder")
    a.add_argument("--times", type=float, nargs="*")
    a.add_argument("--fit", type=float, nargs=2)
    a.add_argument("--paper-units", action="store_true")
    b = sub.add_parser("compare")
    b.add_argument("folders", nargs="+")
    b.add_argument("--var", default="V", choices=VARS)
    b.add_argument("--labels", nargs="*")
    b.add_argument("--out", default="compare.png")
    b.add_argument("--fit", type=float, nargs=2)
    b.add_argument("--paper-units", action="store_true")
    args = p.parse_args()

    if args.cmd == "run":
        plot_run(Run(args.folder, args.paper_units), args.times, args.fit)
    else:
        runs = [Run(f, args.paper_units) for f in args.folders]
        labels = args.labels or [r.name for r in runs]
        plot_compare(runs, args.var, labels, args.out, args.fit)


if __name__ == "__main__":
    main()
