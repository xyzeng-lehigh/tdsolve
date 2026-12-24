#!/usr/bin/env python3
"""Read-only archive audit; no simulation, rebuild, or writes."""
import csv
import hashlib
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent
A = ROOT / "Analysis"
GROUPS = ("Homogeneous", "Heterogeneous")
EPS = (1e-2, 1e-3, 1e-4, 1e-5)
TIMES = (200, 650, 2000, 6500)

def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))

def require(flag, message):
    if not flag:
        raise ValueError(message)

def slope(x, y):
    a = [math.log(v) for v in x]
    b = [math.log(v) for v in y]
    am, bm = sum(a)/len(a), sum(b)/len(b)
    return sum((i-am)*(j-bm) for i,j in zip(a,b))/sum((i-am)**2 for i in a)

def time90(rows):
    loss = [0.5-float(r["B1_mean"]) for r in rows]
    target = 0.9*loss[-1]
    t = [float(r["time"]) for r in rows]
    for i in range(1,len(t)):
        if loss[i] >= target and loss[i-1] < target:
            return t[i-1]+(t[i]-t[i-1])*(target-loss[i-1])/(loss[i]-loss[i-1])
    raise ValueError("No 90 percent crossing")

def digest(path):
    d=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):
            d.update(block)
    return d.hexdigest()

def check_tables():
    base={(r["Group"],float(r["Epsilon"])):r for r in read(A/"Baseline_8_Runs_Diagnostics.csv")}
    require(len(base)==8,"Expected 8 baseline runs")
    for g in GROUPS:
        losses, excursions, t90s = [], [], []
        for e,T in zip(EPS,TIMES):
            r=base[g,e]
            label=f"{e:.0e}".replace("e-0","e-")
            h=read(A/f"{g}_eps_{label}_History.csv")
            require(all(math.isfinite(float(v)) for x in h for v in x.values()), f"{g} {label}: non-finite history")
            t=[float(x["time"]) for x in h]
            require(t[0]==0 and abs(t[-1]-T)<1e-6 and all(b>=a for a,b in zip(t,t[1:])),f"{g} {label}: time mismatch")
            require(len(h)==int(float(r["Snapshots"])),f"{g} {label}: snapshot mismatch")
            z=h[-1]
            tests={"Mean_Displacement":0.5-float(z["B1_mean"]),"Maximum_Displacement":0.5-float(z["B1_min"]),"Maximum_Excursion":max(float(x["excursion"]) for x in h),"Final_B2_Max":float(z["B2_max"]),"Final_V_Max":float(z["V_max"]),"Final_P_Max":float(z["P_max"])}
            for key,val in tests.items():
                require(math.isclose(float(r[key]),val,rel_tol=1e-8,abs_tol=1e-13),f"{g} {label}: {key} mismatch")
            losses.append(tests["Mean_Displacement"]); excursions.append(tests["Maximum_Excursion"]); t90s.append(time90(h))
            print(f"PASS {g:13s} eps={e:.0e}  T={T:4d}  t90={t90s[-1]:9.3f}")
        print(f"  mean slope={slope(EPS,losses):.9f}; excursion slope={slope(EPS,excursions):.9f}; time90 slope={slope(EPS,t90s):.9f}")
    for g in GROUPS:
        for name,key,levels in [("Refined_Temporal_Comparison.csv","dt",[.01,.005,.0025]),("Refined_Spatial_Comparison.csv","Nx",[100,200,400])]:
            rows={float(r[key]):float(r["Mean_Displacement"]) for r in read(A/name) if r["Group"]==g}
            v=[rows[k] for k in levels]
            p=math.log2(abs(v[0]-v[1])/abs(v[1]-v[2]))
            note=" (uniform case, not diagnostic)" if key=="Nx" and g=="Homogeneous" else ""
            print(f"  {g} {key}: mean-displacement observed p={p:.6f}{note}")

def check_raw_inventory():
    print("\nRaw local inventory (existence/nonempty only; not full raw-snapshot validation):")
    groups=[ROOT/"Homogeneous",ROOT/"Heterogeneous",ROOT/"Resolution"]
    dirs=sorted({p.parent for group in groups if group.is_dir() for p in group.rglob("input.hcl")})
    bad=[]
    for p in dirs:
        missing=[name for name in ("sol.dat","rad.dat","report") if not (p/name).is_file() or (p/name).stat().st_size==0]
        if missing:
            bad.append((p.relative_to(ROOT),missing))
    print(f"Input directories: {len(dirs)}; complete nonempty file sets: {len(dirs)-len(bad)}")
    for p,missing in bad: print(f"  REVIEW {p}: missing/empty {', '.join(missing)}")
    if not dirs: print("  NOTE: No raw run directories found. The review-only bundle intentionally omits raw runs.")
    elif len(dirs)<27: print("  NOTE: Fewer than the 27 documented TDSolve executions; inspect local layout before archival.")
    return len(dirs),bad

def main():
    manifest=read(A/"Review_SHA256.csv")
    failures=[]
    for r in manifest:
        path=ROOT/r["Path"]
        if not path.is_file(): failures.append((r["Path"],"missing"))
        elif path.stat().st_size!=int(r["Bytes"]) or digest(path)!=r["SHA256"]: failures.append((r["Path"],"content differs"))
    print(f"Review-file integrity: {len(manifest)-len(failures)}/{len(manifest)} identical")
    for path,why in failures: print(f"  REVIEW {path}: {why}")
    check_tables()
    n,bad=check_raw_inventory()
    if failures or bad or n<27:
        print("\nREVIEW REQUIRED: read the notes above; no files were changed.")
        return 2
    print("\nSUCCESS: Archive integrity, baseline table checks, and local file inventory passed. No TDSolve execution.")
    return 0

if __name__=="__main__":
    raise SystemExit(main())
