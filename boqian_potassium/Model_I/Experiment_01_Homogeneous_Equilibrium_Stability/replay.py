"""Rerun selected archived input files with a supplied compatible TDSolve binary.
Creates a new output directory; never overwrites archived data.
Usage: python replay.py --solver /absolute/path/TumorDynRun --output /new/output/dir
Optional: --include-modes (legacy radial-mode seeds; not part of Example 1).
"""
from pathlib import Path
import argparse, shutil, subprocess, sys
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--solver',required=True,type=Path);p.add_argument('--output',required=True,type=Path);p.add_argument('--include-modes',action='store_true');args=p.parse_args()
root=Path(__file__).resolve().parent; solver=args.solver.expanduser().resolve(strict=True); out=args.output.expanduser().resolve();
if out.exists() or root in out.parents or out==root:sys.exit('Choose a new output directory outside the archive.')
if not solver.is_file():sys.exit('Solver must be a file.')
inputs=sorted(root.rglob('input.hcl'));inputs=[f for f in inputs if args.include_modes or not str(f.relative_to(root)).startswith('08_')]
out.mkdir(parents=True)
for f in inputs:
 run=out/f.parent.relative_to(root);run.mkdir(parents=True);shutil.copy2(f,run/'input.hcl');
 with (run/'report').open('w') as log:r=subprocess.run([str(solver),'-i','input.hcl'],cwd=run,stdout=log,stderr=subprocess.STDOUT)
 print(run, 'exit code:',r.returncode,flush=True)
 if r.returncode not in (0,1) or not (run/'sol.dat').is_file() or not (run/'rad.dat').is_file():sys.exit('Run incomplete; inspect the report. Existing output is retained.')
print('Runs generated. Validate final times, data and solver status before interpreting results.')
