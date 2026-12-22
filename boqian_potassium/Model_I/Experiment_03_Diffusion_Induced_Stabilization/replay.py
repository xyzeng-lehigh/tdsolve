"""Replay 21 archived configurations in a fresh external directory; compare bytes."""
import argparse,hashlib,shutil,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def sha(p):
    with p.open('rb') as f:
        h=hashlib.sha256()
        for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--solver',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    solver=a.solver.resolve();out=a.output.resolve();assert solver.is_file();assert not out.is_relative_to(ROOT),'Use a directory outside the archive'
    inputs=sorted(ROOT.rglob('input.hcl'));assert len(inputs)==21;out.mkdir(parents=True,exist_ok=False)
    runs=files=0
    for inp in inputs:
        rel=inp.parent.relative_to(ROOT);dst=out/rel;dst.mkdir(parents=True);shutil.copy2(inp,dst/'input.hcl')
        with (dst/'report').open('x') as log:ret=subprocess.run([str(solver),'-i','input.hcl'],cwd=dst,stdout=log,stderr=subprocess.STDOUT)
        checks=[(dst/n).is_file() and sha(inp.parent/n)==sha(dst/n) for n in ('input.hcl','sol.dat','rad.dat')];files+=sum(checks);ok=all(checks) and ret.returncode==1;runs+=int(ok);print('PASS' if ok else 'FAIL',rel,ret.returncode,flush=True)
    print(f'Experiments passed: {runs}/21\nFiles identical: {files}/63');return 0 if runs==21 and files==63 else 1
if __name__=='__main__':raise SystemExit(main())
