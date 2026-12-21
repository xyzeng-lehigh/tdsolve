"""Replay 14 archived inputs into a new directory and compare SHA-256."""
import argparse,hashlib,shutil,subprocess,csv
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--solver',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args();root=Path(__file__).resolve().parent;solver=a.solver.resolve();out=a.output.resolve();assert solver.is_file();assert not out.is_relative_to(root);inputs=sorted(root.rglob('input.hcl'));assert len(inputs)==14;out.mkdir(parents=True,exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
rows=[]
for inp in inputs:
 rel=inp.parent.relative_to(root);dst=out/rel;dst.mkdir(parents=True);shutil.copy2(inp,dst/'input.hcl')
 with (dst/'report').open('x') as log:r=subprocess.run([str(solver),'-i','input.hcl'],cwd=dst,stdout=log,stderr=subprocess.STDOUT)
 for name in ['input.hcl','sol.dat','rad.dat']:
  old,new=inp.parent/name,dst/name;h1=sha(old);h2=sha(new) if new.is_file() else '';rows.append([str(rel),name,r.returncode,h1,h2,h1==h2])
 print(rel,all(x[-1] for x in rows[-3:]),flush=True)
with (out/'Replay_Verification.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['run','file','exit_code','archived_sha256','replay_sha256','identical']);w.writerows(rows)
print('Files identical:',sum(x[-1] for x in rows),'/',len(rows));raise SystemExit(0 if all(x[-1] for x in rows) else 1)
