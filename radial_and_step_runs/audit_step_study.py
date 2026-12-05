"""Summarize fresh step ablation and verify repeated start prefixes."""
from pathlib import Path
import csv,json
import numpy as np
base=Path(__file__).parent;root=base.parent;rows=list(csv.DictReader((base/'step_results/runs.csv').open()));assert len(rows)==60
out=[];prefix=[]
for f in ['IEEE13','IEEE33Bw','IEEE123']:
 for h in [.8,.4,.2,.1,.05]:
  g=[r for r in rows if r['feeder']==f and float(r['h'])==h];assert len(g)==4;X=[np.load(base/'step_results'/r['trace'])['x'] for r in g];periods=[int(r['period']) for r in g]
  if h==.8:
   for r,x in zip(g,X):
    z=np.load(root/'targeted_ac/data'/f'{f}_standard_nominal_{r["start"]}.npz')['x'];prefix.append(float(np.max(abs(x[:len(z)]-z))))
  out.append(dict(feeder=f,h=h,alpha=float(g[0]['alpha']),sigma=float(g[0]['sigma']),tau=float(g[0]['tau']),fixed=sum(k==1 for k in periods),periodic=sum(k>1 for k in periods),unresolved=sum(k==0 for k in periods),all_node_compliant=sum(float(r['tail_all_violation'])==0 for r in g),max_violation=max(float(r['tail_all_violation']) for r in g),fixed_endpoint_diameter=float(np.max(np.ptp(np.array([x[-1] for x in X]),axis=0))) if all(k==1 for k in periods) else None))
assert len(prefix)==12 and max(prefix)<=1e-7
with (base/'step_results/configuration_summary.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
(base/'step_results/prefix_audit.json').write_text(json.dumps(dict(prefixes=len(prefix),max_prefix_error=max(prefix),max_command_replay_error=max(float(r['command_replay_error']) for r in rows),max_trail_replay_error=max(float(r['trail_replay_error']) for r in rows)),indent=2))
print('checked',len(rows),'runs and',len(prefix),'repeated prefixes')
