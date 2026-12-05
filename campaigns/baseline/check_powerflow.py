"""Re-solve selected saved dispatches with tighter OpenDSS tolerance."""
import json,sys
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parent
root=Path(sys.argv[1]).resolve();sys.path[:0]=[str(root),str(root/'src')]
from feeder_env import FeederBench
import opendssdirect as dss
count=0;worst_v=worst_all=worst_p=worst_q=0.; node_counts={}
for folder in sorted((base/'results').iterdir()):
 if not folder.is_dir():continue
 ss=json.loads((folder/'summary.json').read_text()); by={s['factor']:s for s in ss}
 for f,s in by.items():
  b=FeederBench(s['feeder']); b.set_exogenous(s['load_multiplier'],s['source_pu']);b.dss.command('Set tolerance=1e-10 maxiterations=100'); assert b.dss.dss.Solution.ControlMode()==-1
  p=np.array(s['p']); node_counts[s['feeder']]=len(b.nodes)
  names=json.loads((root/'settings/commissioning.json').read_text())[s['feeder']]['monitors']['local'];idx=[b.node_index[n] for n in names]
  with (folder/'traces.jsonl').open() as stream:
   for line in stream:
    r=json.loads(line)
    if r['factor']!=f or r['t'] not in (0,599,600):continue
    q=np.array(r['q']);v,_=b.apply(p,q); worst_v=max(worst_v,float(abs(v[idx]-np.array(r['v'])).max()));worst_all=max(worst_all,abs(float(v.min())-r['all_min']),abs(float(v.max())-r['all_max']))
    for i,(bus,ph) in enumerate(b.channels):
     assert b.dss.dss.Circuit.SetActiveElement(f'Generator.__inj_{bus}_{ph}')>=0
     pq=np.asarray(b.dss.dss.CktElement.Powers()).reshape(-1,2).sum(axis=0);worst_p=max(worst_p,abs(-pq[0]-p[i]));worst_q=max(worst_q,abs(-pq[1]-q[i]))
    count+=1
assert count==864
result=dict(engine=dss.Basic.Version(),selected_resolves=count,solver_tolerance=1e-10,node_counts=node_counts,max_monitor_voltage_difference_pu=worst_v,max_all_node_extrema_difference_pu=worst_all,max_generator_p_error_kw=worst_p,max_generator_q_error_kvar=worst_q)
(base/'powerflow_audit.json').write_text(json.dumps(result,indent=2)); print(json.dumps(result,indent=2))
