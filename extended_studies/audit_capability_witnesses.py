"""Check the archived capability search counts, command witnesses and objective values without solving AC again."""
from pathlib import Path
import json,csv
import numpy as np
base=Path(__file__).resolve().parent/'results'
old=list(csv.DictReader((base/'capability_floor.csv').open())); new=list(csv.DictReader((base/'capability_floor_rerun.csv').open())); W=json.loads((base/'capability_witnesses.json').read_text()); assert len(old)==len(new)==12 and len(W)==36
objectives=['monitored','all_nodes','feeder_nodes']; count=sum(int(r['evals_'+k]) for r in new for k in objectives); calls=count-sum(2*2**int(r['channels']) for r in new)+len(new); assert count==84419 and calls==82895
err=0.; zeros=0; diff=0.
for i,(a,b) in enumerate(zip(old,new)):
 assert all(a[k]==b[k] for k in ['study','feeder','scenario'])
 for obj in objectives:
  assert int(a['evals_'+obj])==int(b['evals_'+obj]); diff=max(diff,abs(float(a['floor_'+obj])-float(b['floor_'+obj])))
  w=next(w for w in W if w['case_index']==i and w['objective']==obj)
  assert all(w[k]==a[k] for k in ['study','feeder','scenario']); assert abs(w['search_value']-float(b['floor_'+obj]))<1e-14
  u,q,c,v=np.array(w['normalized_command']),np.array(w['q_kvar']),np.array(w['capability_kvar']),np.array(w['rechecked_voltage_pu']); mask=np.array(w['objective_mask']); assert len(v)==len(w['nodes'])==len(mask) and mask.any() and np.isfinite(v).all(); assert np.max(abs(u))<=1+1e-14 and np.all(abs(q)<=c+1e-10) and np.allclose(q,u*c,rtol=0,atol=1e-10)
  value=float(np.maximum(0,np.maximum(.95-v[mask],v[mask]-1.05)).max()); assert abs(value-w['rechecked_value'])<1e-14; err=max(err,abs(value-w['search_value']))
  if w['search_value']==0: assert value==0; zeros+=1
assert diff<1e-10 and err<1e-9 and zeros==18
report=dict(cases=len(old),objectives=len(W),objective_specific_counts=count,command_level_search_calls=calls,recheck_calls=len(W),zero_rechecked_objectives=zeros,max_search_value_difference_pu=diff,max_witness_recheck_difference_pu=err)
print(json.dumps(report,indent=2)); (base/'capability_witness_audit.json').write_text(json.dumps(report,indent=2)+'\n')
