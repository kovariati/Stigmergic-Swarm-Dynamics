"""Independent formula audit of saved trajectories; no controller functions imported."""
from pathlib import Path
import json,csv
import numpy as np
base=Path(__file__).resolve().parent
rows=[]; excluded=[]; n_states=n_updates=n_runs=0; max_q=max_x=max_stats=0.; worst_cap=0.; n_2cycle=0
for folder in sorted((base/'results').iterdir()):
 if not folder.is_dir(): continue
 ss=json.loads((folder/'summary.json').read_text()); excluded+=json.loads((folder/'excluded.json').read_text()); groups={}
 with (folder/'traces.jsonl').open() as f:
  for line in f:
   x=json.loads(line); groups.setdefault((x['factor'],x['initial']),[]).append(x)
 assert len(groups)==len(ss)*6
 for s in ss:
  h=s['h']; B=np.array(s['gains']); H=np.array(s['H']); p=np.array(s['p']); cap=np.array(s['cap']); ratings=np.sqrt(p*p+cap*cap); n=len(B); T=s['steps']; xs=[];ys=[];qs=[];av=[]; mins=[];maxs=[]
  for i in range(6):
   g=groups[(s['factor'],i)]; assert [r['t'] for r in g]==list(range(T+1)); assert all(r['h']==h and r['feeder']==s['feeder'] and r['scenario']==s['scenario'] and r['gain']==s['gain'] for r in g)
   x=np.array([r['x'] for r in g]);v=np.array([r['v'] for r in g]);q=np.array([r['q'] for r in g]);a=np.array([r['all_peak_violation'] for r in g]);lo=np.array([r['all_min'] for r in g]);hi=np.array([r['all_max'] for r in g]); assert all(np.isfinite(arr).all() for arr in [x,v,q,a,lo,hi]); assert x.min()>=0 and x.max()<=2; assert (lo<=v.min(axis=1)+1e-12).all() and (hi>=v.max(axis=1)-1e-12).all(); assert np.max(abs(a-np.maximum(0,np.maximum(.95-lo,hi-1.05))))<1e-12
   predicted_q=np.clip(-(x[:,:n]-x[:,n:])@H*ratings,-cap,cap)
   gp=(v[:-1]-1.03)/.01; gm=(.97-v[:-1])/.01; gain=h*np.r_[B,B]; predicted_x=np.clip((1-.2*gain)*x[:-1]+gain*np.c_[gp,gm],0,2)
   max_q=max(max_q,float(abs(predicted_q-q).max()));max_x=max(max_x,float(abs(predicted_x-x[1:]).max()));worst_cap=max(worst_cap,float(np.max(abs(q)-cap))); n_states+=T+1;n_updates+=T;n_runs+=1
   xs.append(x);ys.append(v);qs.append(q);av.append(a);mins.append(lo);maxs.append(hi)
  X,Y,Q,A,LO,HI=map(np.asarray,(xs,ys,qs,av,mins,maxs));diam=np.linalg.norm(X[:,None,-1]-X[None,:,-1],axis=-1).max();tail=np.linalg.norm(np.diff(X,axis=1)[:,-50:],axis=-1).max();V=Y[:,-50:];pv=np.maximum(.95-V,np.maximum(V-1.05,0)).max();pa=A[:,-50:].max(); check=[(diam,s['diameter']),(tail,s['tail_state_step']),(pv,s['monitor_tail_peak_violation']),(pa,s['all_tail_peak_violation'])];max_stats=max(max_stats,max(abs(a-b) for a,b in check));settled=bool(diam<1e-5 and tail<1e-6);assert settled==s['settled'];
  lag2=np.linalg.norm(X[:,-50:]-X[:,-52:-2],axis=-1).max(); two=bool(tail>1e-4 and lag2<1e-6);n_2cycle+=two
  rows.append({**{k:s[k] for k in ['feeder','scenario','gain','factor','h','h0','initials','steps','base_all_min','base_all_max']},'settled':settled,'diameter':diam,'tail_state_step':tail,'tail_lag2':lag2,'observed_period2_all_starts':two,'monitor_ok_tail':pv<=1e-8,'all_ok_tail':pa<=1e-8,'monitor_tail_peak_violation':pv,'all_tail_peak_violation':pa,'monitor_tail_min':V.min(),'monitor_tail_max':V.max(),'all_tail_min':LO[:,-50:].min(),'all_tail_max':HI[:,-50:].max(),'max_abs_q_kvar':abs(Q).max(),'tail_any_price_cap':bool(np.any(X[:,-50:]>=2-1e-12)),'tail_any_actuator_cap':bool(np.any(abs(Q[:,-50:])>=cap-1e-8))})
assert n_runs==288 and n_states==288*601 and n_updates==288*600 and len(rows)==48 and len(excluded)==6
assert max_q<1e-8 and max_x<1e-10 and max_stats<1e-10 and worst_cap<1e-8
for name,data in [('summary_audited.csv',rows),('excluded.csv',excluded)]:
 with (base/name).open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
audit=dict(configurations=len(rows),trajectories=n_runs,states=n_states,updates=n_updates,excluded_configurations=len(excluded),max_command_error_kvar=max_q,max_update_error=max_x,max_summary_error=max_stats,max_capability_excess_kvar=worst_cap,observed_period2_configurations=n_2cycle)
(base/'audit.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2))
