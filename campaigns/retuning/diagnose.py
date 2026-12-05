"""Offline dispatch diagnostics. No global infeasibility claim; not a control law."""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from tqdm import tqdm
P=argparse.ArgumentParser(); P.add_argument('--previous',type=Path,required=True); P.add_argument('--followup',type=Path,required=True); P.add_argument('--output',type=Path,required=True);a=P.parse_args(); prev=a.previous.resolve(); follow=a.followup.resolve(); out=a.output.resolve();out.mkdir(parents=True,exist_ok=True);root=prev/'plant_model';sys.path[:0]=[str(root),str(root/'src')]
from feeder_env import FeederBench,scenario_profile
C=json.loads((root/'settings/commissioning.json').read_text()); records=[]; attempts=[]; data={}
if (out/'oracle_summary.csv').exists():
 records=pd.read_csv(out/'oracle_summary.csv').to_dict('records'); attempts=pd.read_csv(out/'oracle_attempts.csv').to_dict('records')
for name in ['IEEE13','IEEE33Bw','IEEE123','large12','large30']:
 if name.startswith('large'):
  folder=follow/'extended'/name; meta=json.loads((folder/'protocol.json').read_text());z=np.load(folder/'c01_s00.npz');x=z['x'][-1];q=z['q'][-1];ratings=np.array(meta['ratings']);H=np.array(meta['H']);sites=meta['sites'];names=meta['monitors'];feeder=meta['feeder'];p=z['p'];cap=z['cap']
 else:
  feeder=name;meta=C[name];ratings=np.array(meta['kva']);sites=meta['sites'];names=meta['monitors']['local'];H=np.array(meta['Jhat']['local'])*ratings[None,:]/.01;folder=prev/'baseline'/'results'/f'{name}_high_load_uniform';cfg=next(z for z in json.loads((folder/'summary.json').read_text()) if z['factor']==1.3);p=np.array(cfg['p']);cap=np.array(cfg['cap']);z=next(json.loads(line) for line in (folder/'traces.jsonl').open() if '"t": 600,' in line and '"initial": 0,' in line and '"factor": 1.3,' in line);x=np.array(z['x']);q=np.array(z['q'])
 lm,source,pvf=scenario_profile(15,30,'high_load');assert np.allclose(p,.82*ratings*pvf);data[name]=(feeder,sites,ratings,names,H,p,cap,x,q,lm,source)
def viol(y):return float(np.max(np.maximum(0,np.maximum(.95-y,y-1.05))))
def setup(d):
 f,sites,ratings,names,H,p,cap,x,q,lm,source=d;b=FeederBench(f,sites=sites,kva=ratings);b.set_exogenous(lm,source);b.dss.command('Set tolerance=1e-10 maxiterations=100');assert b.dss.dss.Solution.ControlMode()==-1;idx=np.array([b.node_index[n] for n in names]);return b,idx
for name,d in tqdm(data.items(),desc='High-load oracle',unit='layout'):
 f,sites,ratings,names,H,p,cap,x,q,lm,source=d;n=len(q);b,idx=setup(d);q0=q/ratings;lim=cap/ratings;v0,_=b.apply(p,q);ss=np.r_[(v0[idx]-1.03)/.01,(.97-v0[idx])/.01];bad=np.r_[v0[idx]>1.05,v0[idx]<.95];baseline=dict(layout=name,feeder=f,n=n,baseline_monitor=viol(v0[idx]),baseline_all=viol(v0),baseline_qnorm=float(np.linalg.norm(q0)),baseline_fixed_residual=float(np.max(abs(np.clip(ss/.2,0,2)-x))),bad_trails=int(bad.sum()),bad_trails_at_cap=int(np.sum(bad&(x>=2-1e-7))),actuators_at_cap=int(np.sum(abs(q)>=cap-1e-6)),baseline_worst_node=b.nodes[int(np.argmax(np.maximum(.95-v0,v0-1.05)))])
 for target,inds in [('monitors',idx),('all',np.arange(len(v0)))]:
  if any(row['layout']==name and row['target']==target for row in records):continue
  best=(viol(v0[inds]),q0.copy(),v0.copy(),'baseline')
  for label,start in [('swarm',q0),('zero',np.zeros(n)),('positive_cap',lim.copy())]:
   cache={};count=[0]
   def evaluate(rho):
    if 'rho' not in cache or not np.array_equal(rho,cache['rho']):
     v,_=b.apply(p,rho*ratings);cache.clear();cache.update(rho=rho.copy(),v=v);count[0]+=1
    return cache['v']
   def cons(z):
    v=evaluate(z[:-1])[inds];return np.r_[v-.95+z[-1],1.05-v+z[-1]]
   def jac(z):
    rho=z[:-1];j=np.empty((len(inds),n))
    for k in range(n):
     e=np.zeros(n);e[k]=1e-4;vp,_=b.apply(p,(rho+e)*ratings);vm,_=b.apply(p,(rho-e)*ratings);j[:,k]=(vp[inds]-vm[inds])/(2e-4);count[0]+=2
    return np.vstack([np.c_[j,np.ones(len(inds))],np.c_[-j,np.ones(len(inds))]])
   vstart,_=b.apply(p,start*ratings);z0=np.r_[start,viol(vstart[inds])+1e-5];res=minimize(lambda z:z[-1],z0,jac=lambda z:np.r_[np.zeros(n),1.],method='SLSQP',bounds=[(-l,l) for l in lim]+[(0,1)],constraints=[{'type':'ineq','fun':cons,'jac':jac}],options={'maxiter':80,'ftol':1e-10});rho=np.clip(res.x[:-1],-lim,lim);v,_=b.apply(p,rho*ratings);value=viol(v[inds]);attempts.append(dict(layout=name,target=target,start=label,success=bool(res.success),message=str(res.message),iterations=int(res.nit),evaluations=count[0],slack=float(res.x[-1]),achieved=value,monitor=viol(v[idx]),all_nodes=viol(v),qnorm=float(np.linalg.norm(rho))))
   if value<best[0]-1e-10:best=(value,rho.copy(),v.copy(),label)
  b,idx2=setup(d);v,_=b.apply(p,best[1]*ratings);assert np.array_equal(idx,idx2);assert abs(viol(v[inds])-best[0])<1e-7
  rec=dict(**baseline,target=target,best_start=best[3],oracle_monitor=viol(v[idx]),oracle_all=viol(v),oracle_qnorm=float(np.linalg.norm(best[1])),oracle_min=float(v.min()),oracle_max=float(v.max()),oracle_cap_count=int(np.sum(abs(best[1])>=lim-1e-8)),voltage_recheck=float(np.max(abs(v-best[2]))));records.append(rec);np.savez_compressed(out/f'{name}_{target}.npz',nodes=np.array(b.nodes),idx=idx,H=H,ratings=ratings,p=p,cap=cap,baseline_q=q,baseline_x=x,baseline_v=v0,oracle_q=best[1]*ratings,oracle_v=v);pd.DataFrame(records).to_csv(out/'oracle_summary.csv',index=False);pd.DataFrame(attempts).to_csv(out/'oracle_attempts.csv',index=False)
 print(name,[(r['target'],r['oracle_monitor'],r['oracle_all']) for r in records if r['layout']==name],flush=True)
print('Completed',len(attempts),'optimization attempts')
