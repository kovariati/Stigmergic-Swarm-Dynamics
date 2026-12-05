"""Offline fixed-point diagnostics and exact scaling-identity numerical checks."""
import argparse,json,sys,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import root,linprog
from tqdm import tqdm
P=argparse.ArgumentParser();P.add_argument('--previous',type=Path,required=True);P.add_argument('--followup',type=Path,required=True);P.add_argument('--output',type=Path,required=True);a=P.parse_args();prev=a.previous.resolve();follow=a.followup.resolve();out=a.output.resolve();package=prev/'plant_model';sys.path[:0]=[str(package),str(package/'src')]
from feeder_env import FeederBench,scenario_profile
from swarm_controller import SwarmConfig,MonitorAgent,actuator_step
C=json.loads((package/'settings/commissioning.json').read_text()); results=[]; reach=[]; starts=[]; rng=np.random.default_rng(20261128)
def violation(v):return float(np.maximum(0,np.maximum(.95-v,v-1.05)).max())
for layout in tqdm(['IEEE13','IEEE33Bw','IEEE123','large12','large30'],desc='Fixed-point diagnostic'):
 z=np.load(out/f'{layout}_monitors.npz');H=z['H'];ratings=z['ratings'];p=z['p'];cap=z['cap'];q0=z['baseline_q']/ratings;n=len(q0);lim=cap/ratings;idx=z['idx'];m=len(idx)
 if layout.startswith('large'):
  meta=json.loads((follow/'extended'/layout/'protocol.json').read_text());feeder=meta['feeder'];sites=meta['sites'];names=meta['monitors']
 else:feeder=layout;sites=C[layout]['sites'];names=C[layout]['monitors']['local']
 lm,source,pvf=scenario_profile(15,30,'high_load');b=FeederBench(feeder,sites=sites,kva=ratings);b.set_exogenous(lm,source);b.dss.command('Set tolerance=1e-10 maxiterations=100');assert np.array_equal(idx,[b.node_index[k] for k in names]);
 # Minimal M needed for each found dispatch with r=1, using exact clipping constraints.
 for target in ['monitors','all']:
  zz=np.load(out/f'{layout}_{target}.npz');desired=zz['oracle_q']/ratings;A=[];R=[];E=[];F=[];W=-H.T
  for k in range(n):
   row=np.r_[W[k],0.];v=desired[k]
   if lim[k]<1e-12:continue
   if v>=lim[k]-1e-8:A.append(-row);R.append(-lim[k])
   elif v<=-lim[k]+1e-8:A.append(row);R.append(-lim[k])
   else:E.append(row);F.append(v)
  for i in range(m):
   row=np.zeros(m+1);row[i]=1;row[-1]=-1;A.append(row.copy());R.append(0);row[i]=-1;A.append(row.copy());R.append(0)
  lp=linprog(np.r_[np.zeros(m),1.],A_ub=np.asarray(A),b_ub=R,A_eq=np.asarray(E) if E else None,b_eq=F if E else None,bounds=[(None,None)]*m+[(0,None)],method='highs');err=float(np.max(abs(np.clip(W@lp.x[:-1],-lim,lim)-desired))) if lp.success else None
  v=zz['oracle_v'][idx];d=np.clip((v-1.03)/.01/.2,0,2)-np.clip((.97-v)/.01/.2,0,2);eqerr=float(np.max(abs(np.clip(W@d,-lim,lim)-desired)));reach.append(dict(layout=layout,target=target,lp_success=lp.success,min_M_r1=float(lp.x[-1]) if lp.success else None,command_error=err,original_fixed_point_command_error=eqerr));
 # Two independent dimensionless parameter groups; M=2 is a convenient reference.
 for alpha,sigma in itertools.product([1.,2.,4.,8.],[.1,.4,1.6]):
  M=2.;r=M/alpha;eps=sigma/M
  def evaluate(rho):
   v,_=b.apply(p,np.clip(rho,-lim,lim)*ratings);g=np.r_[(v[idx]-1.03)/.01,(.97-v[idx])/.01];x=np.clip(g/eps,0,M);u=np.clip(-H.T@(x[:m]-x[m:])/r,-lim,lim);return v,x,u
  candidates=[]
  for label,start in [('baseline',q0),('zero',np.zeros(n))]:
   sol=root(lambda rho:rho-evaluate(rho)[2],start,method='hybr',options={'xtol':1e-9,'eps':1e-7,'maxfev':500});v,x,u=evaluate(sol.x);res=float(np.max(abs(sol.x-u)));starts.append(dict(layout=layout,alpha=alpha,sigma=sigma,start=label,residual=res,success=bool(sol.success),nfev=int(sol.nfev),monitor=violation(v[idx]),all_nodes=violation(v)));candidates.append((res,v,x,u,label))
  # Select lowest residual, not best voltage. No convergence claim for root candidates.
  res,v,x,u,label=min(candidates,key=lambda c:c[0]);h0=2/(eps+2/r*np.linalg.norm(H,2)**2);results.append(dict(layout=layout,alpha=alpha,sigma=sigma,M=M,r=r,eps=eps,h0=h0,root_residual=res,valid=res<1e-7,selected_start=label,monitor=violation(v[idx]),all_nodes=violation(v),n_cap=int(np.sum(abs(u)>=lim-1e-8)),trail_cap=int(np.sum(x>=M-1e-8)),qnorm=float(np.linalg.norm(u))));np.savez_compressed(out/f'fp_{layout}_{alpha:g}_{sigma:g}.npz',x=x,rho=u,v=v)
 pd.DataFrame(results).to_csv(out/'fixed_points.csv',index=False);pd.DataFrame(reach).to_csv(out/'reachability.csv',index=False);pd.DataFrame(starts).to_csv(out/'fixed_point_attempts.csv',index=False)
 print(layout,'valid',sum(r['valid'] for r in results if r['layout']==layout),'of 12',flush=True)
# Exact change of units checked with original functions on random stress inputs.
worst=0.; tests=0
for _ in range(500):
 m=3;n=4;H=rng.normal(size=(m,n));M=float(rng.uniform(.25,4));eps=float(rng.uniform(.05,1));r=float(rng.uniform(.1,2));h=float(rng.uniform(.001,.2));c=float(rng.uniform(.1,5));beta=rng.uniform(.3,2,m);x=rng.uniform(0,M,2*m);rating=rng.uniform(10,100,n);cap=rating*rng.uniform(.2,1,n);v=rng.uniform(.9,1.1,m)
 cfg=SwarmConfig(r=r,gamma=h,eps=eps,mu_max=M,delta_pu=.02);cfg2=SwarmConfig(r=c*r,gamma=c*h,eps=eps/c,mu_max=c*M,delta_pu=.02);_,d1=actuator_step(x[:m]-x[m:],H,np.zeros(n),cap,rating,cfg);_,d2=actuator_step(c*(x[:m]-x[m:]),H,np.zeros(n),cap,rating,cfg2);worst=max(worst,float(np.max(abs(d1['q_target']-d2['q_target']))))
 for i in range(m):
  A=MonitorAgent(str(i),cfg,mu_plus=x[i],mu_minus=x[m+i],gain=beta[i]);B=MonitorAgent(str(i),cfg2,mu_plus=c*x[i],mu_minus=c*x[m+i],gain=beta[i]);A.update(v[i]);B.update(v[i]);worst=max(worst,abs(A.mu_plus-B.mu_plus/c),abs(A.mu_minus-B.mu_minus/c));tests+=1
(out/'scaling_audit.json').write_text(json.dumps(dict(random_commands=500,random_monitor_updates=tests,max_absolute_error=worst),indent=2));print('Scaling checks',tests,worst)
