"""Validate chosen fixed-point candidates using the unmodified dynamic controller, fresh AC solver."""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from tqdm import tqdm
P=argparse.ArgumentParser();P.add_argument('--previous',type=Path,required=True);P.add_argument('--followup',type=Path,required=True);P.add_argument('--output',type=Path,required=True);P.add_argument('--steps',type=int,default=3000);P.add_argument('--layout',choices=['IEEE123','large30','IEEE33Bw','all'],default='all');a=P.parse_args();prev=a.previous.resolve();follow=a.followup.resolve();out=a.output.resolve();package=prev/'plant_model';sys.path[:0]=[str(package),str(package/'src')]
from feeder_env import FeederBench,scenario_profile
from swarm_controller import SwarmConfig,MonitorAgent,actuator_step
C=json.loads((package/'settings/commissioning.json').read_text()); table=pd.read_csv(out/'fixed_points.csv');result=[]
for layout in ['IEEE33Bw','IEEE123','large30']:
 if a.layout not in [layout,'all']:continue
 z=np.load(out/f'{layout}_monitors.npz');H=z['H'];ratings=z['ratings'];p=z['p'];cap=z['cap'];idx=z['idx'];m=len(idx);n=len(ratings)
 if layout=='large30':meta=json.loads((follow/'extended'/layout/'protocol.json').read_text());feeder=meta['feeder'];sites=meta['sites'];names=meta['monitors']
 else:feeder=layout;sites=C[layout]['sites'];names=C[layout]['monitors']['local']
 lm,source,pvf=scenario_profile(15,30,'high_load');valid=table[(table.layout==layout)&table.valid].copy();sel=valid.sort_values(['monitor','all_nodes','alpha','sigma']).iloc[0];r=float(sel.r);eps=float(sel.eps);M=float(sel.M);h0=float(sel.h0);h=.9*h0;assert h*eps<=1;cfg=SwarmConfig(r=r,eps=eps,gamma=h,mu_max=M,delta_pu=.02);cfg.validate();target=np.load(out/f'fp_{layout}_{sel.alpha:g}_{sel.sigma:g}.npz');N=a.steps
 for label,x0 in tqdm([('zero',np.zeros(2*m)),('upper',np.r_[np.full(m,M),np.zeros(m)]),('lower',np.r_[np.zeros(m),np.full(m,M)])],desc=layout,unit='trajectory'):
  b=FeederBench(feeder,sites=sites,kva=ratings);b.set_exogenous(lm,source);b.dss.command('Set tolerance=1e-10 maxiterations=100');assert np.array_equal(idx,[b.node_index[k] for k in names]);agents=[MonitorAgent(str(i),cfg,mu_plus=x0[i],mu_minus=x0[m+i]) for i in range(m)];X=np.empty((N+1,2*m));Q=np.empty((N+1,n));Y=np.empty((N+1,m));V=np.empty((N+1,2));
  for t in range(N+1):
   x=np.array([ag.mu_plus for ag in agents]+[ag.mu_minus for ag in agents]);_,dg=actuator_step(x[:m]-x[m:],H,np.zeros(n),cap,ratings,cfg);q=dg['q_target'];v,_=b.apply(p,q);X[t]=x;Q[t]=q;Y[t]=v[idx];V[t]=[v.min(),v.max()];
   if t<N:
    for i,ag in enumerate(agents):ag.update(v[idx[i]])
  # Independent vectorized replay of all outputs and updates.
  expected=np.clip(-(X[:,:m]-X[:,m:])@H/r,-cap/ratings,cap/ratings)*ratings;stress=np.c_[(Y[:-1]-1.03)/.01,(.97-Y[:-1])/.01];expected_x=np.clip(X[:-1]+h*(stress-eps*X[:-1]),0,M);qerr=float(np.max(abs(expected-Q)));xerr=float(np.max(abs(expected_x-X[1:])));assert qerr<1e-8 and xerr<1e-12 and np.all(abs(Q)<=cap+1e-8);step=float(np.max(np.linalg.norm(np.diff(X[-51:],axis=0),axis=1)));d=float(np.max(abs(Q[-1]/ratings-target['rho'])));vmon=float(np.maximum(0,np.maximum(.95-Y[-50:],Y[-50:]-1.05)).max());vall=float(np.maximum(0,np.maximum(.95-V[-50:,0],V[-50:,1]-1.05)).max());rec=dict(layout=layout,start=label,alpha=float(sel.alpha),sigma=float(sel.sigma),r=r,eps=eps,M=M,h=h,h0=h0,steps=N,tail_step=step,settled=step<1e-6,distance_to_candidate=d,monitor=vmon,all_nodes=vall,q_error=qerr,x_error=xerr);result.append(rec);np.savez_compressed(out/f'tuned_{layout}_{label}.npz',x=X,q=Q,y=Y,vext=V);print(rec,flush=True)
 pd.DataFrame([x for x in result if x['layout']==layout]).to_csv(out/f'tuned_{layout}.csv',index=False)
