"""Frozen-plant follow-up runs with the unmodified controller (src/swarm_controller.py), fresh feeder each run."""
import argparse,json,sys,itertools
from pathlib import Path
import numpy as np
from tqdm import tqdm
P=argparse.ArgumentParser();P.add_argument('--root',type=Path,required=True);P.add_argument('--previous',type=Path,required=True);P.add_argument('--group',choices=['basin13','basin123','limits13','limits123','large12','large30','extra13','extra123','extra33'],required=True);P.add_argument('--out',type=Path,required=True);P.add_argument('--steps',type=int,default=400);P.add_argument('--factor',type=float);P.add_argument('--scenario',nargs='+');a=P.parse_args();root=a.root.resolve();sys.path[:0]=[str(root),str(root/'src')]
from feeder_env import FeederBench,scenario_profile
from swarm_controller import SwarmConfig,MonitorAgent,actuator_step
out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);assert not any(out.iterdir()),'use empty output'
C=json.loads((root/'settings/commissioning.json').read_text());group=a.group;eps0=.2;M0=2.;r=1.;margin=.02;delta=.01;rng=np.random.default_rng(20261130)
feeder='IEEE123' if group.endswith('123') else ('IEEE33Bw' if group.endswith('33') else 'IEEE13');scenarios=['high_pv' if feeder=='IEEE123' else 'normal'];variant='local';setups=[]
if group.startswith('large'):
    feeder='IEEE33Bw' if group=='large12' else 'IEEE123';scenarios=['normal','high_load','high_pv']
    if group=='large12':
        c=json.loads((root/'settings/commissioning_pvrich.json').read_text());ratings=np.array(c['kva']);sites=['17','24','32','12'];names=c['monitors']['local'];J=np.array(c['Jhat']['local'])
    else:
        z=np.load(root/'settings/envelope_IEEE123_10sites.npz');ratings=z['kva'];sites=['13','25','44','53','63','67','80','87','95','108'];names=[f'{s}.{p}' for s in sites for p in (1,2,3)];J=z['Jh'][:30,:]
else:
    c=C[feeder];ratings=np.array(c['kva']);sites=c['sites'];variant='swarm' if group.startswith('extra') else 'local';names=c['monitors'][variant];J=np.array(c['Jhat'][variant])
    if group.startswith('extra'):scenarios=['normal','high_load','high_pv']
n=len(ratings);m=len(names);H=J*ratings[None,:]/delta;h0=2/(eps0+2*np.linalg.norm(H,2)**2/r)
if group.startswith('extra'):h0=2/(eps0+2*np.linalg.norm(np.array(c['Jhat']['local'])*ratings[None,:]/delta,2)**2/r)
base_starts=np.vstack([np.zeros(2*m),np.r_[np.ones(m),np.zeros(m)],np.r_[np.zeros(m),np.ones(m)],rng.uniform(0,1,(1,2*m))]);starts=[]
if group.startswith('basin'):
    f=a.previous/'results'/f'{feeder}_{scenarios[0]}_uniform'/'traces.jsonl';refs={}
    for line in f.open():
        d=json.loads(line)
        if d['t']==600 and d['initial']==0 and d['factor'] in [.5,4.]:refs[d['factor']]=np.array(d['x'])
    xstar=refs[.5];orbit=refs[4.];assert np.linalg.norm(xstar-orbit)>1e-6
    for al in [0,1e-4,.01,.1,.25,.5,.75,1.]:starts.append((f'ray_{al:g}',xstar+al*(orbit-xstar)))
    starts.extend((f'random_{i}',x) for i,x in enumerate(rng.uniform(0,M0,(4,2*m))))
    for fac in [1.3,2.,2.5,3.,3.5,4.]:setups.append((scenarios[0],fac,eps0,M0,starts))
elif group.startswith('limits'):
    for eps,M in itertools.product([.05,.2,.8],[.25,.5,2.]):setups.append((scenarios[0],4.,eps,M,[(f'start_{i}',M*x) for i,x in enumerate(base_starts)]))
else:
    for sc,fac in itertools.product(scenarios,[.5,1.3] if group.startswith('large') else [.5]):setups.append((sc,fac,eps0,M0,[(f'start_{i}',M0*x) for i,x in enumerate(base_starts[:3])]))
setups=[z for z in setups if (a.factor is None or z[1]==a.factor) and (a.scenario is None or z[0] in a.scenario)]
meta=dict(group=group,feeder=feeder,sites=sites,ratings=ratings.tolist(),monitors=names,H=H.tolist(),h0=h0,steps=a.steps,variant=variant,seed=20261130,r=r,margin=margin,delta=delta,base_eps=eps0,base_M=M0,configurations=[dict(scenario=sc,factor=fac,eps=e,M=M,starts=[(s,x.tolist()) for s,x in ss]) for sc,fac,e,M,ss in setups]);(out/'protocol.json').write_text(json.dumps(meta,indent=2));records=[];T=a.steps
with tqdm(total=sum(len(ss) for *_,ss in setups),desc=group,unit='run',mininterval=1) as progress:
 for ci,(sc,fac,eps,M,ss) in enumerate(setups):
    h=fac*h0;assert 0<=1-h*eps<=1;lm,source,pvf=scenario_profile(15,30,sc);p=.82*ratings*pvf;cap=np.sqrt(np.maximum(ratings**2-p**2,0));cfg=SwarmConfig(r=r,gamma=h,eps=eps,mu_max=M,delta_pu=margin,stress_scale_pu=delta);cfg.validate()
    for si,(label,x0) in enumerate(ss):
      bench=FeederBench(feeder,sites=sites,kva=ratings);assert bench.dss.dss.Solution.ControlMode()==-1;idx=np.array([bench.node_index[name] for name in names]);bench.set_exogenous(lm,source);base,_=bench.apply(p,np.zeros(n));X=np.empty((T+1,2*m));Q=np.empty((T+1,n));Y=np.empty((T+1,m));V=np.empty((T+1,2));agents=[MonitorAgent(str(i),cfg,mu_plus=x0[i],mu_minus=x0[m+i]) for i in range(m)]
      for t in range(T+1):
        x=np.array([ag.mu_plus for ag in agents]+[ag.mu_minus for ag in agents]);_,dg=actuator_step(x[:m]-x[m:],H,np.zeros(n),cap,ratings,cfg);q=dg['q_target'];v_all,_=bench.apply(p,q);v=v_all[idx];assert np.isfinite(v_all).all() and np.all(abs(q)<=cap+1e-8);X[t]=x;Q[t]=q;Y[t]=v;V[t]=[v_all.min(),v_all.max()]
        if t<T:
          for i,ag in enumerate(agents):ag.update(v[i])
      file=f'c{ci:02d}_s{si:02d}.npz';np.savez_compressed(out/file,x=X,q=Q,y=Y,vext=V,p=p,cap=cap,base=base,base_mon=base[idx]);tail=X[-51:];step=float(np.max(np.linalg.norm(np.diff(tail,axis=0),axis=1)));lag2=float(np.max(np.linalg.norm(tail[2:]-tail[:-2],axis=1)));status='settled' if step<1e-6 else ('period2' if lag2<1e-6 and step>1e-4 else 'unresolved');pv=float(np.maximum(.95-Y[-50:],np.maximum(Y[-50:]-1.05,0)).max());av=float(np.maximum(.95-V[-50:,0],np.maximum(V[-50:,1]-1.05,0)).max());records.append(dict(group=group,feeder=feeder,scenario=sc,config=ci,initial=label,file=file,factor=fac,h=h,h0=h0,eps=eps,M=M,steps=T,status=status,tail_step=step,tail_lag2=lag2,monitor_violation=pv,all_violation=av,monitor_min=float(Y[-50:].min()),monitor_max=float(Y[-50:].max()),all_min=float(V[-50:,0].min()),all_max=float(V[-50:,1].max()),tail_price_cap=bool(np.any(X[-50:]>=M-1e-10)),tail_actuator_cap=bool(np.any(abs(Q[-50:])>=cap-1e-8))));(out/'summary.json').write_text(json.dumps(records,indent=2));progress.update(1)
print('Completed',len(records),'runs',flush=True)
