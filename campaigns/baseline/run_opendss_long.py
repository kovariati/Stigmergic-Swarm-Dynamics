"""Ideal-current-trail OpenDSS benchmark runner (executed; the recorded results are in this campaign directory).
Uses the plant model in campaigns/plant_model (controller module src/swarm_controller.py,
the paired-trail rule of the article) and requires the installed OpenDSS backend. Fails explicitly if a solve fails.
Run smoke first, then full. Records all starts and steps in JSONL. No online topology access.
"""
from pathlib import Path
import argparse,json,sys,time,itertools
import numpy as np
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('package_root',type=Path)
parser.add_argument('--output',type=Path,default=Path('opendss_a1_results'))
parser.add_argument('--smoke',action='store_true')
parser.add_argument('--feeder', choices=['IEEE13','IEEE33Bw','IEEE123'])
parser.add_argument('--scenario', choices=['normal','high_load','high_pv'])
parser.add_argument('--gain', choices=['uniform','row_normalized'])
parser.add_argument('--factor', type=float, choices=[.5,1.3,4.])
parser.add_argument('--steps',type=int,default=600)
args=parser.parse_args();args.output=args.output.resolve();root=args.package_root.resolve();sys.path[:0]=[str(root),str(root/'src')]
from feeder_env import FeederBench,scenario_profile
from swarm_controller import SwarmConfig,MonitorAgent,actuator_step,scale_sensitivity
out=args.output;out.mkdir(parents=True,exist_ok=True)
if any(out.iterdir()):raise RuntimeError('Output directory must be empty; retain previous results.')
com=json.loads((root/'settings/commissioning.json').read_text()); rng=np.random.default_rng(20261129)
feeders=['IEEE13'] if args.smoke else ['IEEE13','IEEE33Bw','IEEE123']; scenarios=['normal'] if args.smoke else ['normal','high_load','high_pv']; gains=['uniform'] if args.smoke else ['uniform','row_normalized']; factors=[.5] if args.smoke else [.5,1.3,4.]; N=2 if args.smoke else 6; T=8 if args.smoke else args.steps
if args.factor is not None: factors=[args.factor]
if T<1:raise ValueError('steps must be positive')
M=2.;eps=.2;r=1.;delta=.01;margin=.02
# Keep RNG consumption for all feeders, even in a partitioned run.
jobs=sum(1 for f,sc,gn in itertools.product(feeders,scenarios,gains) if (args.feeder is None or f==args.feeder) and (args.scenario is None or sc==args.scenario) and (args.gain is None or gn==args.gain))*len(factors)*N;done=0;t0=time.monotonic();summary=[];excluded=[]
with (out/'traces.jsonl').open('w') as stream:
    for feeder in feeders:
        names=com[feeder]['monitors']['local'];ratings=np.array(com[feeder]['kva'],float);n=len(ratings);assert len(names)==n
        cfg0=SwarmConfig(r=r,eps=eps,mu_max=M,delta_pu=margin,stress_scale_pu=delta)
        H=scale_sensitivity(np.array(com[feeder]['Jhat']['local']),ratings,cfg0); assert H.shape==(n,n)
        rownorm=(H**2).sum(axis=1);assert np.all(rownorm>0)
        starts=np.vstack([np.zeros(2*n),np.r_[np.full(n,M),np.zeros(n)],np.r_[np.zeros(n),np.full(n,M)],rng.uniform(0,M,(3,2*n))])[:N]
        if args.feeder and feeder!=args.feeder: continue
        for sc,gn,fac in itertools.product(scenarios,gains,factors):
            if args.scenario and sc!=args.scenario: continue
            if args.gain and gn!=args.gain: continue
            lm,source,pvf=scenario_profile(15,30,sc);p=.82*ratings*pvf;cap=np.sqrt(np.maximum(ratings**2-p**2,0));B=np.ones(n) if gn=='uniform' else rownorm.mean()/rownorm
            K=np.sqrt(B)[:,None]*H;L=np.linalg.eigvalsh(eps*np.diag(B)+2/r*K@K.T)[-1];h=fac*2/L
            if h*eps*max(B)>1:
                excluded.append(dict(feeder=feeder,scenario=sc,gain=gn,factor=fac,h=h,max_gamma_eps=float(h*eps*max(B)),initials=N,reason='negative evaporation multiplier'))
                (out/'excluded.json').write_text(json.dumps(excluded,indent=2));jobs-=N;continue
            cfg=SwarmConfig(r=r,gamma=h,eps=eps,mu_max=M,delta_pu=margin,stress_scale_pu=delta)
            X=[];U=[];Y=[];allviol=[]
            for k,x0 in enumerate(starts):
                # Fresh feeder state for each trajectory avoids inheriting tap/control states from prior runs.
                bench=FeederBench(feeder);assert bench.dss.dss.Solution.ControlMode()==-1;assert np.allclose(bench.kva,ratings);idx=np.array([bench.node_index[name] for name in names]);bench.set_exogenous(lm,source)
                base,_=bench.apply(p,np.zeros(n));agents=[MonitorAgent(str(i),cfg,mu_plus=x0[i],mu_minus=x0[n+i],gain=B[i]) for i in range(n)];xs=[];us=[];ys=[];vs=[]
                for t in range(T+1):
                    x=np.array([a.mu_plus for a in agents]+[a.mu_minus for a in agents]);_,diag=actuator_step(x[:n]-x[n:],H,np.zeros(n),cap,ratings,cfg);q=diag['q_target'];v_all,_=bench.apply(p,q);v=v_all[idx];assert np.all(np.isfinite(v_all));assert np.all(abs(q)<=cap+1e-8)
                    peak=float(np.maximum(.95-v_all,np.maximum(v_all-1.05,0)).max());xs.append(x);us.append(q/ratings);ys.append(v);vs.append(peak)
                    stream.write(json.dumps(dict(feeder=feeder,scenario=sc,gain=gn,factor=fac,initial=k,t=t,h=h,x=x.tolist(),q=q.tolist(),v=v.tolist(),all_min=float(v_all.min()),all_max=float(v_all.max()),all_peak_violation=peak))+'\n')
                    for i,a in enumerate(agents):a.update(v[i])
                X.append(xs);U.append(us);Y.append(ys);allviol.append(vs);stream.flush();done+=1;elapsed=time.monotonic()-t0;bar='#'*int(30*done/jobs);print(f'[{bar:<30}] {done}/{jobs} runs | ETA {(elapsed/done*(jobs-done))/60:.1f} min',flush=True)
            X,U,Y=map(np.asarray,(X,U,Y));diam=np.linalg.norm(X[:,None,-1,:]-X[None,:,-1,:],axis=-1).max();tail=np.linalg.norm(np.diff(X,axis=1)[:,-min(50,T):],axis=-1).max();vt=Y[:,-min(50,T):];peak=np.maximum(.95-vt,np.maximum(vt-1.05,0)).max()
            summary.append(dict(feeder=feeder,scenario=sc,gain=gn,factor=fac,h=h,h0=2/L,initials=N,steps=T,diameter=float(diam),tail_state_step=float(tail),settled=bool(diam<1e-5 and tail<1e-6),monitor_tail_peak_violation=float(peak),all_tail_peak_violation=float(np.asarray(allviol)[:,-min(50,T):].max()),base_all_min=float(base.min()),base_all_max=float(base.max()),H=H.tolist(),gains=B.tolist(),p=p.tolist(),cap=cap.tolist(),load_multiplier=lm,source_pu=source))
            (out/'summary.json').write_text(json.dumps(summary,indent=2))
(out/'excluded.json').write_text(json.dumps(excluded,indent=2))
print('Completed',done,'runs. Results are numerical observations, not a nonlinear stability certificate.')
