"""Fresh DSS closed-loop tests. Constructed bands are stress tests, not recommended voltage settings."""
import argparse,csv,json,sys
from pathlib import Path
import numpy as np
import opendssdirect as dss
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();root=a.source.resolve();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);assert not any(out.iterdir());sys.path[:0]=[str(root),str(root/'src')]
from feeder_env import FeederBench,operating_point
C=json.loads((root/'settings/commissioning.json').read_text());rng=np.random.default_rng(20261129);rows=[];configs=[];solves=0;tol=1e-7;M=2.;D=.01;radius=.015

def bench_for(f,sc):
 b=FeederBench(f);rat=b.kva.copy();lm,src,p,cap=operating_point(f,sc,kva=rat);b.set_exogenous(lm,src);b.dss.command('Set tolerance=1e-10 maxiterations=100');assert b.dss.dss.Solution.ControlMode()==-1;idx=np.array([b.node_index[k] for k in C[f]['monitors']['local']]);return b,rat,p,cap,idx,lm,src

def solve(b,p,q):
 global solves
 v,l=b.apply(p,q);solves+=1;assert np.all(np.isfinite(v));return v,l

def cmd(x,H,r,c):return np.clip(-H.T@(x[0]-x[1])/r,-c,c)
def Z(x,y,center,band,gamma,eps):
 e=(y-center)/D;return (1-gamma*eps)*x+gamma*(np.array([e,-e])-band)
def js(v):
 if isinstance(v,np.ndarray):return v.tolist()
 if isinstance(v,np.generic):return v.item()
 raise TypeError(type(v))
def capture(X,A,B):
 if A is None:return None,None
 da=np.max(abs(X-A),axis=(1,2));db=np.max(abs(X-B),axis=(1,2))
 for t in range(len(X)-1):
  if (max(da[t::2])<=tol and max(db[t+1::2])<=tol) or (max(db[t::2])<=tol and max(da[t+1::2])<=tol):return t,float(max(min(da[-1],db[-1]),min(da[-2],db[-2])))
 return None,float(max(min(da[-1],db[-1]),min(da[-2],db[-2])))
for f,sc in [('IEEE13','normal'),('IEEE33Bw','high_pv'),('IEEE123','normal')]:
 bench,rat,p,cap,idx,lm,src=bench_for(f,sc);n=len(rat);H0=np.array(C[f]['Jhat']['local'])*rat/D;c=cap/rat*rng.uniform(.8,.98,n);H=H0*(1+rng.uniform(-.12,.12,H0.shape));beta=rng.uniform(.88,1.08,n);zero=np.zeros((2,n));ym=solve(bench,p,-rat*c)[0][idx];y0=solve(bench,p,np.zeros(n))[0][idx];yp=solve(bench,p,rat*c)[0][idx];gap=np.minimum(y0-ym,yp-y0);assert min(gap)>0
 for kind in ['hetero','reset','standard']:
  if kind=='hetero':
   center=y0+rng.uniform(-.03,.03,n)*gap;band=rng.uniform(.17,.24,n)*gap/D;h=.8;eps=.2;g=h*beta;u=np.clip(g*((yp-center)/D-band),0,M);v=np.clip(g*((center-ym)/D-band),0,M);r=.45*min(min(H.T@u/c),min(H.T@v/c));hetero_r=r
  elif kind=='reset':
   center=ym+.1*(y0-ym);band=.35*(y0-ym)/D;h=2.;eps=.45;g=h*beta;v=np.clip(Z(zero,y0,center,band,g,eps),0,M);r=.45*min(H.T@(v[0]-v[1])/c)
  else: center=np.ones(n);band=np.full(n,3.);h=.8;eps=.2;r=hetero_r
  assert r>0
  for pert in ([False,True] if kind!='standard' else [False]):
   label=kind+('_perturbed' if pert else '_nominal');HH=H.copy();bb=beta.copy();cc=center.copy();bd=band.copy()
   if pert:
    HH*=1+rng.uniform(-.1,.1,HH.shape);bb*=1+rng.uniform(-.025,.025,n);cc+=rng.uniform(-.025,.025,n)*gap;bd*=1+rng.uniform(-.05,.05,n)
   g=h*bb;assert min(1-g*eps)>=0;A=B=am=rm=zm=yA=yB=None
   if kind=='hetero':
    u=np.clip(g*((yp-cc)/D-bd),0,M);v=np.clip(g*((cc-ym)/D-bd),0,M);A=np.stack([u,np.zeros(n)]);B=np.stack([np.zeros(n),v]);am=float(min(min(HH.T@u/r-c),min(HH.T@v/r-c)));rm=float(min(-Z(A,ym,cc,bd,g,eps)[0].max(),-Z(B,yp,cc,bd,g,eps)[1].max()));zm=float(min(bd-abs((y0-cc)/D)));yA,yB=ym,yp;assert am>0 and rm>0 and zm>0,(f,label,am,rm,zm)
   elif kind=='reset':
    A=zero.copy();B=np.clip(Z(A,y0,cc,bd,g,eps),0,M);yA=y0;yB=solve(bench,p,rat*cmd(B,HH,r,c))[0][idx];am=float(min(HH.T@(B[0]-B[1])/r-c));rm=float(-Z(B,yB,cc,bd,g,eps).max());assert am>0 and rm>0,(f,label,am,rm)
   configs.append(dict(feeder=f,scenario=sc,variant=label,H=HH,H_commissioned=H0,beta=bb,center_pu=cc,half_band_pu=bd*D,h=h,eps=eps,r=r,M=M,Delta=D,ratings=rat,p_kw=p,c=c,monitor_names=C[f]['monitors']['local'],load_multiplier=lm,source_pu=src,phase_A=A,phase_B=B,phase_voltage_A=yA,phase_voltage_B=yB,actuator_margin=am,reset_margin=rm,zero_stress_margin=zm,min_retention=float(min(1-g*eps)),zero_command_voltage=y0,negative_corner_voltage=ym,positive_corner_voltage=yp))
   perturb=lambda x:np.clip(x+rng.uniform(-radius,radius,x.shape),0,M)
   if kind=='hetero':starts=[('near_A',perturb(A)),('near_B',perturb(B)),('zero',zero.copy()),('near_zero',rng.uniform(0,radius,zero.shape))]
   elif kind=='reset':starts=[(f'near_{name}_{j}',perturb(x)) for name,x in [('A',A),('B',B)] for j in range(2)]
   else:starts=[('zero',zero.copy()),('upper_corner',np.stack([np.full(n,M),np.zeros(n)])),('lower_corner',np.stack([np.zeros(n),np.full(n,M)])),('random',rng.uniform(0,M,zero.shape))]
   T=120 if kind=='standard' else 30
   for start,x in starts:
    b,rat2,p2,cap2,idx2,_,_=bench_for(f,sc);assert np.array_equal(rat,rat2) and np.array_equal(p,p2) and np.array_equal(idx,idx2);X=[];Q=[];Y=[];VA=[];loss=[]
    for t in range(T+1):
     q=rat*cmd(x,HH,r,c);assert np.all(abs(q)<=cap+1e-8);vv,ll=solve(b,p,q);X.append(x.copy());Q.append(q);Y.append(vv[idx]);VA.append(vv);loss.append(ll)
     if t<T:x=np.clip(Z(x,vv[idx],cc,bd,g,eps),0,M)
    X,Q,Y,VA,loss=map(np.asarray,(X,Q,Y,VA,loss));d1=float(np.max(abs(X[-10:]-X[-11:-1])));d2=float(np.max(abs(X[-10:]-X[-12:-2])));cat='fixed' if d1<=tol else ('period2' if d2<=tol else 'unresolved');capstep,phaseerr=capture(X,A,B)
    qcheck=np.clip(-(X[:,0]-X[:,1])@HH/r,-c,c)*rat;st=np.stack([(Y[:-1]-cc)/D-bd,(cc-Y[:-1])/D-bd],axis=1);xcheck=np.clip(X[:-1]+g*(st-eps*X[:-1]),0,M);qe=float(np.max(abs(Q-qcheck)));xe=float(np.max(abs(X[1:]-xcheck)));assert qe<1e-8 and xe<1e-12
    # Capture is measured, not enforced; retain unsuccessful trajectories.
    if kind=='hetero' and start=='zero':assert cat=='fixed' and np.max(abs(X[-1]))<=tol
    name=f'{f}_{label}_{start}';np.savez_compressed(out/(name+'.npz'),x=X,q_kvar=Q,y_monitor_pu=Y,y_all_pu=VA,loss_kw=loss,nodes=np.array(b.nodes));vt=VA[-10:];vm=Y[-10:]
    rows.append(dict(feeder=f,scenario=sc,variant=label,start=start,steps=T,classification=cat,capture_step=capstep,phase_error=phaseerr,tail_lag1=d1,tail_lag2=d2,tail_max_voltage_violation_pu=float(np.max(np.maximum(0,np.maximum(.95-vt,vt-1.05)))),tail_monitor_violation_pu=float(np.max(np.maximum(0,np.maximum(.95-vm,vm-1.05)))),tail_min_pu=float(vt.min()),tail_max_pu=float(vt.max()),command_replay_error_kvar=qe,trail_replay_error=xe,trace=name+'.npz'));print(len(rows),name,cat,capstep,flush=True)
    with (out/'runs.csv').open('w',newline='') as fo:w=csv.DictWriter(fo,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
   (out/'configurations.json').write_text(json.dumps(configs,default=js,indent=2))
(out/'metadata.json').write_text(json.dumps(dict(seed=20261129,solver=dss.Basic.Version(),solve_calls=solves,trajectories=len(rows),updates=sum(r['steps'] for r in rows),stored_states=sum(r['steps']+1 for r in rows),tolerance_trail=tol,solver_tolerance=1e-10,classification_tail=10,initial_perturbation_radius=radius),indent=2));print('DONE',solves,flush=True)
