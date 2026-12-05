"""Independent vectorized map, tight OpenDSS tolerances. IEEE13 normal coexistence.
Numerical local stability indicators, not an interval certificate."""
import argparse,json,sys
from pathlib import Path
import numpy as np
from scipy.optimize import root as solve_root
from tqdm import tqdm
P=argparse.ArgumentParser();P.add_argument('--root',type=Path,required=True);P.add_argument('--data',type=Path,required=True);a=P.parse_args();root=a.root.resolve();sys.path[:0]=[str(root),str(root/'src')]
from feeder_env import FeederBench,scenario_profile
D=a.data.resolve();src=D/'results/basin13';meta=json.loads((src/'protocol.json').read_text());data=json.loads((src/'summary.json').read_text());out=D/'tight';out.mkdir(exist_ok=True);assert not any(out.iterdir());H=np.array(meta['H']);ratings=np.array(meta['ratings']);m,n=H.shape;lm,source,pvf=scenario_profile(15,30,'normal');p=.82*ratings*pvf;cap=np.sqrt(ratings**2-p**2);eps=.2;M=2.;rng=np.random.default_rng(20261201);results=[];local=[]
def newbench():
 b=FeederBench('IEEE13',sites=meta['sites'],kva=ratings);b.set_exogenous(lm,source);b.dss.command('Set tolerance=1e-10 maxiterations=100');return b,np.array([b.node_index[x] for x in meta['monitors']])
def calc(x,h,b,idx,details=False):
 rawq=-(H.T@(x[:m]-x[m:]))*ratings;q=np.clip(rawq,-cap,cap);va,_=b.apply(p,q);v=va[idx];g=np.r_[(v-1.03)/.01,(.97-v)/.01];z=(1-h*eps)*x+h*g;xp=np.clip(z,0,M)
 return (xp,q,v,va,z,rawq) if details else xp
def jac(x,h,b,idx):
 xp,q,v,va,z,rawq=calc(x,h,b,idx,True);S=((rawq>-cap)&(rawq<cap)).astype(float);J=b.jacobian(p,q,delta=.001)[idx]*ratings[None,:]/.01;Dmat=np.hstack([np.eye(m),-np.eye(m)]);C=(J*S[None,:])@H.T;K=(1-h*eps)*np.eye(2*m)-h*Dmat.T@C@Dmat;R=((z>0)&(z<M)).astype(float);A=R[:,None]*K;return A,float(np.min(np.minimum(abs(z),abs(z-M)))),float(np.min(np.minimum(abs(rawq-cap),abs(rawq+cap))))
for fac in [2.5,4.0]:
 h=fac*meta['h0'];entries=[x for x in data if x['factor']==fac];fixed=next(x for x in entries if x['status']=='settled');cyc=next(x for x in entries if x['status']=='period2');b,idx=newbench();xf=np.load(src/fixed['file'])['x'][-1];xo=np.load(src/cyc['file'])['x'][-1];fx=solve_root(lambda x:calc(x,h,b,idx)-x,xf,tol=1e-10);ox=solve_root(lambda x:calc(calc(x,h,b,idx),h,b,idx)-x,xo,tol=1e-10);xf=np.clip(fx.x,0,M);xo=np.clip(ox.x,0,M);yo=calc(xo,h,b,idx);fres=float(np.linalg.norm(calc(xf,h,b,idx)-xf));ores=float(np.linalg.norm(calc(yo,h,b,idx)-xo));A,mt,mc=jac(xf,h,b,idx);J_phase1,m1,c1=jac(xo,h,b,idx);J_phase2,m2,c2=jac(yo,h,b,idx);record=dict(factor=fac,h=h,fixed_residual=fres,cycle_residual=ores,cycle_amplitude=float(np.linalg.norm(yo-xo)),fixed_spectral_radius=float(max(abs(np.linalg.eigvals(A)))),cycle_two_step_spectral_radius=float(max(abs(np.linalg.eigvals(J_phase2@J_phase1)))),fixed_trail_clip_distance=mt,fixed_command_clip_distance_kvar=mc,cycle_trail_clip_distance=min(m1,m2),cycle_command_clip_distance_kvar=min(c1,c2),fixed_root_success=bool(fx.success),cycle_root_success=bool(ox.success),fixed=xf.tolist(),cycle_phase0=xo.tolist(),cycle_phase1=yo.tolist());local.append(record);(out/'local.json').write_text(json.dumps(local,indent=2));print(record,flush=True)
 # Both saved starts, plus 8 reproducible feasible full-dimensional perturbations near each refined orbit.
 starts=[('original_fixed',np.load(src/fixed['file'])['x'][0]),('original_cycle',np.load(src/cyc['file'])['x'][0])]
 for label,ref in [('fixed',xf),('cycle',xo)]:
  for i in range(8):starts.append((f'{label}_perturb_{i}',np.clip(ref+1e-3*rng.uniform(-1,1,2*m),0,M)))
 for label,x0 in tqdm(starts,desc=f'tight {fac}'):
  b,idx=newbench();x=x0.copy();X=[];Q=[];Y=[];V=[]
  for t in range(601):
   nxt,q,v,va,*_=calc(x,h,b,idx,True);X.append(x.copy());Q.append(q);Y.append(v);V.append([va.min(),va.max()]);x=nxt
  X,Q,Y,V=map(np.asarray,(X,Q,Y,V));s=float(np.linalg.norm(np.diff(X[-51:],axis=0),axis=1).max());l=float(np.linalg.norm(X[-51:][2:]-X[-51:][:-2],axis=1).max());status='settled' if s<1e-6 else ('period2' if l<1e-6 and s>1e-4 else 'unresolved');file=f'{fac}_{label}.npz';np.savez_compressed(out/file,x=X,q=Q,y=Y,vext=V,p=p,cap=cap);results.append(dict(factor=fac,h=h,initial=label,status=status,tail_step=s,tail_lag2=l,monitor_violation=float(np.maximum(.95-Y[-50:],np.maximum(Y[-50:]-1.05,0)).max()),file=file));(out/'summary.json').write_text(json.dumps(results,indent=2))
