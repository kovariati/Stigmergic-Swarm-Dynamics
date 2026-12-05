"""Standard-band step ablation at fixed allocation parameters and identical starts."""
from pathlib import Path
import sys,json,csv,argparse
import numpy as np
import opendssdirect as dss
root=Path(__file__).resolve().parents[1]; sys.path[:0]=[str(root/'campaigns/plant_model'),str(root/'campaigns/plant_model/src')]
from feeder_env import FeederBench
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);assert not any(out.iterdir())
configs=json.loads((root/'targeted_ac/data/configurations.json').read_text()); rows=[];T=300
for c in configs:
 if c['variant']!='standard_nominal':continue
 f=c['feeder'];H,rat,cap,center,beta,pkw=map(np.asarray,[c['H'],c['ratings'],c['c'],c['center_pu'],c['beta'],c['p_kw']]);M=c['M'];r=c['r'];eps=c['eps'];D=c['Delta'];band=np.array(c['half_band_pu'])/D
 for h in [.8,.4,.2,.1,.05]:
  g=h*beta;assert np.min(1-g*eps)>=0
  for start in ['zero','upper_corner','lower_corner','random']:
   x=np.load(root/'targeted_ac/data'/f'{f}_standard_nominal_{start}.npz')['x'][0].copy()
   b=FeederBench(f);b.set_exogenous(c['load_multiplier'],c['source_pu']);b.dss.command('Set tolerance=1e-10 maxiterations=100');assert b.dss.dss.Solution.ControlMode()==-1
   idx=[b.node_index[k] for k in c['monitor_names']];X=[];Q=[];Y=[];VA=[]
   for t in range(T+1):
    q=np.clip(-H.T@(x[0]-x[1])/r,-cap,cap)*rat;v,_=b.apply(pkw,q);assert np.all(np.isfinite(v));X.append(x.copy());Q.append(q);Y.append(v[idx]);VA.append(v)
    if t<T:
     e=(v[idx]-center)/D;x=np.clip((1-g*eps)*x+g*(np.array([e,-e])-band),0,M)
   X,Q,Y,VA=map(np.asarray,(X,Q,Y,VA));lag=np.array([np.max(abs(X[-50:]-X[-50-k:-k])) for k in range(1,33)]);hits=np.where(lag<=1e-7)[0];period=int(hits[0]+1) if len(hits) else 0
   vt=VA[-50:];vm=Y[-50:];qcheck=np.clip(-(X[:,0]-X[:,1])@H/r,-cap,cap)*rat;st=np.stack([(Y[:-1]-center)/D-band,(center-Y[:-1])/D-band],axis=1);xcheck=np.clip(X[:-1]+g*(st-eps*X[:-1]),0,M);qe=float(np.max(abs(Q-qcheck)));xe=float(np.max(abs(X[1:]-xcheck)));assert qe<1e-8 and xe<1e-12
   name=f'{f}_h{h:g}_{start}';np.savez_compressed(out/(name+'.npz'),x=X,q_kvar=Q,y_monitor_pu=Y,y_all_pu=VA,nodes=np.array(b.nodes));rows.append(dict(feeder=f,h=h,alpha=M/r,sigma=eps*M,tau=h/M,start=start,steps=T,period=period,lag1=lag[0],lag2=lag[1],tail_all_violation=float(np.max(np.maximum(0,np.maximum(.95-vt,vt-1.05)))),tail_monitor_violation=float(np.max(np.maximum(0,np.maximum(.95-vm,vm-1.05)))),command_replay_error=qe,trail_replay_error=xe,trace=name+'.npz'));print(len(rows),name,period,flush=True)
   with (out/'runs.csv').open('w',newline='') as fo:w=csv.DictWriter(fo,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(out/'metadata.json').write_text(json.dumps(dict(solver=dss.Basic.Version(),steps=T,runs=len(rows),updates=len(rows)*T,stored_states=len(rows)*(T+1),tail=50,lag_max=32,tolerance=1e-7),indent=2))
