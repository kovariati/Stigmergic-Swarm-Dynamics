"""Fresh longer replays of the five unresolved standard starts and the extra IEEE33 orbit."""
import argparse,json,sys,csv
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--data',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();root=a.source.resolve();sys.path[:0]=[str(root),str(root/'src')];a.data=a.data.resolve();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);assert not any(out.iterdir())
from feeder_env import FeederBench
configs=json.loads((a.data/'configurations.json').read_text());runs=list(csv.DictReader((a.data/'runs.csv').open()));rows=[];T=600;tol=1e-7
for row in runs:
 if not (row['classification']=='unresolved' or (row['start']=='near_zero' and row['classification']=='period2')):continue
 c=next(k for k in configs if (k['feeder'],k['variant'])==(row['feeder'],row['variant'])); old=np.load(a.data/row['trace']); x=old['x'][0].copy();b=FeederBench(c['feeder']);b.set_exogenous(c['load_multiplier'],c['source_pu']);b.dss.command('Set tolerance=1e-10 maxiterations=100');assert b.dss.dss.Solution.ControlMode()==-1
 H,rat,cap,center,band,g,p=map(np.asarray,[c['H'],c['ratings'],c['c'],c['center_pu'],np.array(c['half_band_pu'])/c['Delta'],np.array(c['beta'])*c['h'],c['p_kw']]);idx=[b.node_index[k] for k in c['monitor_names']];X=[];Q=[];Y=[];VA=[]
 for t in range(T+1):
  q=np.clip(-H.T@(x[0]-x[1])/c['r'],-cap,cap)*rat;v,_=b.apply(p,q);assert np.all(np.isfinite(v));X.append(x.copy());Q.append(q);Y.append(v[idx]);VA.append(v)
  if t<T:
   e=(v[idx]-center)/c['Delta'];x=np.clip((1-g*c['eps'])*x+g*(np.array([e,-e])-band),0,c['M'])
 X,Q,Y,VA=map(np.asarray,(X,Q,Y,VA));lag=np.array([np.max(abs(X[-100:]-X[-100-k:-k])) for k in range(1,33)]);hits=np.where(lag<=tol)[0];period=int(hits[0]+1) if len(hits) else None
 prefix=float(np.max(abs(X[:len(old['x'])]-old['x'])));assert prefix<=1e-7
 qcheck=np.clip(-(X[:,0]-X[:,1])@H/c['r'],-cap,cap)*rat;st=np.stack([(Y[:-1]-center)/c['Delta']-band,(center-Y[:-1])/c['Delta']-band],axis=1);xcheck=np.clip(X[:-1]+g*(st-c['eps']*X[:-1]),0,c['M']);qe=float(np.max(abs(Q-qcheck)));xe=float(np.max(abs(X[1:]-xcheck)));assert qe<1e-8 and xe<1e-12
 np.savez_compressed(out/row['trace'],x=X,q_kvar=Q,y_monitor_pu=Y,y_all_pu=VA,nodes=np.array(b.nodes));v=VA[-100:];rec=dict(feeder=row['feeder'],variant=row['variant'],start=row['start'],steps=T,smallest_observed_period_1_to_32=period,lag1=float(lag[0]),lag2=float(lag[1]),min_lag=float(lag.min()),min_lag_k=int(lag.argmin()+1),prefix_error=prefix,tail_peak_violation_pu=float(np.max(np.maximum(0,np.maximum(.95-v,v-1.05)))),command_replay_error_kvar=qe,trail_replay_error=xe,trace=row['trace']);rows.append(rec);print(rec,flush=True)
(out/'summary.json').write_text(json.dumps(rows,indent=2));
with (out/'summary.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
