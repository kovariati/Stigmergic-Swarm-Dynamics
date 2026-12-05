"""Targeted IEEE123 capacitance-sign and arithmetic-order sensitivity audit.
All inputs and initial states are the archived standard-band step-study inputs.
The original feeder is never modified. The alternative feeder differs in one
C21 sign only; no sensitivity matrix is re-identified. Output includes full
trajectories and lag scores. Usage: python extended_studies/verify_model_sensitivity.py --out DIR [--case INDEX]
"""
from pathlib import Path
import sys, json, csv, argparse, tempfile, dataclasses, hashlib, os
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'campaigns/plant_model'),str(ROOT/'campaigns/plant_model/src'),str(Path(__file__).resolve().parent)]
from feeder_env import FeederBench
from dss_backend.feeder_configs import FEEDER_CONFIGS, resolve_dss_path
import opendssdirect as dss
p=argparse.ArgumentParser(); p.add_argument('--out',type=Path,required=True); p.add_argument('--case',type=int); a=p.parse_args(); out=a.out.resolve(); out.mkdir(parents=True,exist_ok=True)
c=next(x for x in json.loads((ROOT/'targeted_ac/data/configurations.json').read_text()) if x['feeder']=='IEEE123' and x['variant']=='standard_nominal')
H,rat,cap,center,beta,pkw=map(np.asarray,[c['H'],c['ratings'],c['c'],c['center_pu'],c['beta'],c['p_kw']]); M,r,eps,D=c['M'],c['r'],c['eps'],c['Delta']; band=np.asarray(c['half_band_pu'])/D
T=3000; tail=50; tol=1e-7
cases=[('sign',h,s) for h in (.8,.05) for s in ('zero','lower_corner','random')]+[('order',.8,'lower_corner')]
orig=resolve_dss_path('IEEE123'); raw=orig.read_bytes(); old=b'| 0.585011253 3.004631862'; new=b'| -0.585011253 3.004631862'; assert raw.count(old)==1
rows=[]
for j,(mode,h,start) in enumerate(cases):
    if a.case is not None and j!=a.case: continue
    with tempfile.TemporaryDirectory() as td:
        td=Path(td); alt=td/'IEEE123_sign.dss'; alt.write_bytes(raw.replace(old,new)); orig_cfg=FEEDER_CONFIGS['IEEE123']; cwd=Path.cwd()
        try:
            if mode=='sign': FEEDER_CONFIGS['IEEE123']=dataclasses.replace(orig_cfg,dss_filename=str(alt))
            b=FeederBench('IEEE123'); b.set_exogenous(c['load_multiplier'],c['source_pu']); b.dss.command('Set tolerance=1e-10 maxiterations=100'); assert b.dss.dss.Solution.ControlMode()==-1
            ref=np.load(ROOT/'extended_studies/step_results'/f'IEEE123_h{h:g}_{start}.npz'); x=ref['x'][0].copy(); idx=[b.node_index[k] for k in c['monitor_names']]; g=h*beta; X=[]; Q=[]; Y=[]
            for t in range(T+1):
                q=np.clip(-H.T@(x[0]-x[1])/r,-cap,cap)*rat; v=np.asarray(b.apply(pkw,q)[0]); X.append(x.copy()); Q.append(q); Y.append(v[idx]);
                if t<T:
                    e=(v[idx]-center)/D; stress=np.array([e,-e])-band
                    x=np.clip(x+g*(stress-eps*x) if mode=='order' else (1-g*eps)*x+g*stress,0,M)
            X,Q,Y=map(np.asarray,(X,Q,Y)); dx=np.max(abs(X-ref['x']),axis=(1,2)); dq=float(np.max(abs(Q-ref['q_kvar']))); dy=float(np.max(abs(Y-ref['y_monitor_pu']))); first=np.flatnonzero(dx>.01)
            def classify(X):
                lags=np.array([np.max(abs(X[-tail:]-X[-tail-k:-k])) for k in range(1,33)]); hits=np.where(lags<=tol)[0]; return (int(hits[0]+1) if len(hits) else 0),lags
            per,lag=classify(X); rp,rlag=classify(ref['x']); name=f'{mode}_h{h:g}_{start}'
            np.savez_compressed(out/(name+'.npz'),x=X,q_kvar=Q,y_monitor_pu=Y,lag=lag,reference_lag=rlag,dx=dx)
            row=dict(mode=mode,h=h,start=start,updates=T,period=per,reference_period=rp,max_trail_difference=float(dx.max()),max_command_difference_kvar=dq,max_monitor_difference_pu=dy,first_trail_difference_gt_0p01=int(first[0]) if len(first) else None,final_trail_difference=float(dx[-1]),trace=name+'.npz'); rows.append(row); print(row,flush=True)
        finally:
            FEEDER_CONFIGS['IEEE123']=orig_cfg; os.chdir(cwd)
assert orig.read_bytes()==raw
with (out/'summary.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
(out/'metadata.json').write_text(json.dumps(dict(solver=dss.Basic.Version(),original_sha256=hashlib.sha256(raw).hexdigest(),alternative_sha256=hashlib.sha256(raw.replace(old,new)).hexdigest(),updates=T,tail=tail,max_lag=32,lag_tolerance=tol),indent=2))
