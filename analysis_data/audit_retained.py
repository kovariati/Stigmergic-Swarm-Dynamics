"""Recompute retained trajectory totals and replay diagnostics from included data; no AC solves."""
from pathlib import Path
import csv,json,sys,subprocess
import numpy as np
R=Path(__file__).resolve().parents[1]; C=R/'campaigns'; base=C/'baseline'; follow=C/'followup'; v4=C/'retuning'; target=R/'targeted_ac'
for script in [base/'audit_results.py',follow/'audit_followup.py']:
 subprocess.run([sys.executable,str(script)],check=True)
b=json.loads((base/'audit.json').read_text()); f=json.loads((follow/'audit.json').read_text()); ns=nu=nr=0; qerr=xerr=prefix=0.; old_H=[]
for folder in (base/'results').iterdir():
 if folder.is_dir():
  for s in json.loads((folder/'summary.json').read_text()):old_H.append(np.array(s['H']))
for gain in ['uniform','row_normalized']:
 folder=base/'long'/gain;s=json.loads((folder/'summary.json').read_text())[0];H=np.array(s['H']);cap=np.array(s['cap']);power=np.array(s['p']);rating=np.sqrt(power**2+cap**2);B=np.array(s['gains']);h=s['h'];m=len(B);old_H.append(H)
 old={};new={}
 for line in (base/'results'/f'IEEE13_high_load_{gain}'/'traces.jsonl').open():
  a=json.loads(line)
  if a['factor']==.5:old.setdefault(a['initial'],[]).append(a)
 for line in (folder/'traces.jsonl').open():
  a=json.loads(line);new.setdefault(a['initial'],[]).append(a)
 for i,rec in sorted(new.items()):
  x=np.array([a['x'] for a in rec]);q=np.array([a['q'] for a in rec]);y=np.array([a['v'] for a in rec]);g=h*np.r_[B,B];stress=np.c_[(y[:-1]-1.03)/.01,(.97-y[:-1])/.01]
  qerr=max(qerr,float(abs(np.clip(-(x[:,:m]-x[:,m:])@H*rating,-cap,cap)-q).max()));xerr=max(xerr,float(abs(np.clip((1-.2*g)*x[:-1]+g*stress,0,2)-x[1:]).max()));prefix=max(prefix,float(abs(x[:601]-np.array([a['x'] for a in old[i]])).max()));ns+=len(x);nu+=len(x)-1;nr+=1
assert (nr,ns,nu)==(12,36012,36000) and prefix==0 and qerr<1e-8 and xerr<1e-10
long=dict(trajectories=nr,states=ns,updates=nu,max_command_error_kvar=qerr,max_trail_error=xerr,prefix_error=prefix)
ns=nu=nr=0;qerr=xerr=0.
for row in csv.DictReader(open(v4/'results/tuned_summary.csv')):
 z=np.load(v4/'results'/f"{row['layout']}_monitors.npz");H=z['H'];rating=z['ratings'];cap=z['cap'];m=len(z['idx']);old_H.append(H);t=np.load(v4/'results'/f"tuned_{row['layout']}_{row['start']}.npz");X,Q,Y=t['x'],t['q'],t['y'];h,r,eps,M=[float(row[k]) for k in ['h','r','eps','M']];stress=np.c_[(Y[:-1]-1.03)/.01,(.97-Y[:-1])/.01]
 qerr=max(qerr,float(abs(np.clip(-(X[:,:m]-X[:,m:])@H/r,-cap/rating,cap/rating)*rating-Q).max()));xerr=max(xerr,float(abs(np.clip(X[:-1]+h*(stress-eps*X[:-1]),0,M)-X[1:]).max()));nr+=1;ns+=len(X);nu+=len(X)-1
assert (nr,ns,nu)==(6,15006,15000) and qerr<1e-8 and xerr<1e-10
tuned=dict(trajectories=nr,states=ns,updates=nu,max_command_error_kvar=qerr,max_trail_error=xerr)
for folder in [follow/'results',follow/'extended']:
 for p in folder.glob('*/protocol.json'):old_H.append(np.array(json.loads(p.read_text())['H']))
configs=json.loads((target/'data/configurations.json').read_text()); matches=[]; distances=[]
for c in configs:
 H=np.asarray(c['H']);d=[float(np.max(abs(H-A))) for A in old_H if A.shape==H.shape];distances.append(min(d) if d else None)
 if any(x==0 for x in d):matches.append([c['feeder'],c['variant']])
# identical H is necessary (not sufficient) for an identical full controller configuration.
assert not matches
res={}
for section in ['data','followup']:
 ns=nu=nr=0;qerr=xerr=prefix=0.
 for p in sorted((target/section).glob('*.npz')):
  c=next(c for c in configs if p.stem.startswith(c['feeder']+'_'+c['variant']+'_'));z=np.load(p);X=z['x'];Y=z['y_monitor_pu'];Q=z['q_kvar'];H=np.array(c['H']);rat=np.array(c['ratings']);cap=np.array(c['c']);g=c['h']*np.array(c['beta']);e=(Y[:-1]-c['center_pu'])/c['Delta'];band=np.array(c['half_band_pu'])/c['Delta'];rho=np.clip(-(X[:,0,:]-X[:,1,:])@H/c['r'],-cap,cap);Z=(1-g*c['eps'])*X[:-1]+g*(np.stack([e,-e],axis=1)-band)
  qerr=max(qerr,float(abs(rho*rat-Q).max()));xerr=max(xerr,float(abs(np.clip(Z,0,c['M'])-X[1:]).max()));nr+=1;ns+=len(X);nu+=len(X)-1
  if section=='followup':
   orig=np.load(target/'data'/p.name)['x'];prefix=max(prefix,float(abs(orig-X[:len(orig)]).max()))
 assert qerr<1e-8 and xerr<1e-10 and prefix==0
 res[section]=dict(trajectories=nr,states=ns,updates=nu,max_command_error_kvar=qerr,max_trail_error=xerr,prefix_error=prefix)
assert (res['data']['trajectories'],res['followup']['trajectories'])==(60,6)
old={k:sum(d[k] for d in [b,f,long,tuned]) for k in ['trajectories','states','updates']};new={k:sum(d[k] for d in res.values()) for k in old};assert old==dict(trajectories=639,states=411639,updates=411000) and new==dict(trajectories=66,states=6546,updates=6480)
report=dict(baseline=b,followup=f,long=long,tuned=tuned,targeted=res,original_total=old,targeted_total=new,combined={k:old[k]+new[k] for k in old},targeted_configurations=len(configs),older_matrix_records=len(old_H),targeted_exact_H_matches=matches,min_H_entrywise_max_difference=min(d for d in distances if d is not None))
(R/'analysis_data/retained_audit.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
