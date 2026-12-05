"""Independent array-based replay of all stored commands and transitions."""
from pathlib import Path
import json, numpy as np,pandas as pd
D=Path(__file__).resolve().parent;rows=[];groups={};worstq=worstx=0.;nstate=nupdate=ntraj=0;prefix=0.;status_counts={}
for section in ['results','extended','tight']:
 folders=[D/'tight'] if section=='tight' else sorted((D/section).glob('*'))
 for folder in folders:
  if not (folder/'summary.json').exists():continue
  meta=json.loads(((D/'results/basin13' if section=='tight' else folder)/'protocol.json').read_text());H=np.array(meta['H']);s=np.array(meta['ratings']);m,n=H.shape
  data=json.loads((folder/'summary.json').read_text());label=section+'/'+folder.name;groups[label]=len(data)
  for rec in data:
   z=np.load(folder/rec['file']);x,q,y,v=z['x'],z['q'],z['y'],z['vext'];cap=z['cap'];h=rec['h'];eps=rec.get('eps',.2);M=rec.get('M',2.);assert np.isfinite(x).all() and np.isfinite(q).all() and np.isfinite(y).all() and np.isfinite(v).all();assert x.min()>=-1e-12 and x.max()<=M+1e-12 and np.all(abs(q)<=cap+1e-8)
   u=np.clip(-(x[:,:m]-x[:,m:])@H*s[None,:],-cap,cap);g=np.c_[(y-1.03)/.01,(.97-y)/.01];xx=np.clip((1-h*eps)*x[:-1]+h*g[:-1],0,M);eq=float(abs(u-q).max());ex=float(abs(xx-x[1:]).max());assert eq<1e-9 and ex<1e-10;worstq=max(worstq,eq);worstx=max(worstx,ex);nstate+=len(x);nupdate+=len(x)-1;ntraj+=1
   t=x[-51:];step=float(np.linalg.norm(np.diff(t,axis=0),axis=1).max());lag=float(np.linalg.norm(t[2:]-t[:-2],axis=1).max());st='settled' if step<1e-6 else ('period2' if lag<1e-6 and step>1e-4 else 'unresolved');assert st==rec['status'];mon=float(np.maximum(.95-y[-50:],np.maximum(y[-50:]-1.05,0)).max());allv=float(np.maximum(.95-v[-50:,0],np.maximum(v[-50:,1]-1.05,0)).max());assert abs(mon-rec['monitor_violation'])<1e-12
   if section=='extended':
    orig=json.loads((D/'results'/folder.name/'summary.json').read_text());ref=next(k for k in orig if k['scenario']==rec['scenario'] and k['factor']==rec['factor'] and k['initial']==rec['initial']);zx=np.load(D/'results'/folder.name/ref['file']);prefix=max(prefix,float(abs(zx['x']-x[:len(zx['x'])]).max()));assert prefix<1e-10
   rows.append(dict(section=section,**rec,computed_all_violation=allv,cmd_error=eq,update_error=ex))
pd.DataFrame(rows).to_csv(D/'all_runs_audited.csv',index=False);result=dict(trajectories=ntraj,states=nstate,updates=nupdate,groups=groups,max_command_error_kvar=worstq,max_trail_error=worstx,max_extended_prefix_trail_error=prefix);(D/'audit.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
