"""A1 fixed-diagonal-metric reference tests (Supplement S2). No external steps, search, or AC solves."""
from pathlib import Path
import numpy as np, csv, itertools
ROOT=Path(__file__).resolve().parents[1]
rows=[]
for f in sorted((ROOT/'sensitivity_inputs').glob('*.npz')):
 z=np.load(f); H=z['Gh']; Gs=z['Gs']; B=z['gains']; eps=float(z['eps']);r=float(z['r']); w=np.sqrt(B);K=w[:,None]*H; A=w[None,:,None]*Gs; m,n=H.shape
 a=eps*min(B);L=np.linalg.eigvalsh(eps*np.diag(B)+2/r*K@K.T)[-1];E=2/r*np.linalg.norm(K,2)*max(np.linalg.norm(w[:,None]*(G-H),2) for G in Gs)
 C=max(np.sum(np.linalg.norm(Aj,axis=0)*np.linalg.norm(K,axis=0)-np.sum(Aj*K,axis=0))/r for Aj in A);U=eps*max(B)+2/r*max(np.linalg.norm(Aj,2) for Aj in A)*np.linalg.norm(K,2)
 direct=None;vertices=0
 if n<=12:
  direct=2/(eps*max(B));S=np.array(list(itertools.product([0.,1.],repeat=n)))
  for Aj in A:
   Q=eps*np.diag(B)[None]+(2/r)*(Aj[None]*S[:,None,:])@K.T
   inv=np.linalg.inv(Q); direct=min(direct,float(np.linalg.eigvalsh(inv+inv.transpose(0,2,1))[:,0].min()));vertices+=len(S)
 row=dict(design=f.stem,samples=len(Gs),nominal_ceiling=2/L,E_over_a=E/a,direction_cost_over_a=C/a,direction_ceiling=max(0,2*(a-C)/U**2),direct_ceiling=direct if direct is not None else '',vertex_checks=vertices)
 rows.append(row); print(row,flush=True)
with (ROOT/'analysis_data/fixed_metric_results.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
