"""Exact rational regression of the weakly coupled pair construction; proof in manuscript."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
results=[]
for q in range(1,9):
 m=2*q; delta=Q(1,100*q); h=Q(4,5); b=Q(3,25); eps=Q(1,5)
 H=[[Q(1) if i==j else Q(2,5) if i//2==j//2 else delta for j in range(m)] for i in range(m)]
 def mv(v):return [sum(a*x for a,x in zip(row,v)) for row in H]
 minmargin=Q(100);count=0
 for bits in range(1,2**q):
  u=[Q((bits>>(i//2))&1) for i in range(m)];rho=[-min(Q(1),v) for v in mv(u)]; e=mv(rho)
  z1=[(1-h*eps)*v+h*(w-b) for v,w in zip(u,e)];z2=[h*(-w-b) for w in e]
  assert all(v<0 for v in z1)
  assert all((z>1 if v else z<0) for z,v in zip(z2,u))
  assert sum(abs(x)==1 for x in rho)==sum(u)
  minmargin=min(minmargin,min(-v for v in z1),min(z-1 if v else -z for z,v in zip(z2,u)))
  count+=1
 results.append({'pairs':q,'agents':m,'exact_cycles_checked':count,'min_strict_trail_margin':str(minmargin),'float_margin':float(minmargin)})
(root/'analysis_data/multistability_pairs.json').write_text(json.dumps(results,indent=2))
# Illustrate exact phases and physical command saturation for q=2.
q=2;H=np.full((4,4),.005);np.fill_diagonal(H,1);H[0,1]=H[1,0]=H[2,3]=H[3,2]=.4
U=np.array([[0,0,0,0],[1,1,0,0],[0,0,1,1],[1,1,1,1]])
fig,axs=plt.subplots(1,2,figsize=(8,2.7),layout='constrained')
for ax,mat,title in zip(axs,[U,np.clip(U@H,0,1)],['Occupied trail phase','Absolute actuator command']):
 im=ax.imshow(mat,vmin=0,vmax=1,cmap='Blues',aspect='auto');ax.set_title(title,fontsize=11);ax.set_xticks(range(4),['1','2','3','4']);ax.set_yticks(range(4),['Equilibrium','Pair 1','Pair 2','Both pairs']);
 for i in range(4):
  for j in range(4):ax.text(j,i,f'{mat[i,j]:g}',ha='center',va='center',color='white' if mat[i,j]>.6 else 'black',fontsize=10)
fig.savefig(root/'figures/multistability_pairs.pdf');print(results)
