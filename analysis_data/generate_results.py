"""Reproduce added affine sweeps and vector plots. AC figure inputs are recomputed from the stored campaign tables, not new AC simulations."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
import csv, json
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'analysis_data'; FIG=ROOT/'figures'
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'axes.titlesize':10,'legend.fontsize':8,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'savefig.bbox':'tight','savefig.pad_inches':.06})
BLUE='#215b8a'; ORANGE='#c66a24'; TEAL='#178b84'; GRAY='#6d747d'
def save(fig,name):
    for fmt in ('pdf','svg'): fig.savefig(FIG/f'{name}.{fmt}')
    plt.close(fig)
def write_csv(name,header,rows):
    with open(DATA/name,'w',newline='') as f:
        w=csv.writer(f);w.writerow(header);w.writerows(rows)
# Two-agent map: x[:,0,:] upper trails, x[:,1,:] lower trails.
# H=[[1,c],[c,1]], G=diag(1+eta,1-eta) H, p=0, b=.1,
# eps=.2, r=c_k=M=beta_i=1.
rng=np.random.default_rng(20261129)
starts=np.concatenate([np.zeros((1,2,2)),np.array([[[1,1],[0,0]],[[0,0],[1,1]]]),rng.uniform(0,.01,(4,2,2)),rng.uniform(0,1,(57,2,2))])
np.save(DATA/'initial_trails.npy',starts)

def sweep(x0,cs,hs,etas):
    c,h,eta=np.broadcast_arrays(cs,hs,etas); sh=c.shape
    c,h,eta=[a.ravel()[:,None] for a in (c,h,eta)]
    x=np.broadcast_to(x0,(len(c),)+x0.shape).copy(); old=x.copy(); m1=np.zeros(x.shape[:2]); m2=m1.copy()
    for t in range(600):
        d=x[:,:,0]-x[:,:,1]
        u=np.clip(-(d[:,:,0]+c*d[:,:,1]),-1,1); v=np.clip(-(c*d[:,:,0]+d[:,:,1]),-1,1)
        e=np.stack(((1+eta)*(u+c*v),(1-eta)*(c*u+v)),axis=-1)
        new=np.clip((1-.2*h[:,:,None,None])*x+h[:,:,None,None]*(np.stack((e,-e),axis=2)-.1),0,1)
        if t>=550:
            m1=np.maximum(m1,np.linalg.norm((new-x).reshape(len(c),len(x0),4),axis=-1));m2=np.maximum(m2,np.linalg.norm((new-old).reshape(len(c),len(x0),4),axis=-1))
        old,x=x,new
    zero=np.max(x,axis=(2,3))<1e-8
    settled=(m1<1e-6)&zero; cycle=(m2<1e-6)&(m1>1e-4)
    assert not np.any(settled&cycle)
    labels=np.where(settled,0,np.where(cycle,1,2)).reshape(sh+(len(x0),))
    return labels,x.reshape(sh+x0.shape)

def scalar_reference(x,c,h,eta):
    H=np.array([[1,c],[c,1]]); G=np.diag([1+eta,1-eta])@H
    tail=[]
    for t in range(600):
        rho=np.clip(-H.T@(x[0]-x[1]),-1,1); e=G@rho
        x=np.clip(x+h*(np.stack([e,-e])-.1-.2*x),0,1)
        if t>=548: tail.append(x.copy())
    a=np.array(tail); m1=np.max(np.linalg.norm((a[2:]-a[1:-1]).reshape(-1,4),axis=1));m2=np.max(np.linalg.norm((a[2:]-a[:-2]).reshape(-1,4),axis=1))
    cl=0 if m1<1e-6 and np.max(x)<1e-8 else 1 if m2<1e-6 and m1>1e-4 else 2
    return cl,x
hs=np.linspace(.25,1.25,41);cs=np.linspace(0,.8,33);etas=np.linspace(0,.4,21)
a,x=sweep(starts,cs[None,:],hs[:,None],0); print('Matched grid finished',flush=True)
b,y=sweep(starts,.4,hs[:,None],etas[None,:]); print('Mismatch grid finished',flush=True)
# Check all grid points in eta=0 coincide and the guaranteed contraction region contains only zero trajectories.
assert np.array_equal(a[:,16],b[:,0]); assert np.all(a[hs[:,None]<2/(.2+2*(1+cs[None,:])**2)]==0)
# Independent matrix implementation of 32 cases, away from classification ambiguity.
for _ in range(32):
    i=int(rng.integers(len(hs))); j=int(rng.integers(len(etas))); k=int(rng.integers(len(starts)))
    cl,end=scalar_reference(starts[k].copy(),.4,hs[i],etas[j]); assert cl==b[i,j,k]; assert np.max(np.abs(end-y[i,j,k]))<1e-9
np.savez_compressed(DATA/'affine_grid.npz',h=hs,coupling=cs,eta=etas,matched_class=a,mismatch_class=b)
rows=[]
for name,axis,arr in [('matched',cs,a),('row_scaled',etas,b)]:
    for i,h in enumerate(hs):
        for j,z in enumerate(axis):
            rows.append([name,h,z,*[np.sum(arr[i,j]==k) for k in range(3)]])
write_csv('affine_grid_counts.csv',['case','h','coupling_or_eta','zero','period_two','other'],rows)
summary={}
for name,arr in [('matched',a),('mismatch',b)]:
    summary[name]={'configurations':int(np.prod(arr.shape[:-1])),'trajectories':int(arr.size),'zero':int((arr==0).sum()),'period_two':int((arr==1).sum()),'other':int((arr==2).sum()),'mixed':int(((arr==0).any(-1)&(arr==1).any(-1)).sum())}
summary['h_0.8']={'uncoupled':np.bincount(a[22,0],minlength=3).tolist(),'coupled':np.bincount(a[22,16],minlength=3).tolist(),'mismatch_0.4':np.bincount(b[22,-1],minlength=3).tolist()}
# Plot both grids; all counts from executed trajectories, not basin probabilities.
fig,axs=plt.subplots(1,2,figsize=(7.1,2.95),layout='constrained')
for ax,axis,arr,title,xlabel in zip(axs,[cs,etas],[a,b],['(a) Matched sensitivities','(b) Unequal true row scales'],['Pairwise coupling $c_0$','Row-scale asymmetry $\\eta$']):
    mesh=ax.pcolormesh(axis,hs,(arr==1).sum(-1),shading='nearest',cmap='viridis',vmin=0,vmax=64,rasterized=True)
    ax.set(xlabel=xlabel,ylabel='Common update step $h$',title=title,xlim=(axis.min(),axis.max()),ylim=(hs.min(),hs.max()))
cc=np.linspace(0,.8,300);g=1+cc; axs[0].plot(cc,2/(.2+2*g*g),color='white',lw=1.6,ls='--',label='Contraction ceiling');axs[0].plot(cc,1/(g*(g-.1)),color='#f4a261',lw=1.8,label='Synchronous cycle boundary');axs[0].legend(loc='upper right',framealpha=.95,fontsize=7)
fig.colorbar(mesh,ax=axs,label='Period-two starts / 64',ticks=[0,16,32,48,64],shrink=.86);save(fig,'affine_regime_sweep')
# Deterministic two-dimensional initial-state slices with both lower trails zero.
vals=np.linspace(0,1,101);u1,u2=np.meshgrid(vals,vals); slice_starts=np.stack([np.stack([u1.ravel(),u2.ravel()],axis=-1),np.zeros((u1.size,2))],axis=1)
sli,_=sweep(slice_starts,.4,np.array([.8,.8]),np.array([0,.4])); np.savez_compressed(DATA/'initial_state_slices.npz',values=vals,eta=[0,.4],classes=sli)
summary['slices']=[np.bincount(row,minlength=3).tolist() for row in sli]
fig,axs=plt.subplots(1,2,figsize=(6.3,3.0),layout='constrained'); cmap=ListedColormap([TEAL,ORANGE,GRAY]); norm=BoundaryNorm([-.5,.5,1.5,2.5],3)
for i,ax in enumerate(axs):
    im=ax.pcolormesh(vals,vals,sli[i].reshape(u1.shape),cmap=cmap,norm=norm,shading='nearest',rasterized=True);ax.set(xlabel=r'Initial upper trail $\mu_1^+$',ylabel=r'Initial upper trail $\mu_2^+$',title=['(a) Matched: $\\eta=0$','(b) Mismatched: $\\eta=0.4$'][i],aspect='equal')
from matplotlib.patches import Patch
axs[0].legend(handles=[Patch(color=TEAL,label='Zero'),Patch(color=ORANGE,label='Period two'),Patch(color=GRAY,label='Other')],loc='upper left',fontsize=7,framealpha=.95);save(fig,'affine_initial_slices')
(DATA/'affine_summary.json').write_text(json.dumps(summary,indent=2)); print(json.dumps(summary,indent=2),flush=True)
# Analytical results from the exact formulas and Supplement S1.
fig,axs=plt.subplots(1,2,figsize=(7.1,2.7),layout='constrained')
n=np.array([2,4,8,16,32]);g=1+.1*(n-1); hnom=2/(.2+2*g*g); hc=1/(g*(g-.1)); gfix=1.4
ax=axs[0];ax.plot(n,hnom,'o-',color=BLUE,label='Contraction ceiling, fixed pair');ax.plot(n,hc,'s-',color=ORANGE,label='Cycle boundary, fixed pair');ax.axhline(2/(.2+2*gfix*gfix),color=BLUE,ls='--',label='Contraction, fixed row sum');ax.axhline(1/(gfix*(gfix-.1)),color=ORANGE,ls='--',label='Cycle, fixed row sum');ax.axhline(.8,color=GRAY,ls=':',label='Example step $h=0.8$');ax.set(xscale='log',xticks=n,xticklabels=n,ylabel='Step threshold',xlabel='Agents $n$',title='(a) Population and coupling');ax.legend(fontsize=6.7,loc='upper right');ax.grid(axis='y',alpha=.15)
eps=np.linspace(.01,1,200); ax=axs[1];
for c,M,color,lab in [(1,1,BLUE,'$c=M=1$'),(.2,1,ORANGE,'$c=0.2, M=1$'),(1,.25,TEAL,'$c=1, M=0.25$')]:
    # g=r=1, p-b=.5: solve leak*mu + min(mu,c) = .5, clip mu to M.
    mu=np.where(.5/(eps+1)<=c,.5/(eps+1),(.5-c)/eps);mu=np.clip(mu,0,M);res=.5-np.minimum(mu,c)
    ax.plot(eps,res,color=color,label=lab,lw=1.7)
ax.set(xlabel='Leakage $\\varepsilon$',ylabel='Equilibrium residual $e-b$',title='(b) Leakage and saturation');ax.grid(axis='y',alpha=.15);ax.legend(loc='lower right',fontsize=7);save(fig,'analytical_tradeoffs')
# Recompute the AC summary figures directly from the stored campaign tables.
import subprocess, sys
subprocess.run([sys.executable,str(DATA/'plot_ac_summaries.py')],check=True)
