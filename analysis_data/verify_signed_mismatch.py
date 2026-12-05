"""Independent integer arithmetic and deterministic H/G perturbation audit.
All rows, seeds, and scale definitions are recorded; no AC simulation is invoked.
"""
from pathlib import Path
from itertools import product
import csv,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
out=root/'analysis_data'

def patterns(l):
    return np.repeat(np.array(list(product((-1,0,1), repeat=l)),dtype=np.int64),2,axis=1)

def pair_matrix(l):
    D=100*l; m=2*l
    A=np.ones((m,m),dtype=np.int64)
    for i in range(m):
        A[i,i]=D; A[i,i^1]=40*l
    return A,D

def states(d):return np.concatenate((np.maximum(d,0),np.maximum(-d,0)),axis=-1)

def check_integer(d,target,G,H,Dg,Dh,cap,bnum,bden):
    # h=4/5, epsilon=1/5, M=r=beta=1, rho=-H^T d
    # d, target are signed corner patterns. All denominators positive.
    x=states(d); y=states(target)
    rho=np.clip(-d@H,-cap*Dh,cap*Dh)
    e=rho@G.T
    den=25*Dg*Dh*bden
    z=21*Dg*Dh*bden*x+20*bden*np.concatenate((e,-e),axis=1)-20*bnum*Dg*Dh
    margin=np.where(y==1,z-den,-z)
    assert np.min(margin)>0
    assert np.array_equal(np.clip(z,0,den),y*den)
    return float(margin.min()/den), int(margin.min()), int(den),rho

pairs=[]
for l in range(1,9):
    A,D=pair_matrix(l); d=patterns(l)
    v,num,den,rho=check_integer(d,-d,A,A,D,D,1,3,25)
    assert np.all(np.sum(np.abs(rho)==D,axis=1)==np.sum(d!=0,axis=1))
    assert num*125>=den # margin >= 0.008
    pairs.append(dict(pairs=l,agents=2*l,nonzero_cycles=(3**l-1)//2,phases_checked=len(d),margin=v,margin_num=num,margin_den=den))

rings=[]
for q in range(2,33):
    Q=np.zeros((q,q),dtype=np.int64)
    for j in range(q-1):Q[j+1,j]=1
    Q[0,q-1]=-1
    G=np.eye(q,dtype=np.int64)-4*Q; H=np.eye(q,dtype=np.int64)
    d=np.zeros((2*q,q),dtype=np.int64);d[0,0]=1
    for k in range(1,2*q):d[k]=Q@d[k-1]
    y=np.roll(d,-1,axis=0)
    assert np.array_equal(d@Q.T,y) and len({tuple(row) for row in d})==2*q
    # verify zero too; cap=2, b=3/5
    d=np.vstack((d,np.zeros(q,dtype=np.int64)));y=np.vstack((y,np.zeros(q,dtype=np.int64)))
    v,num,den,rho=check_integer(d,y,G,H,2,1,2,3,5)
    assert np.max(np.abs(rho))<2 and num*25>=den
    rings.append(dict(agents=q,period=2*q,phases_checked=len(d)-1,margin=v,margin_num=num,margin_den=den))

# Perturb the two matrices independently, fixing every other parameter.
# Exactly 240 draws at each combined budget ratio. For each draw sample ell uniformly
# from {2,3,4,5}, split budget uniformly between G and H, and use dense Gaussian directions
# normalized by their induced infinity norm (transpose norm for H).
rng=np.random.default_rng(20261130)
rows=[]; archived_G=[]; archived_H=[]; archived_margins=[]; archived_sizes=[]
for ratio in (.25,.75,1.25,4.,16.):
    for t in range(240):
        l=int(rng.integers(2,6)); A,D=pair_matrix(l);A=A.astype(float)/D;d=patterns(l);x=states(d);y=states(-d)
        split=float(rng.uniform()); budget=.01*ratio
        E=rng.normal(size=A.shape); E*=budget*split/np.max(np.sum(abs(E),axis=1))
        J=rng.normal(size=A.shape); J*=budget*(1-split)/(1.42*np.max(np.sum(abs(J),axis=0)))
        G=A+E;H=A+J;rho=np.clip(-d@H,-1,1);e=rho@G.T
        z=.84*x+.8*(np.concatenate((e,-e),axis=1)-.12)
        margins=np.where(y==1,z-1,-z).min(axis=1)
        valid=margins>0
        archived_sizes.append(2*l)
        archived_G.append(np.pad(G,((0,10-2*l),(0,10-2*l))))
        archived_H.append(np.pad(H,((0,10-2*l),(0,10-2*l))))
        archived_margins.append(np.pad(margins,(0,243-len(d)),constant_values=np.nan))
        assert valid[len(d)//2] # zero
        if ratio<1:assert valid.all()
        rows.append(dict(ratio=ratio,draw=t,pairs=l,split=split,delta_G=float(np.max(np.sum(abs(E),axis=1))),delta_HT=float(np.max(np.sum(abs(J),axis=0))),phases=len(d),strict_phases=int(valid.sum()),all_phases_strict=bool(valid.all()),min_margin=float(margins.min())))
with (out/'signed_mismatch_draws.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
groups=[]
for ratio in (.25,.75,1.25,4.,16.):
    a=[r for r in rows if r['ratio']==ratio]
    groups.append(dict(ratio=ratio,configs=len(a),all_phases_strict=sum(r['all_phases_strict'] for r in a),phases=sum(r['phases'] for r in a),strict_phases=sum(r['strict_phases'] for r in a),min_margin=min(r['min_margin'] for r in a)))
np.savez_compressed(out/'signed_mismatch_arrays.npz', sizes=np.array(archived_sizes), G=np.array(archived_G), H=np.array(archived_H), margins=np.array(archived_margins))
report=dict(seed=20261130,numpy_version=np.__version__,pairs=pairs,rings=rings,mismatch=groups)
(out/'signed_mismatch.json').write_text(json.dumps(report,indent=2)+'\n')
# Figure: ternary phases up to global reversal for ell=2; entries signed, not amplitudes of both trails.
d=np.array([[0,0],[1,0],[0,1],[1,1],[1,-1]])
d=np.repeat(d,2,axis=1);A,D=pair_matrix(2);rho=np.clip(-d@A/D,-1,1)
fig,axs=plt.subplots(1,2,figsize=(8,3.0),layout='constrained')
for ax,mat,title in zip(axs,[d,rho],['Signed trail difference','Signed actuator command']):
    ax.imshow(mat,vmin=-1,vmax=1,cmap='RdBu_r',aspect='auto');ax.set_title(title,fontsize=11)
    ax.set_xticks(range(4),['1','2','3','4']);ax.set_yticks(range(5),['Equilibrium','Pair 1','Pair 2','In phase','Opposite phase'])
    for i in range(5):
        for j in range(4): ax.text(j,i,f'{mat[i,j]:g}',ha='center',va='center',color='white' if abs(mat[i,j])>.6 else 'black',fontsize=10)
fig.savefig(root/'figures/multistability_signed.pdf');plt.close(fig)
print(json.dumps(report,indent=2))
