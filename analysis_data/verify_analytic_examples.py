"""Deterministic tests of revised analytical results and figure generation.
Finite precision regression, not a proof or a physical validation.
Run from any directory: python analysis_data/verify_analytic_examples.py
"""
from pathlib import Path
import csv,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]; out=root/'analysis_data'; rng=np.random.default_rng(20261129)

def make(H,G,h,b, beta=1.,p=0.,eps=.2,M=1.,c=1.,r=1.):
    H,G=np.array(H),np.array(G); m,n=H.shape
    b=np.broadcast_to(b,(m,)); beta=np.broadcast_to(beta,(m,)); p=np.broadcast_to(p,(m,)); c=np.broadcast_to(c,(n,)); gamma=h*beta; a=1-gamma*eps
    assert np.min(a)>=0
    def rho(x):return np.clip(-H.T@(x[0]-x[1])/r,-c,c)
    def Z(x):
        e=p+G@rho(x); return a*x+gamma*(np.array([e,-e])-b)
    return Z,lambda x:np.clip(Z(x),0,M),rho

def test_capture(F,A,B,radius,count=128):
    maxerr=0.
    for X in (A,B):
        for _ in range(count):
            x=np.clip(X+rng.uniform(-radius,radius,X.shape),0,1)
            x=F(F(x)); maxerr=max(maxerr,float(np.max(abs(x-X))))
    assert maxerr<1e-12
    return maxerr
H=np.array([[1.1,-.2],[.5,.9],[-.2,.7]])
G=np.array([[1.6,-.2],[.4,1.],[-.3,1.7]])
assert np.allclose(H.sum(axis=0),1.4) and np.allclose(G.sum(axis=1),1.4)
rows=[]
for h in (.65,.8):
    Z,F,rho=make(H,G,h,.1); d=min(1,h*1.3); A=np.array([[d]*3,[0]*3]); B=A[::-1].copy()
    assert np.allclose(F(A),B) and np.allclose(F(B),A)
    err=test_capture(F,A,B,.02)
    rows.append(dict(case=f'rectangular_h{h}',h=h,amplitude_A=A[0].tolist(),amplitude_B=B[1].tolist(),radius=.02,starts=256,max_capture_error=err,reset_margin=float(min(-Z(A)[0].max(),-Z(B)[1].max()))))
# Heterogeneous witness without row/column sum identities; unequal bands, gains, caps and offsets.
HH=H+np.array([[.03,.01],[-.02,.04],[.01,-.02]])
GG=G+np.array([[.02,.03],[-.01,.04],[.04,-.03]])
h=.65; b=np.array([.09,.11,.12]); beta=np.array([.98,1.02,1.01]); p=np.array([.01,-.015,.005]); c=np.array([1.,.98]); gam=h*beta
Z,F,rho=make(HH,GG,h,b,beta,p,c=c)
A=np.array([np.clip(gam*(p+GG@c-b),0,1),np.zeros(3)]); B=np.array([np.zeros(3),np.clip(gam*(-p+GG@c-b),0,1)])
assert np.all(HH.T@A[0]>c) and np.all(HH.T@B[1]>c)
assert np.all(Z(A)[0]<0) and np.all(Z(B)[1]<0)
assert np.allclose(F(A),B) and np.allclose(F(B),A) and np.array_equal(F(np.zeros_like(A)),np.zeros_like(A))
err=test_capture(F,A,B,.015)
rows.append(dict(case='heterogeneous',h=h,amplitude_A=A[0].tolist(),amplitude_B=B[1].tolist(),radius=.015,starts=256,max_capture_error=err,reset_margin=float(min(-Z(A)[0].max(),-Z(B)[1].max())),actuator_margin=float(min((HH.T@A[0]-c).min(),(HH.T@B[1]-c).min()))))
# Abstract zero-reset case realized by the original trail map with nonzero offset.
# Find explicit scalar parameters: p=.3, b=.2, h=.8, G=H=2, r=c=M=1.
Z,F,_=make([[2.]],[[2.]],.8,.2,p=.3)
zero=np.zeros((2,1)); v=F(zero); xi=float(-Z(v).max()); assert xi>0 and np.max(v)>0
# Bound in infinity norm for stacked paired trails: 1-h eps + 2h*G*H/r.
L=.84+2*.8*4; eta_max=min(float(np.max(v)),xi/(1+L)); eta=.8*eta_max
mx=0.
for _ in range(256):
    offset=rng.uniform(-eta,eta,(2,1)); coeff=rng.uniform(-1,1,(2,1));
    def ZZ(x):return Z(x)+offset*np.cos(coeff*x)
    vv=np.clip(ZZ(zero),0,1); assert np.max(vv)>0 and np.all(ZZ(vv)<0); mx=max(mx,float(np.max(abs(vv-v))))
reset=dict(v=v.ravel().tolist(),xi=xi,L_Z_bound=L,eta_max=eta_max,eta_test=eta,tests=256,max_phase_shift=mx)
# Baseline margins from existing configuration-level replay audit.
with (root/'record_audit/baseline_configuration_audit.csv').open() as f: base=list(csv.DictReader(f))
margins={}
for prefix,ok in [('monitor','monitor_ok_tail'),('all','all_ok_tail')]:
    bad=[float(x[f'{prefix}_tail_peak_violation']) for x in base if x[ok]=='False']
    good=[min(float(x[f'{prefix}_tail_min'])-.95,1.05-float(x[f'{prefix}_tail_max'])) for x in base if x[ok]=='True']
    margins[prefix]=dict(min_violation=min(bad),min_interior_margin=min(good),compliant=len(good),noncompliant=len(bad))
# Figure 2: original three cases plus finite capture of the outer orbit.
S=np.array([[1.,.4],[.4,1.]])
fig,axs=plt.subplots(2,1,figsize=(3.45,3.8),layout='constrained',sharex=True)
for mat,step,label in [(np.eye(2),.8,'Isolated, $h=0.8$'),(S,.4,'Coupled, $h=0.4$'),(S,.8,'Inner cycle, $h=0.8$')]:
    _,ff,rr=make(mat,mat,step,.1); x=np.array([[10/71]*2,[0]*2]); ys=[]
    for t in range(11):ys.append(rr(x)[0]);x=ff(x)
    axs[0].plot(range(11),ys,'o-',ms=2,label=label)
_,ff,rr=make(S,S,.8,.1); X=np.array([[.96,.98],[.02,.01]]); ys=[]; ds=[]
for t in range(11):
    ys.append(rr(X)[0]); ds.append((X[0]-X[1]).copy()); X=ff(X)
assert np.allclose(np.abs(ds[1:]),1)
axs[1].plot(range(11),np.array(ds)[:,0],'o-',ms=3,label='Net trail 1'); axs[1].plot(range(11),np.array(ds)[:,1],'x--',ms=4,label='Net trail 2');axs[1].set(xlabel='Update',ylabel='Net trail',title='(b) Outer cycle: perturbed start');axs[0].set(ylabel='Command 1',title='(a) Inner orbit and stable controls');
for ax in axs: ax.legend(fontsize=7,loc='best');ax.grid(alpha=.2)
for fmt in ('pdf','svg'):fig.savefig(root/'figures'/f'two_agent_capture.{fmt}')
plt.close(fig)
report=dict(rectangular_and_heterogeneous=rows,zero_reset=reset,baseline_margins=margins)
(out/'analytic_examples.json').write_text(json.dumps(report,indent=2)+'\n'); print(json.dumps(report,indent=2))
