"""Directional-error bound and independent synthetic radial AC tests, not OpenDSS."""
from pathlib import Path
import csv,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys; sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'plant_model' / 'src'))
from swarm_controller import MonitorAgent,SwarmConfig,actuator_step
ROOT=Path(__file__).resolve().parent; OUT=ROOT/'extension';OUT.mkdir(exist_ok=True)
rng=np.random.default_rng(20261129)
def save(name,rows):
    with (OUT/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def bound(H,GS,B,eps,r):
    K=np.sqrt(B)[:,None]*H; A=np.sqrt(B)[None,:,None]*GS
    cost=np.maximum(0,np.linalg.norm(A,axis=1)*np.linalg.norm(K,axis=0)-(A*K).sum(axis=1)).sum(axis=1)/r
    a=eps*min(B)-max(cost)
    L=eps*max(B)+2/r*max(np.linalg.norm(x,2) for x in A)*np.linalg.norm(K,2)
    return a,L,max(cost)
rows=[]
for f in sorted((ROOT/'data').glob('*.npz')):
    z=np.load(f);B=z['gains'];eps=float(z['eps']);r=float(z['r']);a,L,C=bound(z['Gh'],z['Gs'],B,eps,r);hp=max(0,2*a/L**2);rows.append(dict(design=f.stem,samples=len(z['Gs']),cost_over_leak=C/(eps*min(B)),a=a,L=L,h_simple=hp))
save('directional_envelopes.csv',rows)
checks=0;worst=0.; cases=0
for _ in range(120):
    m=int(rng.integers(2,7));n=int(rng.integers(2,7));H=rng.normal(size=(m,n));B=rng.uniform(.4,2,m);eps=.6;r=1.;G=H*rng.uniform(.4,2.4,n)+rng.normal(0,.015,(m,n));a,L,C=bound(H,G[None],B,eps,r)
    if a<=0:continue
    h=min(.9*2*a/L**2,1/(eps*max(B)));q=np.sqrt(1-2*h*a+h*h*L*L);cases+=1
    p=rng.normal(size=m); b=rng.uniform(.05,.4,m);c=rng.uniform(.1,.8,n);M=1.5
    def F(x):
        u=np.clip(-(x[:,:m]-x[:,m:])@H/r,-c,c);e=p+u@G.T;return np.clip((1-h*np.tile(B,2)*eps)*x+h*np.tile(B,2)*np.c_[e-b,-e-b],0,M)
    x,y=rng.uniform(0,M,(2,100,2*m));s=np.sqrt(np.tile(B,2));ex=np.linalg.norm((F(x)-F(y))/s,axis=1)-q*np.linalg.norm((x-y)/s,axis=1);worst=max(worst,float(ex.max()));assert ex.max()<=1e-10;checks+=len(ex)
MAXRES=0.; cross=0; ac=[]; traces=[]; models=[]
for n in (2,6,12):
    j=np.arange(n);z=(.05+.11j)*(1+.25*np.sin(j+0.6))/n
    ratings=(.8+.4*(j+1)/n)*2/n
    loadweights=(1+.3*np.cos(j*.8));loadweights/=loadweights.sum();ql=.14*loadweights
    cap=.5*np.ones(n); M=2.;eps=.2;r=1.;delta=.01;margin=.02
    def pf(p,rho,src):
        global MAXRES
        s=p+1j*(ql-ratings*rho);v=np.full(s.shape,src,dtype=complex)
        for _ in range(300):
            i=np.conj(s/v);br=np.cumsum(i[...,::-1],axis=-1)[...,::-1];nv=src-np.cumsum(z*br,axis=-1)
            if np.max(abs(nv-v))<1e-12:v=nv;break
            v=nv
        else:raise RuntimeError('PF failed')
        currents=(np.concatenate([np.full(v.shape[:-1]+(1,),src),v[...,:-1]],axis=-1)-v)/z;res=np.max(abs(v*np.conj(currents-np.concatenate([currents[...,1:],np.zeros(v.shape[:-1]+(1,))],axis=-1))-s));MAXRES=max(MAXRES,float(res));assert res<1e-9
        return abs(v)
    P={'normal':.1*loadweights,'high_load':1.1*loadweights,'high_pv':-1.3*loadweights};srcs={'normal':1.,'high_load':1.,'high_pv':1.035}
    eye=np.eye(n)*1e-4;H=((pf(P['normal'],eye,1)-pf(P['normal'],-eye,1))/(2e-4*delta)).T;bn=np.sum(H**2,axis=1)
    initials=np.vstack([np.zeros(2*n),np.r_[np.full(n,M),np.zeros(n)],np.r_[np.zeros(n),np.full(n,M)],rng.uniform(0,M,(3,2*n))]);T=600
    models.append(dict(n=n,z=[str(x) for x in z],ratings=ratings.tolist(),ql=ql.tolist(),P={k:v.tolist() for k,v in P.items()},sources=srcs,H=H.tolist(),initials=initials.tolist(),cap=cap.tolist()))
    for gainname,B in [('uniform',np.ones(n)),('row_normalized',bn.mean()/bn)]:
        K=np.sqrt(B)[:,None]*H;L=np.linalg.eigvalsh(eps*np.diag(B)+2/r*K@K.T)[-1];h0=2/L
        for sc,p in P.items():
            for fac in (.5,1.3,4.):
                h=fac*h0;assert h*eps*max(B)<=1;cfg=SwarmConfig(r=r,gamma=h,eps=eps,mu_max=M,delta_pu=margin,stress_scale_pu=delta)
                x=initials.copy();xs=[];us=[];ys=[]
                for t in range(T+1):
                    u=np.clip(-(x[:,:n]-x[:,n:])@H/r,-cap,cap);v=pf(p,u,srcs[sc]);assert np.all(abs(u)<=cap+1e-10)
                    gp=(v-(1.05-margin))/delta;gm=((.95+margin)-v)/delta
                    nx=np.clip(x+h*np.tile(B,2)*(np.c_[gp,gm]-eps*x),0,M)
                    if t==0:
                        for k in range(len(x)):
                            _,diag=actuator_step(x[k,:n]-x[k,n:],H,np.zeros(n),cap*ratings,ratings,cfg);assert np.allclose(diag['q_target']/ratings,u[k])
                            for i in range(n):
                                agent=MonitorAgent(str(i),cfg,mu_plus=x[k,i],mu_minus=x[k,n+i],gain=B[i]);agent.update(v[k,i]);assert np.allclose([agent.mu_plus,agent.mu_minus],[nx[k,i],nx[k,n+i]])
                            cross+=1
                    xs.append(x);us.append(u);ys.append(v);x=nx
                X,U,Y=[np.asarray(w).transpose(1,0,2) for w in (xs,us,ys)];diam=np.linalg.norm(X[:,None]-X[None,:],axis=-1).max(axis=(0,1));tail=np.max(np.linalg.norm(np.diff(X,axis=1)[:,-50:],axis=-1));vt=Y[:,-50:];vv=np.maximum(.95-vt,np.maximum(vt-1.05,0));base=pf(p,np.zeros(n),srcs[sc]);
                ac.append(dict(n=n,gains=gainname,scenario=sc,factor=fac,h=h,runs=len(initials),steps=T,initial_diameter=diam[0],final_diameter=diam[-1],max_tail_state_step=tail,max_tail_q_step=np.max(abs(np.diff(U,axis=1)[:,-50:])),base_min=base.min(),base_max=base.max(),tail_min=vt.min(),tail_max=vt.max(),tail_violation=vv.max(),settled=bool(tail<1e-6 and diam[-1]<1e-5)))
                if sc=='high_pv' and gainname=='uniform':
                    for t in range(T+1):traces.append(dict(n=n,factor=fac,t=t,diameter=diam[t],q_first=U[0,t,0],q_last=U[0,t,-1],v_min=Y[:,t,:].min(),v_max=Y[:,t,:].max()))
    print('AC n=',n,'completed',flush=True)
save('ac_summary.csv',ac);save('ac_traces.csv',traces)
(OUT/'models.json').write_text(json.dumps(models,indent=2))
fig,axs=plt.subplots(1,3,figsize=(10,3.2),sharey=True)
for ax,n in zip(axs,(2,6,12)):
    for f in (.5,1.3,4.):
        data=[v for v in traces if v['n']==n and v['factor']==f];ax.plot([v['t'] for v in data],[v['q_last'] for v in data],label=f'{f:g} h0')
    ax.set(title=f'{n} inverters',xlabel='Step');ax.grid(alpha=.2)
axs[0].set_ylabel('Last inverter Q / rating');axs[-1].legend();fig.tight_layout();fig.savefig(OUT/'ac_high_pv.pdf');plt.close(fig)
(OUT/'checks.json').write_text(json.dumps(dict(random_cases=cases,random_pairs=checks,max_excess=worst,ac_original_parity=cross,ac_runs=sum(v['runs'] for v in ac),ac_configurations=len(ac),max_pf_residual=MAXRES),indent=2));print((OUT/'checks.json').read_text())
