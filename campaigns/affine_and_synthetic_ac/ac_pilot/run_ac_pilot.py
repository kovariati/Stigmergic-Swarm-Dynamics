"""Independent 3-bus single-phase AC power-flow pilot, NOT OpenDSS or an IEEE feeder.
All electrical quantities are per-unit on a common 100 kVA base; inverter ratings = 1 pu.
Original MonitorAgent and actuator_step target reused; ideal current trails, no ramp.
"""
from pathlib import Path
import csv,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys; sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'plant_model' / 'src'))
from swarm_controller import MonitorAgent, SwarmConfig, actuator_step
OUT=Path(__file__).resolve().parent
Z=np.array([.025+.055j,.025+.055j]); SRC=1.0+0j
P={'normal':np.array([.05,.05]),'high_load':np.array([.55,.55]),'high_pv':np.array([-.65,-.65])}
SOURCES={'normal':1.,'high_load':1.,'high_pv':1.035}
QL=np.array([.07,.07]); CAP=np.array([.5,.5]); M=2.; EPS=.2; DELTA=.01; MARGIN=.02; R=1.
MAX_RES=0.
def pf(p,q):
    global MAX_RES
    s=p+1j*(QL-q); v=np.ones(2,complex)*SRC
    for _ in range(500):
        i=np.conj(s/v); nv=np.array([SRC-Z[0]*i.sum(),SRC-Z[0]*i.sum()-Z[1]*i[1]])
        if max(abs(nv-v))<1e-12: v=nv;break
        v=nv
    else: raise RuntimeError('power flow not converged')
    # Independent KCL/KVL power mismatch from branch currents
    a=(SRC-v[0])/Z[0];b=(v[0]-v[1])/Z[1]
    err=float(max(abs(v*np.conj([a-b,b])-s)));MAX_RES=max(MAX_RES,err)
    assert err<1e-9
    return abs(v)
def jac(p,q):
    cols=[]
    for k in range(2):
        dq=np.eye(2)[k]*1e-4;cols.append((pf(p,q+dq)-pf(p,q-dq))/(2e-4*DELTA))
    return np.array(cols).T
# fixed model from normal zero-command case, not fitted to tested cases
H=jac(P['normal'],np.zeros(2)); L=EPS+2*np.linalg.norm(H,2)**2/R; ceiling=2/L
rng=np.random.default_rng(20261128); initials=np.vstack([np.zeros(4),[M,0,0,M],[0,M,M,0],rng.uniform(0,M,(5,4))])
factors=[.5,.9,1.3,2.0,4.0,8.0]; T=600; traces=[]; summaries=[]
for sc,p in P.items():
    SRC=complex(SOURCES[sc])
    for factor in factors:
        h=factor*ceiling; assert h*EPS<=1
        cfg=SwarmConfig(r=R, gamma=h, eps=EPS, mu_max=M, delta_pu=MARGIN, stress_scale_pu=DELTA)
        X=[];U=[];Y=[]
        for j,x0 in enumerate(initials):
            monitors=[MonitorAgent(str(i),cfg,mu_plus=x0[i],mu_minus=x0[i+2]) for i in range(2)]
            xs=[];us=[];ys=[]
            for t in range(T+1):
                x=np.array([a.mu_plus for a in monitors]+[a.mu_minus for a in monitors]); d=x[:2]-x[2:]
                # Extract the original capability-constrained target, not its ramp-limited applied output.
                _,diag=actuator_step(d,H,np.zeros(2),CAP,np.ones(2),cfg);q=diag['q_target'];v=pf(p,q)
                assert np.all(abs(q)<=CAP+1e-10)
                xs.append(x);us.append(q);ys.append(v)
                traces.append(dict(scenario=sc,factor=factor,initial=j,t=t,mu1plus=x[0],mu2plus=x[1],mu1minus=x[2],mu2minus=x[3],q1=q[0],q2=q[1],v1=v[0],v2=v[1]))
                for i,a in enumerate(monitors):a.update(v[i])
            X.append(xs);U.append(us);Y.append(ys)
        X,U,Y=map(np.asarray,(X,U,Y)); dist=np.linalg.norm(X[:,None,:,:]-X[None,:,:,:],axis=-1).max(axis=(0,1));
        step=np.linalg.norm(np.diff(X,axis=1),axis=-1); tail=step[:,-50:]; qtail=np.diff(U,axis=1)[:,-50:,:];
        # Distinguish convergence of tested starts from lack of convergence within the horizon.
        summaries.append(dict(scenario=sc,factor=factor,h=h,initials=len(initials),steps=T,initial_diameter=float(dist[0]),final_diameter=float(dist[-1]),max_tail_state_step=float(tail.max()),max_tail_q_step=float(abs(qtail).max()),v_zero_min=float(pf(p,np.zeros(2)).min()),v_zero_max=float(pf(p,np.zeros(2)).max()),v_tail_min=float(Y[:,-50:,:].min()),v_tail_max=float(Y[:,-50:,:].max()),tail_violation_max=float(np.maximum(.95-Y[:,-50:,:],np.maximum(Y[:,-50:,:]-1.05,0)).max())))
        if sc=='high_pv':
            plt.figure(figsize=(7,3.8));
            for j in range(len(initials)):plt.plot(U[j,:,0],label=f'init {j}' if j<3 else None,alpha=.7)
            plt.xlabel('Step');plt.ylabel('Inverter 1 Q (pu)');plt.title(f'High PV, h / nominal bound = {factor}');plt.legend();plt.tight_layout();plt.savefig(OUT/f'high_pv_{factor}.png',dpi=150);plt.close()
for name,rows in [('traces.csv',traces),('summary.csv',summaries)]:
    with (OUT/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
meta=dict(model='3-bus single-phase AC series feeder, independent fixed-point power flow',z=[str(x) for x in Z],p={k:v.tolist() for k,v in P.items()},source_pu=SOURCES,qload=QL.tolist(),cap=CAP.tolist(),H=H.tolist(),h_nominal_ceiling=ceiling,eps=EPS,delta=DELTA,margin=MARGIN,r=R,M=M,initials=initials.tolist(),factors=factors,steps=T,power_flow_max_mismatch_pu=MAX_RES,ac_runs=len(P)*len(factors)*len(initials),scope='nominal affine bound is NOT a certificate of nonlinear AC plant; no OpenDSS')
(OUT/'metadata.json').write_text(json.dumps(meta,indent=2)); print(json.dumps(meta,indent=2));
for row in summaries:print(row)
