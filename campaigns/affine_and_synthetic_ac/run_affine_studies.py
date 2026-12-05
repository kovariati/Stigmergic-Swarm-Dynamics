"""Affine studies of the article: exact witnesses, coupling sweep, population scaling, nominal
affine surrogate trajectories. NumPy-only core; matplotlib for plots. Uses the unmodified controller
(campaigns/plant_model/src/swarm_controller.py) with the current-trail map, a frozen affine stress plant
and no active ramp. The sensitivity arrays in data/ are used only for offline analytical comparison.
"""
from pathlib import Path
from fractions import Fraction as F
import csv, json, hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys; sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'plant_model' / 'src'))
from swarm_controller import MonitorAgent, SwarmConfig, actuator_step, _iteration_matrix, row_normalised_gains
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
rng=np.random.default_rng(20261128)

def step(x,G,H,b,p,h,B,eps,r,c,M):
    m=H.shape[0]; d=x[..., :m]-x[..., m:]
    u=np.clip(-d@H/r,-c,c)
    y=p+u@G.T
    stress=np.concatenate((y-b,-y-b),axis=-1)
    x1=np.clip(x+h*np.tile(B,2)*(stress-eps*x),0,M)
    return x1,u,y

def bounds(H,B,eps,r,Gs=None):
    K=np.sqrt(B)[:,None]*H
    low=eps*min(B)
    L=np.linalg.eigvalsh(eps*np.diag(B)+2*K@K.T/r)[-1]
    E=0 if Gs is None else 2*np.linalg.norm(K,2)*max(np.linalg.norm(np.sqrt(B)[:,None]*(G-H),2) for G in Gs)/r
    return low,L,E

def dist(x,y,B):return np.linalg.norm((x-y)/np.sqrt(np.tile(B,2)),axis=-1)

def save_csv(name, rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def threshold(k,a,M,b):
    d0=min(M,a/k) if k>0 else 0
    return d0/(k*d0-b) if k*d0>b else float('inf')

# 1. Random paired-state checks (including rectangular, signed matrices, heterogeneous gains,
# actual finite caps and boundary points). These check the proof; do not replace it.
max_excess=-np.inf; max_original=0.; max_matrix=0.; max_sat=0; pairs=0; cases=160
for case in range(cases):
    m=int(rng.integers(1,8)); n=int(rng.integers(1,7)); H=rng.normal(size=(m,n)); B=np.exp(rng.uniform(-1,1,m));eps=float(rng.uniform(.05,1));r=float(rng.uniform(.5,2)); b=rng.uniform(.1,2,m);p=rng.uniform(-3,3,m);c=rng.uniform(.05,1,n);M=float(rng.uniform(.2,2))
    low,L,_=bounds(H,B,eps,r); D=rng.normal(size=(m,n)); normE=bounds(H,B,eps,r,[H+D])[2]; G=H+D*(rng.uniform(0,.8)*low/normE); low,L,E=bounds(H,B,eps,r,[G]); h=float(rng.uniform(.05,.98)*2/(L+E)); q=max(abs(1-h*low),abs(1-h*L))+h*E
    assert q<1
    x=rng.uniform(0,M,(80,2*m)); z=rng.uniform(0,M,(80,2*m));x[:20]=rng.choice([0,M],(20,2*m));z[:20]=rng.choice([0,M],(20,2*m));
    x1,u,_=step(x,G,H,b,p,h,B,eps,r,c,M);z1,_,_=step(z,G,H,b,p,h,B,eps,r,c,M)
    ex=np.max(dist(x1,z1,B)-q*dist(x,z,B));max_excess=max(max_excess,float(ex));pairs+=len(x);assert ex<1e-10
    max_sat+=int(np.sum(np.isclose(np.abs(u),c)))
    # Match the existing MonitorAgent.update and target (not ramp-limited command) for one state.
    # Each monitor has its own voltage band here, and all values mapped to physical pu.
    ds=.01; x0=x[0]; xnext,ut,yt=step(x0,G,H,b,p,h,B,eps,r,c,M)
    cfg=SwarmConfig(r=r,gamma=h,eps=eps,mu_max=M,delta_pu=0,stress_scale_pu=ds)
    _,diag=actuator_step(x0[:m]-x0[m:],H,np.zeros(n),c,np.ones(n),cfg)
    assert np.allclose(diag['q_target'],ut,atol=1e-12)
    actual=[]
    for i in range(m):
        cfg_i=SwarmConfig(vmin=1-b[i]*ds,vmax=1+b[i]*ds,r=r,gamma=h,eps=eps,mu_max=M,delta_pu=0,stress_scale_pu=ds)
        mon=MonitorAgent(str(i),cfg_i,mu_plus=x0[i],mu_minus=x0[m+i],gain=B[i]);mon.update(1+ds*yt[i]);actual.append((mon.mu_plus,mon.mu_minus))
    a=np.asarray(actual).T.ravel(); max_original=max(max_original,float(np.max(np.abs(a-xnext))));assert np.allclose(a,xnext,atol=1e-11)
    # Check closed-form exact nominal worst sector norm at all-zero and all-one actuator patterns.
    h0=.87*2/L; q0=max(abs(1-h0*low),abs(1-h0*L)); mats=[_iteration_matrix(H,H,np.full(n,j),cfg,h0,B) for j in [0.,1.]]
    materr=abs(max(np.linalg.norm(A,2) for A in mats)-q0);max_matrix=max(max_matrix,float(materr));assert materr<1e-10

# 2. Sensitivity envelopes (stored data): nominal calculation vs actual mismatch.
rows=[]
for f in sorted((ROOT/'data').glob('*.npz')):
    with np.load(f) as z:
        H=z['Gh'];Gs=z['Gs'];B=z['gains'];eps=float(z['eps']);r=float(z['r'])
    low,L,E=bounds(H,B,eps,r,Gs)
    rows.append(dict(design=f.stem,monitors=H.shape[0],actuators=H.shape[1],samples=len(Gs),eps=eps,r=r,nominal_h_ceiling=2/L,mismatch_E_over_m=E/low,robust_test_can_certify_any_h=bool(E<low),source_sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
save_csv('envelope_comparison.csv',rows)

# 3. Exact scalar centered-band theorem checks. The strict condition implies finite extinction.
scalar_checks=0; scalar_runs=0; max_steps=0; boundary_cycles=0; min_gap=np.inf
for j in range(250):
    g=float(rng.uniform(.25,2));r=float(rng.uniform(.5,2));c=float(rng.uniform(.15,1.5));M=float(rng.uniform(.2,2));b=float(rng.uniform(.03,.4));eps=float(rng.uniform(.02,.2));k=g*g/r;a=g*c; hc=threshold(k,a,M,b)
    # choose a step strictly below threshold, in nonnegative evaporation regime.
    h=.75*min(hc,1/eps,3.0);d0=min(M,a/k);gap=h*b-max(0.,(h*k-1)*d0);assert gap>0
    X=rng.uniform(0,M,(40,2));X[:4]=[[0,0],[0,M],[M,0],[M,M]];B=np.ones(1);H=np.array([[g]])
    nstep=int(np.ceil(M/gap))+2
    for t in range(nstep):
        X1,_,_=step(X,H,H,np.array([b]),np.array([0.]),h,B,eps,r,np.array([c]),M)
        assert np.max(np.max(X1,axis=1)-np.maximum(0,np.max(X,axis=1)-gap))<1e-10
        X=X1
        if np.max(X)==0:break
    assert np.max(X)==0;scalar_checks+=1;scalar_runs+=len(X);max_steps=max(max_steps,t+1);min_gap=min(min_gap,gap)
    if np.isfinite(hc) and hc*eps<=1:
        for h2 in [hc, min(1/eps,1.2*hc)]:
            v=h2*b/(h2*k-1); X=np.array([v,0]);X1,_,_=step(X,H,H,np.array([b]),np.array([0.]),h2,B,eps,r,np.array([c]),M);X2,_,_=step(X1,H,H,np.array([b]),np.array([0.]),h2,B,eps,r,np.array([c]),M)
            assert np.allclose(X1,[0,v],atol=1e-10) and np.allclose(X2,X,atol=1e-10);boundary_cycles+=1

# 4. Exact two-agent witness: H=G=[[1,2/5],[2/5,1]], h=4/5, eps=1/5, b=1/10.
# Identical starting states invariant. Each isolated agent (G=1) has h*k<1.
h=F(4,5);eps=F(1,5);b=F(1,10);g=F(7,5);k=g*g;d=h*b/(h*k-1);u=-g*d;y=g*u
assert d==F(10,71) and u==-F(14,71) and y==-F(98,355)
assert h*(-y-b)==d and (1-h*eps)*d+h*(y-b)<0
witness=dict(h=str(h),eps=str(eps),band_halfwidth=str(b),row_sum=str(g),kappa=str(k),trail_amplitude=str(d),command_amplitude=str(-u),stress_output_amplitude=str(-y),isolated_nominal_ceiling=2/(.2+2),collective_nominal_ceiling=2/(.2+2*1.4**2))
(OUT/'exact_witness.json').write_text(json.dumps(witness,indent=2))

# Coupling sweep: analytically established sufficient global contraction and exact synchronized cycle.
sweep=[]
for coupling in np.linspace(0,0.8,81):
    H=np.array([[1.,coupling],[coupling,1.]])
    for h in np.linspace(.1,1.6,151):
        lo,L,_=bounds(H,np.ones(2),.2,1.);q=max(abs(1-h*lo),abs(1-h*L)); hc=threshold((1+coupling)**2,1+coupling,1.,.1)
        sweep.append(dict(coupling=coupling,h=h,global_contraction=q<1,exact_synchronous_cycle=bool(h>=hc-1e-14 and h*.2<=1),synchronous_cycle_threshold=hc,nominal_h_ceiling=2/L))
save_csv('coupling_sweep.csv',sweep)

# Trajectories: identical initial amplitude, all examples use same controller.
traces=[]
for name,G,h in [('isolated',np.eye(2),.8),('coupled_cycle',np.array([[1.,.4],[.4,1.]]),.8),('coupled_safe',np.array([[1.,.4],[.4,1.]]),.4)]:
    X=np.array([float(d),float(d),0.,0.]);H=G.copy()
    for t in range(31):
        X1,u,y=step(X,G,H,np.array([.1,.1]),np.zeros(2),h,np.ones(2),.2,1.,np.ones(2),1.)
        traces.append(dict(case=name,t=t,mu_plus_1=X[0],mu_plus_2=X[1],mu_minus_1=X[2],mu_minus_2=X[3],u1=u[0],u2=u[1],y1=y[0],y2=y[1]));X=X1
save_csv('two_agent_traces.csv',traces)

# 4b. Collective amplification with increasing population, and fixed-row-sum controls.
family=[]
for n in [2,4,8,16,32]:
    for design,coupling in [('fixed_pair_coupling',.1),('fixed_row_sum',.4/(n-1))]:
        H=np.eye(n)+coupling*(np.ones((n,n))-np.eye(n));g=1+(n-1)*coupling;k=g*g; h=.8;eps=.2;b=.1;hc=threshold(k,g,1.,b)
        has_cycle=h>=hc; amp=h*b/(h*k-1) if has_cycle else 0.
        if has_cycle:
            X=np.r_[np.full(n,amp),np.zeros(n)]; X1,u,y=step(X,H,H,np.full(n,b),np.zeros(n),h,np.ones(n),eps,1.,np.ones(n),1.); X2,_,_=step(X1,H,H,np.full(n,b),np.zeros(n),h,np.ones(n),eps,1.,np.ones(n),1.)
            assert np.allclose(X1,np.r_[np.zeros(n),np.full(n,amp)],atol=1e-10) and np.allclose(X2,X,atol=1e-10)
        family.append(dict(design=design,n=n,pair_coupling=coupling,row_sum=g,collective_kappa=k,nominal_contraction_ceiling=2/(eps+2*k),synchronous_cycle_threshold=hc,cycle_at_h_08=has_cycle,trail_cycle_amplitude=amp))
save_csv('population_scaling.csv',family)

# 5. Zero leakage counterexample: two identical monitor rows and one actuator,
# same command for different price allocations. Positive leak equalizes them.
H=np.ones((2,1));b=np.full(2,.1);p=np.full(2,.6);B=np.ones(2);h=.4
leak_rows=[]
for eps in [0.,.2]:
    X=np.array([[.5,0,0,0],[0,.5,0,0],[.25,.25,0,0]])
    for t in range(251):
        X1,u,y=step(X,H,H,b,p,h,B,eps,1.,np.ones(1),1.)
        for i in range(len(X)):leak_rows.append(dict(eps=eps,initial=i,t=t,mu_plus_1=X[i,0],mu_plus_2=X[i,1],u=u[i,0],y=y[i,0]))
        if eps==0:assert np.allclose(X1,X,atol=1e-14)
        X=X1
    if eps>0:assert np.max(np.abs(X[:,:2]-.5/2.2))<1e-9
save_csv('leak_traces.csv',leak_rows)

# 6. Equilibrium residual trade-off for a stressed scalar affine plant with both caps.
# p-b=.5, g=r=1, no lower stress in the equilibrium. For eps>0, m solves
# eps*m+min(m,c)=p-b if not price-capped, otherwise m=M.
eqrows=[]
for eps in [.05,.2,.5,1.]:
    for c,M in [(1.,1.),(.2,1.),(1.,.25)]:
        target=.5; trial=target/(eps+1);m=min(M,trial if trial<=c else (target-c)/eps); y=.6-min(m,c); h=.5*2/(eps+2)
        X=np.array([m,0]);X1,_,_=step(X,np.ones((1,1)),np.ones((1,1)),np.array([.1]),np.array([.6]),h,np.ones(1),eps,1.,np.array([c]),M);assert np.allclose(X,X1,atol=1e-13)
        eqrows.append(dict(eps=eps,actuator_cap=c,trail_cap=M,mu_plus=m,output=y,upper_band_excess=y-.1,trail_saturated=bool(abs(m-M)<1e-10),actuator_saturated=bool(m>=c-1e-10)))
save_csv('equilibrium_tradeoff.csv',eqrows)

# 7. Nominal affine surrogates anchored to stored H, not AC/OpenDSS runs.
# Paired trajectories with common offsets and caps; the test uses its own step scale.
nomrows=[]
for f in sorted((ROOT/'data').glob('*.npz')):
    with np.load(f) as z: H=z['Gh'];eps=float(z['eps']);r=float(z['r']);original_B=z['gains']
    m,n=H.shape; p=np.linspace(-.9,.9,m); b=np.full(m,.2); c=np.full(n,.8); M=1.; X0=rng.uniform(0,M,(8,2*m)); X0[0]=0;X0[1]=M
    for mode,B in [('uniform',np.ones(m)),('row_normalised',original_B)]:
        lo,L,_=bounds(H,B,eps,r);h=1.8/L;q=max(abs(1-h*lo),abs(1-h*L));X=X0.copy();D0=max(dist(X,X[0],B)); prev=D0; largest_violation=-np.inf
        for t in range(2000):
            X,_,_=step(X,H,H,b,p,h,B,eps,r,c,M);D=max(dist(X,X[0],B));largest_violation=max(largest_violation,D-q*prev);prev=D
        assert largest_violation<1e-9
        nomrows.append(dict(design=f.stem,gain_mode=mode,h=h,lambda_bound=q,half_life=np.log(.5)/np.log(q),initial_pair_distance=D0,final_pair_distance=prev,final_relative_distance=prev/D0,steps=2000,max_bound_residual=largest_violation))
save_csv('nominal_affine_runs.csv',nomrows)

# Plots from generated data, no synthetic decoration.
fig,ax=plt.subplots(figsize=(7,3.7))
for name in ['isolated','coupled_safe','coupled_cycle']:
    rr=[z for z in traces if z['case']==name];ax.plot([z['t'] for z in rr],[z['u1'] for z in rr],label=name.replace('_',' '),marker='o' if name=='coupled_cycle' else None,ms=2)
ax.set(xlabel='Iteration',ylabel='Normalised command of agent 1');ax.axhline(0,color='k',lw=.5);ax.legend();fig.tight_layout();fig.savefig(OUT/'two_agent_traces.pdf');fig.savefig(OUT/'two_agent_traces.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(7,4.0));cs=np.linspace(0,.8,401);nom=2/(.2+2*(1+cs)**2);cyc=np.array([threshold((1+c)**2,1+c,1.,.1) for c in cs]);ax.fill_between(cs,0,nom,alpha=.22,label='Global contraction certified');ax.fill_between(cs,cyc,1.6,where=cyc<=1.6,alpha=.25,label='Exact synchronous 2-cycle exists');ax.plot(cs,nom,label='Sufficient contraction boundary');ax.plot(cs,cyc,label='Exact synchronous cycle boundary');ax.scatter([.4],[.8],marker='x',s=55,label='Two-agent witness');ax.set(xlabel='Off-diagonal sensitivity',ylabel='Step h',ylim=(0,1.6));ax.legend(fontsize=8);fig.tight_layout();fig.savefig(OUT/'coupling_regions.pdf');fig.savefig(OUT/'coupling_regions.png',dpi=180);plt.close(fig)
summary=dict(seed=20261128,random_cases=cases,random_pair_checks=pairs,max_pair_bound_residual=max_excess,actuator_saturated_components=max_sat,original_monitor_target_cross_checks=cases,max_original_monitor_difference=max_original,original_matrix_cross_checks=cases,max_original_matrix_difference=max_matrix,scalar_parameter_sets=scalar_checks,scalar_initial_states=scalar_runs,max_scalar_extinction_steps=max_steps,min_scalar_extinction_decrement=min_gap,exact_cycle_numeric_checks=boundary_cycles,exact_fraction_witness=witness,source_designs=len(rows),source_samples=sum(z['samples'] for z in rows),robust_norm_test_passes=sum(z['robust_test_can_certify_any_h'] for z in rows),affine_surrogate_runs=len(nomrows)*8,sweep_points=len(sweep),population_designs=len(family))
(OUT/'summary.json').write_text(json.dumps(summary,indent=2,default=lambda v:v.item()));print(json.dumps(summary,indent=2,default=lambda v:v.item()))
