"""Check the general zero-reset cycle mechanism at the IEEE13 h=4h0 witness."""
from pathlib import Path
import argparse,json,sys,numpy as np
p=argparse.ArgumentParser();p.add_argument('root',type=Path);a=p.parse_args();root=a.root.resolve();sys.path[:0]=[str(root),str(root/'src')]
from feeder_env import FeederBench,scenario_profile
D=Path(__file__).resolve().parent;m=json.loads((D/'results/basin13/protocol.json').read_text());H=np.array(m['H']);s=np.array(m['ratings']);n=len(s);h=4*m['h0'];lm,src,pvf=scenario_profile(15,30,'normal');p=.82*s*pvf;cap=np.sqrt(s*s-p*p);b=FeederBench('IEEE13',sites=m['sites'],kva=s);b.set_exogenous(lm,src);b.dss.command('Set tolerance=1e-10 maxiterations=100');idx=[b.node_index[k] for k in m['monitors']]
def step(x):
 q=np.clip(-H.T@(x[:n]-x[n:])*s,-cap,cap);v=b.apply(p,q)[0][idx];g=np.r_[(v-1.03)/.01,(.97-v)/.01];z=(1-h*.2)*x+h*g;return np.clip(z,0,2),z,q,v
x=np.zeros(2*n);u,z0,q0,v0=step(x);z,z1,q1,v1=step(u);assert np.linalg.norm(u)>0 and np.max(z1)<0 and np.all(z==0)
result=dict(h=h,zero_to=u.tolist(),return_preclip=z1.tolist(),strict_reset_margin=float(-z1.max()),q_phase0=q0.tolist(),q_phase1=q1.tolist(),voltage_phase0=v0.tolist(),voltage_phase1=v1.tolist());(D/'reset_witness.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
