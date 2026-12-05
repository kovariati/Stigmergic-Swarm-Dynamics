"""Fresh AC phase and local return-map audit; not an interval certificate."""
import argparse,json,sys
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);a=p.parse_args();root=a.source.resolve();sys.path[:0]=[str(root),str(root/'src')]
from feeder_env import FeederBench
here=Path(__file__).resolve().parent
configs=json.loads((here/'data/configurations.json').read_text()); rng=np.random.default_rng(20261129); results=[]
for feeder,variant,start,period in [('IEEE33Bw','hetero_perturbed','near_zero',2),('IEEE13','standard_nominal','lower_corner',4)]:
 c=next(k for k in configs if (k['feeder'],k['variant'])==(feeder,variant)); X=np.load(here/'followup'/f'{feeder}_{variant}_{start}.npz')['x']; phases=X[-period:].reshape(period,-1); m=phases.shape[1]//2
 H,rat,cap,center,band,g,p=map(np.asarray,[c['H'],c['ratings'],c['c'],c['center_pu'],np.array(c['half_band_pu'])/c['Delta'],np.array(c['beta'])*c['h'],c['p_kw']]); M=c['M']; r=c['r']; b=FeederBench(feeder);b.set_exogenous(c['load_multiplier'],c['source_pu']);b.dss.command('Set tolerance=1e-10 maxiterations=100');idx=[b.node_index[k] for k in c['monitor_names']];calls=0
 def evaluate(x):
  global calls
  x=x.reshape(2,m); raw=-H.T@(x[0]-x[1])/r; rho=np.clip(raw,-cap,cap);v,_=b.apply(p,rat*rho);calls+=1; e=(v[idx]-center)/c['Delta'];z=((1-g*c['eps'])*x+g*(np.array([e,-e])-band)).ravel();return np.clip(z,0,M),raw,z
 def F(x):return evaluate(x)[0]
 rows=[];mat=[]
 for i,x in enumerate(phases):
  y,raw,z=evaluate(x); rows.append({'phase':i,'residual':float(max(abs(y-phases[(i+1)%period]))),'sat':int(sum(abs(raw)>cap)),'free_trails':int(sum((z>0)&(z<M))),'command_margin':float(min(abs(abs(raw)-cap))),'trail_margin':float(min(np.minimum(abs(z),abs(z-M))))})
  A=[]
  for eps in [1e-5,1e-6]:
   J=np.column_stack([(F(x+eps*d)-F(x-eps*d))/(2*eps) for d in np.eye(2*m)]);A.append(J)
  mat.append(A)
 products=[]
 for j in range(2):
  R=np.eye(2*m)
  for A in mat:R=A[j]@R
  products.append(R)
 trials=[]; raw_trials=[]
 for radius in [1e-5,1e-3,1e-2]:
  errs=[]
  for i in range(8):
   x=phases[i%period];y=np.clip(x+rng.uniform(-radius,radius,len(x)),0,M)
   initial=y.copy()
   for _ in range(12*period):y=F(y)
   errs.append(float(max(abs(y-x))))
   raw_trials.append({"radius":radius,"phase":i%period,"initial":initial.tolist(),"endpoint":y.tolist(),"error":errs[-1]})
  trials.append({'radius':radius,'starts':len(errs),'within_1e_7':sum(e<=1e-7 for e in errs),'max_error':max(errs)})
 result={'feeder':feeder,'variant':variant,'start':start,'period':period,'phases':rows,'return_rho':[float(max(abs(np.linalg.eigvals(R)))) for R in products],'return_norm_inf':[float(np.linalg.norm(R,np.inf)) for R in products],'jacobian_product_difference':float(np.max(abs(products[0]-products[1]))),'trials':trials,'AC_calls':calls,'phase_states':phases.tolist(),'phase_jacobians':np.array(mat).tolist(),'return_matrices':np.array(products).tolist(),'trial_endpoints':raw_trials};results.append(result);print(json.dumps(result),flush=True)
(here/'local_cycle_audit.json').write_text(json.dumps(results,indent=2))
