"""Analytic bound checks (exact rationals) and fresh lossless AC branch phase checks."""
from fractions import Fraction as F
from itertools import product
import argparse,csv,json
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
D=F(1,500); R=F(1,250); C=F(71,50); h=F(4,5); L=F('4.06624'); margin=F(1,125)
assert D*C/(1-R)<R
A=D*C/(1-R)**2; assert A<1
stress=C*R/(1-R); J=C*(R/(1-R)+A)/(1-A); E=2*C*J; cap=(margin-h*stress)/L
assert stress<F(1,100) and E<F(1,5) and cap>0
assert F(49,50)+F(1,10)*E<1 and F(21,25)+h*E<1
bounds=dict(delta=float(D),R=float(R),plant_contraction=float(A),stress_error=float(stress),jacobian_error=float(J),E=float(E),capture_radius=float(cap),small_step_bound=float(F(49,50)+E/10),isolated_bound=float(F(21,25)+h*E))
(a.out/'analytic_bounds.json').write_text(json.dumps(bounds,indent=2)); rows=[];rng=np.random.default_rng(20261201)
for ell in range(1,9):
 m=2*ell; H=np.full((m,m),1/(100*ell)); np.fill_diagonal(H,1); H[np.arange(m),np.arange(m)^1]=.4
 d=np.repeat(np.array(list(product([-1,0,1],repeat=ell)),dtype=float),2,axis=1); x=np.stack((np.maximum(d,0),np.maximum(-d,0)),axis=1); target=x[:,::-1];rho=np.clip(-d@H,-1,1);v=np.ones_like(rho)
 for t in range(20):v=1+float(D)*(rho/v)@H
 assert np.max(abs(v-1-float(D)*(rho/v)@H))<1e-14
 e=(v-1)/float(D); Z=.84*x+.8*(np.stack((e,-e),axis=1)-.12); mm=np.min(np.where(target==1,Z-1,-Z));assert mm>0;assert np.array_equal(np.clip(Z,0,1),target)
 # Perturb every phase within half the certified radius, including zero.
 xp=np.clip(x+rng.uniform(-float(cap)/2,float(cap)/2,x.shape),0,1);rp=np.clip(-(xp[:,0]-xp[:,1])@H,-1,1);vp=np.ones_like(rp)
 for t in range(20):vp=1+float(D)*(rp/vp)@H
 ep=(vp-1)/float(D);zp=.84*xp+.8*(np.stack((ep,-ep),axis=1)-.12);assert np.array_equal(np.clip(zp,0,1),target)
 rows.append(dict(agents=m,phases=len(d),nonzero_cycles=(len(d)-1)//2,minimum_margin=float(mm),max_abs_voltage_deviation=float(np.max(abs(v-1))),max_stress_error=float(np.max(abs(e-rho@H))),perturbed_capture=len(d)))
 np.savez_compressed(a.out/f'phases_{m}.npz',H=H,x=x,target=target,voltage=v,command=rho,raw=Z,perturbed_x=xp,perturbed_voltage=vp,perturbed_raw=zp)
with (a.out/'phase_summary.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(bounds);print(rows)
