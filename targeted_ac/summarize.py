"""Summarize the saved runs and plot representative histories; no additional power flows."""
from pathlib import Path
import json,csv,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent;d=root/'data';f=root/'followup';r=list(csv.DictReader((d/'runs.csv').open()));c=json.loads((d/'configurations.json').read_text());rr=list(csv.DictReader((f/'summary.csv').open()));
rows=[]
for feed in ['IEEE13','IEEE33Bw','IEEE123']:
 for variant in ['hetero_nominal','hetero_perturbed','reset_nominal','reset_perturbed','standard_nominal']:
  x=[a for a in r if a['feeder']==feed and a['variant']==variant];k=next(a for a in c if a['feeder']==feed and a['variant']==variant); rows.append(dict(feeder=feed,variant=variant,starts=len(x),fixed=sum(a['classification']=='fixed' for a in x),period2=sum(a['classification']=='period2' for a in x),unresolved=sum(a['classification']=='unresolved' for a in x),capture_le2=sum(bool(a['capture_step']) and float(a['capture_step'])<=2 for a in x),actuator_margin=k['actuator_margin'],reset_margin=k['reset_margin'],zero_margin=k['zero_stress_margin'],peak_voltage_violation_pu=max(float(a['tail_max_voltage_violation_pu']) for a in x)))
with (root/'configuration_summary.csv').open('w',newline='') as fo:w=csv.DictWriter(fo,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
fig,axs=plt.subplots(2,2,figsize=(10,6),layout='constrained');cases=[(d,'IEEE33Bw_hetero_perturbed_near_A','(a) Full-saturation period two'),(d,'IEEE33Bw_reset_perturbed_near_A_0','(b) Zero-reset period two'),(f,'IEEE33Bw_hetero_perturbed_near_zero','(c) Additional partial-saturation period two'),(f,'IEEE13_standard_nominal_lower_corner','(d) Original band: period four')]
for ax,(folder,name,title) in zip(axs.ravel(),cases):
 z=np.load(folder/(name+'.npz'));x=z['x'];n=min(20,len(x));start=0 if folder==d else len(x)-n;ax.plot(np.arange(start,start+n),x[start:start+n,0]-x[start:start+n,1],marker='.',linewidth=1);ax.set(title=title,xlabel='Update',ylabel='Net trail');ax.grid(alpha=.2)
fig.savefig(root/'representative_trajectories.png',dpi=180)
