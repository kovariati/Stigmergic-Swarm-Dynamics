from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
fig,ax=plt.subplots(2,2,figsize=(8,4.4),layout='constrained')
for j,(name,title,lag) in enumerate([('IEEE33Bw_hetero_perturbed_near_zero','IEEE 33: partial saturation',2),('IEEE13_standard_nominal_lower_corner','IEEE 13: period four',4)]):
 d=np.load(p/'followup'/f'{name}.npz');x=d['x']; q=d['q_kvar']; z=x[:,0]-x[:,1]; t=np.arange(len(x)-17,len(x)); ax[0,j].plot(t,z[-17:],marker='.',lw=1);ax[0,j].set_title(title);ax[0,j].set_ylabel('Net trail');ax[1,j].plot(t,q[-17:],marker='.',lw=1);ax[1,j].set_ylabel('Command (kvar)');ax[1,j].set_xlabel('Update');
 for a in ax[:,j]:a.grid(alpha=.22);a.set_xticks(t[::4]);
ax[0,1].legend([f'Channel {i}' for i in range(1,7)],fontsize=7,ncol=2,loc='best');fig.savefig(p.parent/'figures/targeted_local_cycles.pdf')
