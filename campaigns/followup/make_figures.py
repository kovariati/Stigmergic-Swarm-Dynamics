from pathlib import Path
import json,numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path(__file__).resolve().parent;out=D/'figures';out.mkdir(exist_ok=True)
src=D/'results/basin13';rows=json.loads((src/'summary.json').read_text());m=json.loads((src/'protocol.json').read_text());ratings=np.array(m['ratings']);fig,axs=plt.subplots(2,1,figsize=(8,5.4),sharex=True)
for status,name in [('settled','Settling trajectory'),('period2','Alternating trajectory')]:
 r=next(r for r in rows if r['factor']==2.5 and r['status']==status and r['initial'].startswith('random'))
 z=np.load(src/r['file']);axs[0].plot(z['q'][-40:,4]/ratings[4],label=name);axs[1].plot(z['y'][-40:,4],label=name)
axs[0].set_ylabel('Normalized Q, channel 5');axs[1].set_ylabel('Voltage (pu), channel 5');axs[1].set_xlabel('Index in final 40 states');axs[0].legend();axs[1].axhline(1.05,ls='--',lw=1,label='Upper physical limit');axs[1].axhline(.95,ls='--',lw=1);axs[1].legend();fig.tight_layout();fig.savefig(out/'coexistence.pdf');fig.savefig(out/'coexistence.png',dpi=180);plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(9,3.8),sharey=True)
for ax,group,title in zip(axs,['basin13','basin123'],['IEEE 13, normal','IEEE 123, high PV']):
 rows=json.loads((D/'results'/group/'summary.json').read_text());factors=sorted({r['factor'] for r in rows});a=[sum(r['factor']==f and r['status']=='settled' for r in rows) for f in factors];b=[sum(r['factor']==f and r['status']=='period2' for r in rows) for f in factors];ax.bar(range(len(factors)),a,label='Settled');ax.bar(range(len(factors)),b,bottom=a,label='Period two');ax.set_xticks(range(len(factors)),[str(f) for f in factors]);ax.set_xlabel('Step factor h/h0');ax.set_title(title);ax.set_ylim(0,12);ax.set_yticks(range(0,13,3))
axs[0].set_ylabel('Trajectories (12 targeted starts)');axs[1].legend(loc='lower left');fig.tight_layout();fig.savefig(out/'basin_counts.pdf');fig.savefig(out/'basin_counts.png',dpi=180);plt.close(fig)
