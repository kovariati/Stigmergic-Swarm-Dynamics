"""Generate the standard-band ablation figure from the saved runs."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();d=pd.read_csv(Path(__file__).parent/'step_results/runs.csv');fig,ax=plt.subplots(2,3,figsize=(10,4.7),sharex='col',layout='constrained');hs=[.8,.4,.2,.1,.05];X=np.arange(5)
for i,(f,label) in enumerate([('IEEE13','IEEE 13'),('IEEE33Bw','33-bus'),('IEEE123','IEEE 123')]):
 t=d[d.feeder==f];g=[t[t.h==h] for h in hs];fixed=np.array([(z.period==1).sum() for z in g]);periodic=np.array([(z.period>1).sum() for z in g]);unresolved=4-fixed-periodic
 ax[0,i].bar(X,fixed,label='Fixed',color='#4378a2');ax[0,i].bar(X,periodic,bottom=fixed,label='Periodic',color='#e69f00');ax[0,i].bar(X,unresolved,bottom=fixed+periodic,label='Unresolved',color='#b3b3b3');ax[0,i].set(title=label,ylim=(0,4.25),yticks=[0,1,2,3,4]);ax[0,i].grid(axis='y',alpha=.2);ax[1,i].plot(X,[z.tail_all_violation.max() for z in g],'o-',color='#333333');ax[1,i].set(xticks=X,xticklabels=[str(h) for h in hs],xlabel='Update step h',ylim=(-.002,.045));ax[1,i].grid(alpha=.25)
ax[0,0].set_ylabel('Starts (n=4)');ax[1,0].set_ylabel('Peak tail violation (pu)');ax[0,1].legend(loc='upper center',bbox_to_anchor=(.5,1.39),ncol=3,frameon=False);fig.savefig(a.out,dpi=600,facecolor='white');plt.close(fig)
