"""Reproduce added affine sweeps and vector plots. AC figure inputs are recomputed from the stored campaign tables, not new AC simulations."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
import csv, json
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'analysis_data'; FIG=ROOT/'figures'
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'axes.titlesize':10,'legend.fontsize':8,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'savefig.bbox':'tight','savefig.pad_inches':.06})
BLUE='#215b8a'; ORANGE='#c66a24'; TEAL='#178b84'; GRAY='#6d747d'
def save(fig,name):
    for fmt in ('pdf','svg'): fig.savefig(FIG/f'{name}.{fmt}')
    plt.close(fig)
def write_csv(name,header,rows):
    with open(DATA/name,'w',newline='') as f:
        w=csv.writer(f);w.writerow(header);w.writerows(rows)
# Published numerical summaries, distinct denominators and distinct criteria.
import subprocess,sys
subprocess.run([sys.executable,str(DATA/'build_ac_summary_inputs.py')],check=True)
ac=json.loads((DATA/'ac_summary_inputs.json').read_text())
fig,axs=plt.subplots(1,2,figsize=(6.8,2.9),layout='constrained')
ax=axs[0]; counts=ac['baseline'];ax.bar(range(3),counts,color=[BLUE,TEAL,GRAY]);ax.set(xticks=range(3),xticklabels=['Settled','Monitor\ncompliant','All-node\ncompliant'],ylim=(0,48),ylabel='Configurations',title='(a) OpenDSS baseline / 48');ax.bar_label(ax.containers[0],fontsize=8,padding=2)
ax=axs[1];xx=np.arange(3);ax.bar(xx-.23,ac['synthetic_uniform'],.22,color=BLUE,label='Uniform settled');ax.bar(xx,ac['synthetic_normalized'],.22,color=TEAL,label='Normalized settled');ax.bar(xx+.23,ac['synthetic_violating'],.22,color=ORANGE,label='Violating (both)');ax.set(xticks=xx,xticklabels=['0.5','1.3','4'],ylim=(0,18),xlabel='Nominal step factor',title='(b) Synthetic AC / step');ax.legend(fontsize=6.2,loc='upper left');ax.text(.02,.62,'9 per gain;\n18 for violation',transform=ax.transAxes,fontsize=7,va='top')
for ax in axs: ax.grid(axis='y',alpha=.16); ax.tick_params(axis='x',labelsize=7)
save(fig,'configuration_outcomes_all_node')  # the article figure with feeder-node compliance is produced by extended_studies/plot_figures.py
write_csv('configuration_outcomes.csv',['study','step_or_method','settled','monitor_compliant','all_node_compliant','violating','denominator'],[['OpenDSS baseline','all',*ac['baseline'],'',48]]+[['synthetic AC',str(f)+' uniform',u,'','','',9] for f,u in zip([.5,1.3,4],ac['synthetic_uniform'])]+[['synthetic AC',str(f)+' normalized',v,'','','',9] for f,v in zip([.5,1.3,4],ac['synthetic_normalized'])]+[['synthetic AC',str(f)+' both','','','',v,18] for f,v in zip([.5,1.3,4],ac['synthetic_violating'])])
# Main article's allocation table.
fig,ax=plt.subplots(figsize=(5.4,2.8),layout='constrained'); xx=np.arange(2); baseline,retuned,witness=np.array(ac['allocation']).T
for j,(v,color,lab) in enumerate([(baseline,BLUE,'Baseline swarm'),(retuned,TEAL,'Retuned swarm'),(witness,ORANGE,'Offline witness')]):
    bars=ax.bar(xx+(j-1)*.24,v,.22,color=color,label=lab); ax.bar_label(bars,fmt='%.4f',padding=2,fontsize=7)
ax.set(xticks=xx,xticklabels=['IEEE 123\n6 channels','IEEE 123\n30 channels'],ylabel='Maximum monitored\nvoltage violation (pu)',ylim=(0,.041));ax.legend(loc='upper right',fontsize=7);ax.grid(axis='y',alpha=.15);save(fig,'allocation_gap')
write_csv('allocation_gap.csv',['layout','baseline','retuned','witness'],zip(['IEEE 123 6 channels','IEEE 123 30 channels'],baseline,retuned,witness))
print('All figures and data generated.',flush=True)
