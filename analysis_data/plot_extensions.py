"""Draw analytical basin subsets and a functional coordination diagram (PDF/SVG)."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Patch
root=Path(__file__).resolve().parents[1]; out=root/'figures'
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'axes.titlesize':10,'legend.fontsize':8,'pdf.fonttype':42,'svg.fonttype':'none','savefig.bbox':'tight','savefig.pad_inches':.07})
blue='#215b8a'; teal='#178b84'; orange='#c66a24'; grey='#53606d'
def save(fig,name):
    for fmt in ('pdf','svg'): fig.savefig(out/f'{name}.{fmt}')
    plt.close(fig)
# Fixed-size layout: data coordinates are inches, with separate text rows.
fig=plt.figure(figsize=(8.5,3.35)); ax=fig.add_axes([0,0,1,1]); ax.set(xlim=(0,8.5),ylim=(0,3.35)); ax.axis('off')
def box(x,y,w,h,title,body,color):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=.065',facecolor=color+'13',edgecolor=color,linewidth=1.2))
    ax.text(x+w/2,y+h-.13,title,ha='center',va='top',weight='bold',color=color,fontsize=10,linespacing=1.12)
    ax.text(x+w/2,y+.15,body,ha='center',va='bottom',fontsize=9,linespacing=1.25)
def arrow(a,b,label=None,at=None,style='-'):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=12,color=grey,lw=1.2,linestyle=style,shrinkA=0,shrinkB=0))
    if label: ax.text(*at,label,ha='center',va='center',fontsize=8.5,color=grey)
box(.16,1.97,2.1,1.02,'Monitor roles',r'$y_i\ \to\ g_i^\pm\ \to\ \mu_i^{\pm\prime}$',teal)
box(3.00,1.97,2.50,1.02,'Logical trail\nenvironment',r'Published records $d_i$'+'\n(retained bounded memory)',blue)
box(6.24,1.97,2.1,1.02,'Actuator roles',r'Local column $H_{:k}$'+'\n'+r'Compute $\rho_k$',teal)
box(3.00,.30,2.50,.98,'Shared physical plant',r'$y=f(\rho,w)$'+'\nPhysical coupling $G$',orange)
arrow((2.29,2.48),(2.97,2.48),'write',(2.63,2.65)); arrow((5.53,2.48),(6.21,2.48),'read',(5.87,2.65))
# Route each physical connection continuously, with a single arrowhead.
ax.plot([7.29,7.29,5.57],[1.94,.79,.79],color=grey,lw=1.2,solid_joinstyle='round')
arrow((5.72,.79),(5.53,.79)); ax.text(7.46,1.39,r'$\rho_k$',ha='left',va='center',fontsize=9,color=grey)
ax.plot([2.97,1.21,1.21],[.79,.79,1.89],color=grey,lw=1.2,solid_joinstyle='round')
arrow((1.21,1.77),(1.21,1.94)); ax.text(1.05,1.39,r'$y_i$',ha='right',va='center',fontsize=9,color=grey)
arrow((4.25,1.79),(4.25,1.31),r'$w$',(4.44,1.57),'--')
ax.text(4.25,3.20,'Indirect information exchange through persistent traces',ha='center',va='center',fontsize=11,color=blue)
ax.text(4.25,.10,'Physical response closes the feedback loop',ha='center',va='center',fontsize=10,color=orange)
save(fig,'coordination_architecture')
h=.8; b=.1; k=1.96; A=1.4; dstar=h*b/(h*k-1); d=np.linspace(0,1,1001); phi=np.minimum(k*d,A); amp=np.clip(h*(phi-b),0,1)
fig,axs=plt.subplots(1,2,figsize=(7.1,3.05),layout='constrained'); ax=axs[0]; ax.plot(d,amp,color=blue,lw=2,label='Next amplitude');ax.plot(d,d,'--',color=grey,lw=1,label='Identity');ax.scatter([0,dstar,1],[0,dstar,1],c=[teal,orange,teal],zorder=4);ax.annotate('Unstable inner orbit',(dstar,dstar),(.22,.08),arrowprops=dict(arrowstyle='-',color=grey),fontsize=8);ax.annotate('Outer orbit',(1,1),(.48,.92),arrowprops=dict(arrowstyle='-',color=grey),fontsize=8);ax.set(xlim=(0,1.03),ylim=(0,1.04),xlabel='Axis amplitude $d$',ylabel='Next amplitude',title='(a) Exact alternating amplitude map');ax.legend(loc='upper left',frameon=False)
ax=axs[1]; r0=5/88; rc=1/7
for x,y,w,hh,c in [(0,0,r0,r0,teal),(1-rc,0,rc,rc,orange),(0,1-rc,rc,rc,orange)]: ax.add_patch(Rectangle((x,y),w,hh,facecolor=c,alpha=.7,edgecolor=c))
ax.scatter([0,dstar,0,1,0],[0,0,dstar,0,1],c=[teal,grey,grey,orange,orange],s=20,zorder=4)
ax.set(xlim=(0,1),ylim=(0,1),aspect='equal',xlabel=r'Synchronized $\mu^+$',ylabel=r'Synchronized $\mu^-$',title='(b) Certified full-state subsets (section)');ax.legend(handles=[Patch(color=teal,label='Extinction box'),Patch(color=orange,label='Corner capture boxes')],loc='center',frameon=False,fontsize=8)
save(fig,'certified_basins')
