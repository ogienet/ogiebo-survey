# Ogiebo-2: LAMOST velocities folded on the transit clock, one point per night and arm
from orbit import data,kj,Ms; import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.lines import Line2D
INK='#191919'; SEC='#666666'; GRID='#e6e6e6'; C={'B':'#257de0','R':'#f47230'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.5,'axes.edgecolor':'#bdbdbd','axes.linewidth':0.8,'text.color':INK,'axes.labelcolor':SEC,'xtick.color':SEC,'ytick.color':SEC})
fig,ax=plt.subplots(figsize=(8.8,4.5),dpi=190); x=np.linspace(-0.5,0.5,400); k1=kj(Ms)
for g in range(-4,5,2): ax.axhline(g,color=GRID,lw=0.8,zorder=0)
ax.plot(x,-13*k1*np.sin(2*np.pi*x),color=INK,lw=1.7,zorder=2); ax.plot(x,-1*k1*np.sin(2*np.pi*x),color='#9a9a9a',lw=1.7,ls=(0,(4,3)),zorder=2)
for arm,off,mk in (('B',-0.004,'o'),('R',0.004,'s')):
    v,e,p,n,_=data('abs',arm,5); s2=e**2+0.1**2; g=np.average(v,weights=1/s2); 
    for u in np.unique(n):
        k=n==u; w=1/s2[k]; m=(w*(v[k]-g)).sum()/w.sum(); er=np.hypot(1/np.sqrt(w.sum()),0.2); ph=np.average(p[k],weights=w); ax.errorbar(ph+off,m,er,fmt=mk,ms=6.6,color=C[arm],ecolor=C[arm],elinewidth=1.2,mec='white',mew=0.8,zorder=4 if arm=='B' else 3); print(arm,u,k.sum(),'%.3f %.2f +- %.2f'%(ph,m,er))
ax.text(-0.25,13*k1+0.22,'13 Jupiter masses, the usual upper limit for a planet',ha='center',color=INK,fontsize=9.3); ax.annotate('1 Jupiter mass',xy=(-0.29,k1*np.sin(2*np.pi*0.29)),xytext=(-0.29,-0.95),ha='center',color=SEC,fontsize=9.3,arrowprops=dict(arrowstyle='-',color='#9a9a9a',lw=0.9,shrinkB=1))
ax.set_xlim(-0.5,0.5); ax.set_ylim(-4,4); ax.set_xlabel('Orbital phase (0 = mid-transit)'); ax.set_ylabel('Velocity of the star (km/s)'); ax.set_xticks([-0.5,-0.25,0,0.25,0.5])
for s in ('top','right'): ax.spines[s].set_visible(False)
ax.legend(handles=[Line2D([],[],marker='o',ls='',color=C['B'],ms=7,label='Blue arm, one night'),Line2D([],[],marker='s',ls='',color=C['R'],ms=7,label='Red arm, one night')],loc='lower left',frameon=False,fontsize=9,ncol=2,handletextpad=0.3)
fig.tight_layout(); fig.savefig('/home/claude/v2/fig_rv.png',facecolor='white')
