# Figure 1: transits of the 28 candidates, drawn with the code of the first paper's Figure 1
import sys; sys.path.insert(0,'/home/claude/v2'); sys.path.insert(0,'/home/claude/s4')
import pandas as pd, numpy as np, figs2, mk4 as M
figs2.BASE.update(np='/home/claude/np/work',np2='/home/claude/np2/work'); figs2.T=M.T.copy(); figs2.NAME=M.NAME; _p=figs2.panel
def panel(ax,t):
    _p(ax,t); lo,hi=ax.get_ylim()
    if sum(lo<v<hi for v in ax.get_yticks())<3:   # shallow dips: half-percent lines
        q=[v for v in np.arange(-3,1.1,.5) if lo<v<hi]; ax.set_yticks(q); ax.set_yticklabels([('%g'%v).replace('-','−') for v in q])
        for v in q:
            if v%1: ax.axhline(v,color=figs2.GRID,lw=.7,zorder=0)
figs2.panel=panel
figs2.grid(M.ORDER[:16],'/home/claude/s4/fig1a.png',ncol=4); figs2.grid(M.ORDER[16:],'/home/claude/s4/fig1b.png',ncol=4)
