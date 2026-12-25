import sys; sys.path.insert(0,'/home/claude'); sys.path.insert(0,'/home/claude/v2'); import os; os.chdir('/home/claude'); import pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.lines import Line2D
from gauntlet import flux; from names2 import NAME,ORDER,T
INK='#191919'; SEC='#666666'; GRID='#e6e6e6'; TE='#9a9a9a'; ZG='#00b894'; ZR='#f47230'; GA='#257de0'; BASE={'first':'/home/claude/work','belt':'/home/claude/belt/work','east':'/home/claude/east/work'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.5,'axes.edgecolor':'#bdbdbd','axes.linewidth':0.8,'text.color':INK,'axes.labelcolor':SEC,'xtick.color':SEC,'ytick.color':SEC})
def binned(x,y,w,bw,lo,hi):
    e=np.arange(lo,hi+bw/2,bw); X=[];Y=[];E=[]
    for a,b in zip(e[:-1],e[1:]):
        k=(x>=a)&(x<b)
        if k.sum()<1 or w[k].sum()<=0: continue
        X.append((x[k]*w[k]).sum()/w[k].sum()); Y.append((y[k]*w[k]).sum()/w[k].sum()); E.append(1/np.sqrt(w[k].sum()))
    return np.array(X),np.array(Y),np.array(E)
def panel(ax,t):
    q=pickle.load(open(f'{BASE[T.base[t]]}/final3_{t}.pkl','rb')); o,B,best,U,P,win=q['o'],q['B'],q['best'],q['U'],float(q['P']),q['win']; dt,b,lr,k,Dl=best; a=(np.exp(lr)*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3); T14=o['T14h']; L=min(win*24,T14*1.45); dep=100*k*k*1.2
    step=1 if dep<2.6 else 2
    for g in np.arange(-8,step+.1,step): ax.axhline(g,color=GRID,lw=0.7,zorder=0)
    x=np.concatenate([v[1]-dt for v in B if v[0]=='T']); y=np.concatenate([v[2]/Dl for v in B if v[0]=='T']); w=np.concatenate([v[3]*Dl**2 for v in B if v[0]=='T']); X,Y,E=binned(x*24,y*100,w/1e4,0.22,-L,L); ax.errorbar(X,Y,E,fmt='o',ms=4.0,color=TE,ecolor=TE,elinewidth=0.8,mec='white',mew=0.4,zorder=2)
    for bn,c,off,mk in (('g',ZG,-0.02,'o'),('r',ZR,0.03,'s')):
        z=[v for v in B if v[0]==bn]
        if not z: continue
        X,Y,E=binned((z[0][1]-dt)*24,z[0][2]*100,z[0][3]/1e4,T14/4.0,-L-1e-9,L); ok=E<min(2.2*np.nanmedian(E),0.55*dep) if len(E) else []; ax.errorbar(X[ok]+off,Y[ok],E[ok],fmt=mk,ms=5.6,color=c,ecolor=c,elinewidth=1.1,mec='white',mew=0.7,zorder=4)
    z=[v for v in B if v[0]=='G']
    if z: X=(z[0][1]-dt)*24; Y=z[0][2]*100; E=100/np.sqrt(z[0][3]); k_=(np.abs(X)<L)&(E<0.6*dep); ax.errorbar(X[k_],Y[k_],E[k_],fmt='D',ms=5.0,color=GA,ecolor=GA,elinewidth=1.0,mec='white',mew=0.7,zorder=5)
    xx=np.linspace(-L,L,400); ax.plot(xx,100*flux(xx/24,P,b,a,k,U['T'],1e-4,1),color=INK,lw=1.6,zorder=3)
    ax.set_title(NAME[t],fontsize=11,loc='left',color=INK,fontweight='bold',pad=19); ax.text(0,1.03,f"{P:.3f} d   {T.Rp[t]:.2f} R$_{{Jup}}$   T={T['T'][t]:.1f}",transform=ax.transAxes,fontsize=8.8,color=SEC,va='bottom')
    ax.set_ylim(-dep*1.55,dep*0.62); ax.set_xlim(-L,L); ax.tick_params(length=2.5); ax.set_yticks([v for v in np.arange(-8,step+.1,step) if -dep*1.55<v<dep*0.62]); 
    for s in('top','right'): ax.spines[s].set_visible(False)
def grid(ids,fn,ncol=4,hh=2.05,width=10.2):
    n=len(ids); nr=int(np.ceil(n/ncol)); H=hh*nr+1.05; fig,axs=plt.subplots(nr,ncol,figsize=(width,H),dpi=170); axs=np.atleast_1d(axs).ravel()
    for ax,t in zip(axs,ids): panel(ax,t)
    for ax in axs[n:]: ax.axis('off')
    for i,ax in enumerate(axs[:n]):
        if i%ncol==0: ax.set_ylabel('Brightness change (%)',fontsize=9)
        if i+ncol>=n: ax.set_xlabel('Hours from mid-transit',fontsize=9)
    fig.subplots_adjust(left=0.065,right=0.99,top=1-0.92/H,bottom=0.5/H,wspace=0.2,hspace=0.68)
    h=[Line2D([],[],marker='o',ls='',color=TE,ms=6,label='TESS'),Line2D([],[],marker='o',ls='',color=ZG,ms=7,label='ZTF green'),Line2D([],[],marker='s',ls='',color=ZR,ms=7,label='ZTF red'),Line2D([],[],marker='D',ls='',color=GA,ms=6.5,label='Gaia, single passes'),Line2D([],[],color=INK,lw=1.8,label='Fitted transit')]; fig.legend(handles=h,loc='upper left',ncol=5,frameon=False,fontsize=10,bbox_to_anchor=(0.05,1-0.06/H),handletextpad=0.4,columnspacing=1.8); fig.savefig(fn,facecolor='white'); plt.close(fig)
if __name__=='__main__':
    grid(ORDER[:19],'/home/claude/v2/fig1a.png'); grid(ORDER[19:],'/home/claude/v2/fig1b.png'); print(len(ORDER))
