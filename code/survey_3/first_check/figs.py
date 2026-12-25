import pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.lines import Line2D
from gauntlet import flux
from names import NAME,ORDER
D=pd.read_csv('work/derived.csv').set_index('tic'); INK='#191919'; SEC='#666666'; GRID='#e6e6e6'; TE='#9a9a9a'; ZG='#00b894'; ZR='#f47230'; GA='#257de0'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.edgecolor':'#bdbdbd','axes.linewidth':0.8,'text.color':INK,'axes.labelcolor':SEC,'xtick.color':SEC,'ytick.color':SEC})
def binned(x,y,w,bw,lo,hi):
    e=np.arange(lo,hi+bw/2,bw); X=[];Y=[];E=[]
    for a,b in zip(e[:-1],e[1:]):
        k=(x>=a)&(x<b)
        if k.sum()<1 or w[k].sum()<=0: continue
        X.append((x[k]*w[k]).sum()/w[k].sum()); Y.append((y[k]*w[k]).sum()/w[k].sum()); E.append(1/np.sqrt(w[k].sum()))
    return np.array(X),np.array(Y),np.array(E)
def panel(ax,t,big=False):
    q=pickle.load(open(f'work/final_{t}.pkl','rb')); o,B,best,U,P1,win=q['o'],q['B'],q['best'],q['U'],q['P1'],q['win']; dt,b,lr,k,Dl=best; a=(np.exp(lr)*(P1*86400)**2*6.674e-8/(3*np.pi))**(1/3); T14=o['T14h']; L=min(win*24,T14*1.45)
    for g in np.arange(-6,1,1): ax.axhline(g,color=GRID,lw=0.7,zorder=0)
    x=np.concatenate([v[1]-dt for v in B if v[0]=='T']); y=np.concatenate([v[2]/Dl for v in B if v[0]=='T']); w=np.concatenate([v[3]*Dl**2 for v in B if v[0]=='T']); X,Y,E=binned(x*24,y*100,w/1e4,0.2,-L,L); ax.errorbar(X,Y,E,fmt='o',ms=3.6,color=TE,ecolor=TE,elinewidth=0.8,mec='white',mew=0.4,zorder=2)
    for bn,c,bw,off,mk in (('g',ZG,T14/4.0,-0.02,'o'),('r',ZR,T14/4.0,0.03,'s')):
        z=[v for v in B if v[0]==bn]
        if not z: continue
        X,Y,E=binned((z[0][1]-dt)*24,z[0][2]*100,z[0][3]/1e4,bw,-L-1e-9,L); ok=E<2.2*np.nanmedian(E) if len(E) else []; ax.errorbar(X[ok]+off,Y[ok],E[ok],fmt=mk,ms=5.4,color=c,ecolor=c,elinewidth=1.1,mec='white',mew=0.7,zorder=4)
    z=[v for v in B if v[0]=='G']
    if z: 
        X=(z[0][1]-dt)*24; Y=z[0][2]*100; E=100/np.sqrt(z[0][3]); k_=np.abs(X)<L; ax.errorbar(X[k_],Y[k_],E[k_],fmt='D',ms=4.8,color=GA,ecolor=GA,elinewidth=1.0,mec='white',mew=0.7,zorder=5)
    xx=np.linspace(-L,L,400); ax.plot(xx,100*flux(xx/24,P1,b,a,k,U['T'],1e-4,1),color=INK,lw=1.6,zorder=3); d=D.loc[t]
    nm=NAME.get(t); ax.set_title(nm or f'TIC {t}',fontsize=10,loc='left',color=INK,fontweight='bold',pad=14); (ax.set_title(f'TIC {t}',loc='right',fontsize=8,color=SEC,pad=14) if nm else None); ax.text(0,1.02,f"{P1:.3f} d   {d.Rp:.2f} R$_{{Jup}}$   T={d.Tmag:.1f}",transform=ax.transAxes,fontsize=8,color=SEC,va='bottom')
    dep=100*k*k*1.2; ax.set_ylim(-dep*1.55,dep*0.62); ax.set_xlim(-L,L); ax.tick_params(length=2.5); 
    for s in('top','right'): ax.spines[s].set_visible(False)
LC=5
def legend(fig,y): 
    h=[Line2D([],[],marker='o',ls='',color=TE,ms=6,label='TESS, all runs folded'),Line2D([],[],marker='o',ls='',color=ZG,ms=7,label='ZTF green light'),Line2D([],[],marker='s',ls='',color=ZR,ms=7,label='ZTF red light'),Line2D([],[],marker='D',ls='',color=GA,ms=6.5,label='Gaia, single passes'),Line2D([],[],color=INK,lw=1.8,label='Fitted transit')]; fig.legend(handles=h,loc='upper left',ncol=LC,frameon=False,fontsize=9,bbox_to_anchor=(0.058,y),handletextpad=0.4,columnspacing=1.6)
def grid(ids,fn,ncol,title,hh=2.35,width=11):
    n=len(ids); nr=int(np.ceil(n/ncol)); fig,axs=plt.subplots(nr,ncol,figsize=(width,hh*nr+1.55),dpi=170); axs=np.atleast_1d(axs).ravel()
    for ax,t in zip(axs,ids): panel(ax,t)
    for ax in axs[n:]: ax.axis('off')
    for i,ax in enumerate(axs[:n]):
        if i%ncol==0: ax.set_ylabel('Change in brightness (%)')
        if i+ncol>=n: ax.set_xlabel('Hours from mid-transit')
    H=hh*nr+1.55; fig.subplots_adjust(left=0.07,right=0.985,top=1-1.45/H,bottom=0.52/H,wspace=0.24,hspace=0.6); fig.text(0.07,1-0.30/H,title,fontsize=12.5,fontweight='bold',color=INK); legend(fig,1-0.36/H); fig.savefig(fn,facecolor='white'); plt.close(fig)
if __name__=='__main__':
    ids=ORDER
    LC=3; grid(ids,'fig/fig1_transits.png',3,'The Ogiebo Survey: folded transits of the 14 candidates',hh=2.2,width=8.8)
