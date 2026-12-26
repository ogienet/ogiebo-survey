# how best to set the zero point of each exposure at the star's own place: schemes compared by leave-one-out on the control stars, never on the target
import sys; sys.path.insert(0,'/home/claude/s4/desi'); from desi3 import *
def table(tid,E,emax=.5,teff=(4300,7000)):
    d=ALL[ALL.EXPID.isin(E)]; g=d[(d.RVS_WARN==0)&(d.fs==0)&d.SUCCESS&(d.sp=='STAR')]; p=g.pivot_table(index='TARGETID',columns='EXPID',values='VRAD')[E].dropna(); a=g.groupby('TARGETID').agg(err=('VRAD_ERR','max'),teff=('TEFF','median'),petal=('petal','first'),fiber=('fiber','first'),G=('G','first'),fx=('fx','first'),fy=('fy','first'),logg=('LOGG','median')).loc[p.index]; pe=g.pivot_table(index='TARGETID',columns='EXPID',values='VRAD_ERR')[E].loc[p.index]
    ok=((a.err<emax)&a.teff.between(*teff)&(a.logg>3.5))|(p.index==tid); return p[ok],pe[ok],a[ok]
def med(x,w=None): return np.median(x)
def loo(p,a,tid,scheme):
    # differences to the first exposure, predicted for every star from the others
    D=(p.values[:,1:]-p.values[:,:1]); P=np.full(D.shape,np.nan); pet=a.petal.values; fb=a.fiber.values%500; X=a[['fx','fy']].values; idx=np.arange(len(D))
    s0=1.4826*np.median(np.abs(D-np.median(D,0)),0)
    for i in idx:
        o=idx!=i; o&=(p.index.values!=tid)
        if scheme=='petal median': k=o&(pet==pet[i]); P[i]=np.median(D[k],0); continue
        if scheme.startswith('fibers'): n=int(scheme.split()[1]); q=np.where(o&(pet==pet[i]))[0]; q=q[np.argsort(np.abs(fb[q]-fb[i]))[:n]]; P[i]=np.median(D[q],0); continue
        if scheme.startswith('sky'): n=int(scheme.split()[1]); q=np.where(o)[0]; q=q[np.argsort(((X[q]-X[i])**2).sum(1))[:n]]; P[i]=np.median(D[q],0); continue
        if scheme.startswith('petal line'):
            q=np.where(o&(pet==pet[i]))[0]
            for j in range(D.shape[1]):
                y=D[q,j]; A=np.c_[np.ones(len(q)),(fb[q]-fb[i])/250.]; w=np.ones(len(q))
                for _ in range(15): c=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]; r=y-A@c; s=max(1.4826*np.median(np.abs(r)),.05); w=1/np.sqrt(1+(r/(2*s))**2)
                P[i,j]=c[0]
        if scheme.startswith('petal plane'):
            q=np.where(o&(pet==pet[i]))[0]
            for j in range(D.shape[1]):
                y=D[q,j]; A=np.c_[np.ones(len(q)),(X[q]-X[i])/100.]; w=np.ones(len(q))
                for _ in range(15): c=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]; r=y-A@c; s=max(1.4826*np.median(np.abs(r)),.05); w=1/np.sqrt(1+(r/(2*s))**2)
                P[i,j]=c[0]
    return D-P
if __name__=='__main__':
    for t,(tid,E) in S.items():
        base=go(t,tid,E,.35,show=False); ph=np.array(base['ph']); x=-np.sin(2*np.pi*ph); dx=x-x.mean(); Sx=(dx**2).sum(); kmj=base['kmj']
        for em in (.35,.6):
            p,pe,a=table(tid,E,em); i0=int(np.where(p.index.values==tid)[0][0]); print('\n',M.NAME[t],'stars',len(p),'error below',em,'in the same petal',int((a.petal==a.petal.iloc[i0]).sum())-1,'fiber',int(a.fiber.iloc[i0]),'position',a[['fx','fy']].iloc[i0].round(0).tolist())
            for sch in ('petal median','fibers 15','fibers 25','fibers 40','sky 15','sky 25','petal line','petal plane'):
                R=loo(p,a,tid,sch); V=np.c_[np.zeros(len(R)),R]; K=((V-V.mean(1,keepdims=True))*dx).sum(1)/Sx; o=np.arange(len(K))!=i0; near=o&(np.abs(a.G.values-a.G.values[i0])<.8); s=lambda k:1.4826*np.median(np.abs(K[k]-np.median(K[k]))); sr=np.sort(np.abs(K[o]-np.median(K[o]))); print(f"   {sch:13s} differences scatter {[round(1.4826*float(np.median(np.abs(R[o,j]))),2) for j in range(R.shape[1])]} | K controls: scatter {s(o):.2f}, 68% {sr[int(.683*len(sr))]:.2f}, in same petal {s(o&(a.petal.values==a.petal.values[i0])):.2f}, like brightness {s(near):.2f} (n={near.sum()}) | target v {np.round(V[i0],2)} K {K[i0]:+.2f} = {K[i0]/kmj:+.1f} +- {s(o)/kmj:.1f} MJ -> limit {(max(K[i0],0)+3*s(o))/kmj:.1f}")
