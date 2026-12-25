# template-fit depth in ZTF g,r,i and Gaia G,BP,RP with slow-trend removal, refined ephemeris, random-phase null
import sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0,'/home/claude/skeptic2/code')
from tess import tpl
B='/home/claude/skeptic2/'; T=pd.read_csv(B+'targets_ref.csv'); sel=[int(a) for a in sys.argv[1:]] or list(T.tic)
def detr(t,f,e,intr,w=20.,grp=None):
    # running weighted median of out-of-transit points within +-w days (per group)
    out=np.ones_like(f); grp=np.zeros(len(t)) if grp is None else grp
    for g in np.unique(grp):
        k=np.where(grp==g)[0]; o=k[~intr[k]]
        for i in k:
            q=o[(np.abs(t[o]-t[i])<w)&(o!=i)]
            out[i]=np.median(f[q]) if len(q)>=7 else np.median(f[o]) if len(o) else 1
    return f/out
def fit(t,f,e,P,T0,D,sh=0.,T23=0.6):
    ph=((t-T0-sh*P+P/2)%P)-P/2; m=tpl(ph,D,T23*D,30/86400.); o=m==0
    s=1.4826*np.median(np.abs(f[o]-np.median(f[o]))); s0=max(0,s**2-np.median(e)**2); w=1/(e**2+s0); ok=np.abs(f-np.median(f[o])*(1-0.0))<np.where(o,4.5*s,0.15)
    X=np.c_[np.ones(ok.sum()),-m[ok]]; W=w[ok]; C=np.linalg.inv((X*W[:,None]).T@X); c=C@((X*W[:,None]).T@f[ok]); r=f[ok]-X@c; chi=(W*r**2).sum()/(ok.sum()-2)
    return 100*c[1]/c[0],100*np.sqrt(C[1,1]*max(1,chi)),int((m[ok]>0.5).sum()),ok,m
def main():
    rows=[]
    for t in T[T.tic.isin(sel)].itertuples():
        P,T0,D=t.period_d,t.epoch_btjd,t.duration_h/24; line=f"TIC {t.tic}:"; row=dict(tic=t.tic)
        ser={}
        z=pd.read_pickle(f"{B}ztf/{t.tic}.pkl"); fc=[c for c in z.columns if 'filt' in c.lower()][0]
        for fid,nm in [(1,'zg'),(2,'zr'),(3,'zi')]:
            A=[]
            for gi,k in enumerate(z[(z.sep<1.8)&(z[fc]==fid)].itertuples()):
                lc=k.lightcurve; h,m,e,c=[np.asarray(lc[a]) if isinstance(lc,dict) else np.array([q[a] for q in lc]) for a in ('hmjd','mag','magerr','catflags')]
                ok=(c<32768)&np.isfinite(m)
                if ok.sum()<20: continue
                f=10**(-0.4*(m[ok]-np.median(m[ok]))); A.append(np.c_[h[ok].astype(float)+2400000.5-2457000+69.184/86400,f,e[ok]*0.921,np.full(ok.sum(),gi)])
            if A: ser[nm]=np.vstack(A)
        g=pd.read_csv(f"{B}gaia/{t.tic}_EPOCH_PHOTOMETRY.dat")
        for b in ['g','bp','rp']:
            d=g[[f'{b}_obs_time',f'{b}_flux',f'{b}_flux_error']].dropna().to_numpy(float); med=np.median(d[:,1]); ser['G'+b]=np.c_[d[:,0]+2455197.5-2457000,d[:,1]/med,d[:,2]/med,np.zeros(len(d))]
        for nm,a in ser.items():
            tt,f,e,gr=a.T; ph=((tt-T0+P/2)%P)-P/2; intr=np.abs(ph)<0.55*D
            fd=detr(tt,f,e,intr,20. if nm[0]=='z' else 40.,gr)
            try: d,de,n,ok,m=fit(tt,fd,e,P,T0,D)
            except Exception: line+=f"\n   {nm}: no in-transit points"; continue
            if n<1: line+=f"\n   {nm}: no in-transit points"; continue
            nul=[]
            for s in np.linspace(0.1,0.9,81):
                # null: treat fake phase identically
                ph2=((tt-T0-s*P+P/2)%P)-P/2
                if (np.abs(ph2)<0.3*D).sum()<max(1,n//2): continue
                k=~intr
                try: nul.append(fit(tt[k],fd[k],e[k],P,T0,D,s)[0])
                except Exception: pass
            ns=1.4826*np.median(np.abs(np.array(nul)-np.median(nul))) if len(nul)>8 else np.nan; er=np.nanmax([de,ns])
            # odd/even & secondary
            ep=np.round((tt-T0)/P).astype(int); oe=[]
            for par in (1,0):
                k=(ep%2==par)|~intr
                try: q=fit(tt[k],fd[k],e[k],P,T0,D); oe.append(q[:3])
                except Exception: oe.append((np.nan,np.nan,0))
            try: s5=fit(tt[~intr],fd[~intr],e[~intr],P,T0,D,0.5)
            except Exception: s5=(np.nan,np.nan,0)
            line+=f"\n   {nm}: {d:.2f}+-{er:.2f}% (formal {de:.2f}, null {ns:.2f}, n_in={n}/{len(tt)}, rms={100*np.std(fd[~intr][np.abs(fd[~intr]-1)<0.1]):.2f}%) odd {oe[0][0]:.2f}+-{oe[0][1]:.2f}({oe[0][2]}) even {oe[1][0]:.2f}+-{oe[1][1]:.2f}({oe[1][2]}) sec0.5 {s5[0]:+.2f}+-{s5[1]:.2f}"
            for a_,b_ in zip(('d','e','n','odd','eodd','even','eeven','sec','esec'),(d,er,n,oe[0][0],oe[0][1],oe[1][0],oe[1][1],s5[0],s5[1])): row[nm+a_]=b_
            if nm=='Gg':
                pp=24*ph; k=np.abs(pp)<12*D; line+='   G pts: '+' '.join(f'{x:+.2f}h:{100*(1-y):.2f}' for x,y in sorted(zip(pp[k],fd[k])))
            np.save(f'{B}out/{t.tic}_{nm}.npy',np.c_[tt,fd,e])
        print(line,flush=True); rows.append(row)
    new=pd.DataFrame(rows)
    import os
    f=B+'out/colour.csv'
    if os.path.exists(f): old=pd.read_csv(f); new=pd.concat([old[~old.tic.isin(new.tic)],new])
    new.to_csv(f,index=False)
    

if __name__=='__main__': main()
