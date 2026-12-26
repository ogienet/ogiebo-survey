import json, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
B='/home/claude/skeptic8/'; T=pd.read_csv(B+'targets_ref.csv'); D=pd.read_csv(B+'gaia/neighbours.csv')
def wm(d,e):
    d=np.asarray(d,float);e=np.asarray(e,float);k=np.isfinite(d)&np.isfinite(e)&(e>0);d,e=d[k],e[k]
    if not len(d): return np.nan,np.nan,np.nan
    w=1/e**2;m=(w*d).sum()/w.sum();c=((d-m)**2*w).sum()/max(1,len(d)-1); return m,np.sqrt(max(1,c)/w.sum()),c
rows=[]; import sys; SEL=[int(x) for x in sys.argv[1:]]; T=T[T.tic.isin(SEL)] if SEL else T
for t in T.itertuples():
    R=pd.read_csv(f'{B}out/{t.tic}_sectors.csv'); bad=(R.edap>1.0)|(R.wcs_dx.abs()>0.35)|(R.wcs_dy.abs()>0.35); bl=list(R.sec[bad]); R=R[~bad]
    E=pd.read_csv(f'{B}out/{t.tic}_events.csv'); E=E[~E.sec.isin(bl)]
    # per event dilution corrected with the sector PRF ratio
    rat=dict(zip(R.sec,R.dprf/R.dap)); E['dc']=100*E.d*E.sec.map(rat); E['ec']=100*E.e*E.sec.map(rat)
    p=E[E.k=='p']; s=E[E.k=='s']
    dep=wm(R.dprf,np.hypot(R.edprf,0.04*R.dprf)); 
    o=wm(p.dc[p.n%2!=0],p.ec[p.n%2!=0]); e=wm(p.dc[p.n%2==0],p.ec[p.n%2==0]); sc=wm(s.dc,s.ec)
    oe=(o[0]-e[0])/np.hypot(o[1],e[1])
    fl=0.0; x=wm(R.offE,R.eE); y=wm(R.offN,R.eN); off=np.hypot(x[0],y[0]); eo=np.hypot(x[0]*x[1],y[0]*y[1])/off
    # sys floor 
    chi=((R.dprf-dep[0])**2/(R.edprf**2)).sum()/max(1,len(R)-1)
    print(f"\nTIC {t.tic} nsec={len(R)} bad={bl} nev={len(p)}  depth(PRF,undiluted)={dep[0]:.2f}+-{dep[1]:.2f}% chi2r(sectors)={chi:.1f} raw ap={wm(R.dap,R.edap)[0]:.3f} cf={R.cf.median():.2f} odd={o[0]:.2f}+-{o[1]:.2f} even={e[0]:.2f}+-{e[1]:.2f} diff={oe:+.1f}sig  sec0.5={sc[0]:+.2f}+-{sc[1]:.2f}  off E={x[0]:+.2f}+-{x[1]:.2f} N={y[0]:+.2f}+-{y[1]:.2f} |off|={off:.2f}\" ({np.hypot(x[0]/x[1],y[0]/y[1]):.1f}sig)")
    C=json.load(open(f'{B}out/{t.tic}_cand.json')); d=D[D.tic==t.tic].set_index('source_id'); tg=d.loc[t.gaia_dr4]
    secs=pd.read_csv(f'{B}out/{t.tic}_sectors.csv').sec.values; keep=~np.isin(secs,bl)
    L=[]
    for k,v in C.items():
        v=np.array(v,float)[keep]
        if not len(v): continue
        # delta chi2 rescaled by reduced chi2 of the best fit
        dc=(v[:,0]/np.maximum(1,v[:,2]/25)).sum(); need=np.median(100*v[:,1]/v[:,3]); q=d.loc[int(k)]
        L.append((int(k),q.sep,q.phot_g_mean_mag-tg.phot_g_mean_mag,dc,need))
    L=sorted(L,key=lambda a:a[3]); base=[a for a in L if a[0]==t.gaia_dr4][0]
    print('   source test (id, sep", dG, dchi2 vs free position, eclipse depth needed %):'); 
    for a in L[:4]: print(f"      {'TARGET' if a[0]==t.gaia_dr4 else a[0]}  {a[1]:.1f}\"  {a[2]:+.2f}  dchi2={a[3]:.1f}  need={a[4]:.0f}%")
    rows.append(dict(tic=t.tic,nsec=len(R),nev=len(p),depth=dep[0],edepth=dep[1],odd=o[0],eodd=o[1],even=e[0],eeven=e[1],oesig=oe,sec=sc[0],esec=sc[1],offE=x[0],eE=x[1],offN=y[0],eN=y[1],bad=str(bl)))
pd.DataFrame(rows).to_csv(B+'out/summary.csv',index=False)
