import sys, os; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import *; from lc import phase, model, SH, wm
import contextlib, io
def series(tic,ra,dec,rad=1.5):
    f=f'{BASE[tic]}ztf/{tic}.pkl'; o={}
    if not os.path.exists(f): return o
    z=pd.read_pickle(f); fc=[c for c in z.columns if 'filt' in c.lower()][0]; s=np.hypot((z.objra-ra)*np.cos(np.radians(dec)),z.objdec-dec)*3600
    for fid,nm in ((1,'g'),(2,'r'),(3,'i')):
        L=[]
        for k in z[(s<rad)&(z[fc]==fid)].itertuples():
            lc=k.lightcurve; h,m,e,c=[np.asarray(lc[a]) if isinstance(lc,dict) else np.array([q[a] for q in lc]) for a in ('hmjd','mag','magerr','catflags')]; ok=(c<32768)&np.isfinite(m)
            if ok.sum()<20: continue
            L.append(np.c_[h[ok].astype(float)+2400000.5-2457000+69.184/86400,10**(-.4*(m[ok]-np.median(m[ok]))),e[ok]*.921,np.full(ok.sum(),len(L)),m[ok]])
        if L: o[nm]=np.vstack(L)
    return o
def base(t,y,grp,inn,w=25.):
    out=np.full(len(t),np.nan)
    for g in np.unique(grp):
        k=np.where(grp==g)[0]; o=k[~inn[k]]
        for i in k:
            q=o[(np.abs(t[o]-t[i])<w)&(o!=i)]
            if len(q)>=6: u=(t[q]-t[i])/w; W=(1-np.abs(u)**3)**3; med=np.median(y[q]); s=1.4826*np.median(np.abs(y[q]-med))+1e-6; W=W*(np.abs(y[q]-med)<4*s); out[i]=np.sum(W*y[q])/W.sum() if W.sum()>0 else med
            elif len(o)>=8: out[i]=np.median(y[o])
    return out
def depth(tic,a,ex=30/86400.):
    P,T0,D=EP[tic]; Dd=D/24; kk,b,ar=SH[tic]; t,y,e,g=a[:,0],a[:,1],a[:,2],a[:,3]; ph=phase(t,P,T0); inn=np.abs(ph)<.55*Dd; r=y/base(t,y,g,inn)-1; ok=np.isfinite(r); r,e,ph=r[ok],e[ok],ph[ok]; oo=np.abs(ph)>.55*Dd; s=1.4826*np.median(np.abs(r[oo]-np.median(r[oo]))); W=1/(e**2+max(s**2-np.median(e[oo])**2,0)); good=np.abs(r)<np.where(oo,5*s,.35); d0=model(np.array([0.]),P,kk,b,ar,1e-5)[0]
    def fit(p,sel):
        m=model(p[sel],P,kk,b,ar,ex)/d0; z=m==0; w=W[sel]; mu=(w[z]*r[sel][z]).sum()/w[z].sum(); v=r[sel]-mu; den=(w*m*m).sum(); return (-100*(w*m*v).sum()/den,100/np.sqrt(den),int((m>.5).sum())) if den>0 else (np.nan,np.nan,0)
    d,de,n=fit(ph,good); nul=[]
    for f in np.linspace(.09,.91,60):
        q=fit(phase(t[ok],P,T0+f*P),good&oo)
        if q[2]>=max(1,n/3): nul.append(q[0]/q[1])
    k=max(1.,1.4826*np.median(np.abs(np.array(nul)-np.median(nul)))) if len(nul)>10 else 1.4; return d,de*k,n,100*s
if __name__=='__main__':
    q=NB[(NB.sep>1.)&(NB.sep<40)&(NB.phot_g_mean_mag<19.6)].sort_values(['tic','sep']); near=pd.concat([pd.read_csv(f'{O}near_{t}.csv') for t in ORD]).set_index('sid'); ap=pd.read_csv(O+'aper.csv')
    for r in q.itertuples():
        dT=ap[(ap.tic==r.tic)&(ap.r==1.0)].cor.iloc[0]; f=near.loc[r.source_id].f if r.source_id in near.index else np.nan
        if not f>dT/100: continue      # too faint to make the dip even if fully hidden
        S=series(r.tic,r.ra,r.dec); o=[]
        for nm,a in S.items():
            try: d,e,n,s=depth(r.tic,a)
            except Exception as ex_: continue
            if n: o.append(f"{nm} {d:+.2f}+-{e:.2f}% (n{n})")
        n_=near.loc[r.source_id]; print(f"{NAME[r.tic]} {r.tic}: {r.source_id} at {r.sep:.1f}\" G {r.phot_g_mean_mag:.1f}, needs {dT/f:.1f}% | TESS own {n_.dim/n_.f:+.2f}+-{n_.edim/n_.f:.2f}% | ZTF own: "+(', '.join(o) if o else 'no data'),flush=True)
    T=[(t,series(t,GR.loc[t].ra,GR.loc[t].dec)) for t in (252905402,)]
    for t,S in T: print('target itself with the same code',NAME[t],', '.join('%s %.2f+-%.2f (n%d)'%((nm,)+depth(t,a)[:3]) for nm,a in S.items()))
    d=pd.read_csv(f'{O}978837928822306432_EPOCH_PHOTOMETRY.dat')[['g_obs_time','g_flux','g_flux_error']].dropna().to_numpy(float); P,T0,D=EP[252905402]; t=d[:,0]+2455197.5-2457000; y=100*(d[:,1]/np.median(d[:,1])-1); ph=phase(t,P,T0)*24; print('Ogiebo-13 neighbour, Gaia G: robust scatter %.2f%%, points within 3 h of mid-dip:'%(1.4826*np.median(np.abs(y))),' '.join(f"{a:+.2f}h:{b:+.2f}%" for a,b in sorted(zip(ph,y)) if abs(a)<3),'| faintest epochs at any phase:',np.sort(y)[:6].round(2))
