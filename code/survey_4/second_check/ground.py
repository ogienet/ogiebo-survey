import sys; sys.path.insert(0,'/home/claude/skeptic8/code')
from gaia_nb import B
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
T=pd.read_csv(B+'targets_ref.csv',dtype={'tic':str,'gaia_dr4':str}).to_dict('records')
sel=sys.argv[1:]
T=[t for t in T if not sel or t['tic'] in sel]
rv=pd.read_csv(B+'gaia/tab_all_source_rvs.csv').set_index('source_id')
def dep(t,f,e,P,T0,D,label,sigclip=5,shift=0.):
    """depth (%) from flux f normalised; in = |ph|<0.33D ; out = |ph|>0.6D"""
    ph=((t-T0-shift*P+P/2)%P)-P/2
    i=np.abs(ph)<0.33*D; o=np.abs(ph)>0.6*D
    if i.sum()<1 or o.sum()<10: return np.nan,np.nan,i.sum(),o.sum()
    m=np.median(f[o]); s=1.4826*np.median(np.abs(f[o]-m))
    w=1/(e**2+max(0,s**2-np.median(e)**2))
    ok=np.ones(len(f),bool); ok[o]=np.abs(f[o]-m)<sigclip*s
    a=np.average(f[i],weights=w[i]); b=np.average(f[o&ok],weights=w[o&ok])
    ee=np.sqrt(1/w[i].sum()+1/w[o&ok].sum())
    return 100*(1-a/b),100*ee/b,i.sum(),o.sum()
if __name__=='__main__':
  rows=[]
  for x in T:
    tic=x['tic']; P=float(x['period_d']); T0=float(x['epoch_btjd']); D=float(x['duration_h'])/24
    r=dict(tic=tic)
    g=pd.read_csv(f"{B}gaia/{tic}_EPOCH_PHOTOMETRY.dat")
    line=f"TIC {tic} Gaia:"
    for b in ['g','bp','rp']:
        d=g[[f'{b}_obs_time',f'{b}_flux',f'{b}_flux_error']].dropna().to_numpy(float)
        t=d[:,0]+2455197.5-2457000; med=np.median(d[:,1])
        y=dep(t,d[:,1]/med,d[:,2]/med,P,T0,D,b)
        y2=dep(t,d[:,1]/med,d[:,2]/med,P,T0,D,b,shift=0.5)
        line+=f"  {b.upper()} {y[0]:.2f}+-{y[1]:.2f}% (n={y[2]}/{y[3]}; sec {y2[0]:.2f}+-{y2[1]:.2f})"
        r[b]=y[0]; r[b+'e']=y[1]; r[b+'n']=y[2]
        if b=='g':
            ph=((t-T0+P/2)%P)-P/2; i=np.abs(ph)<0.5*D
            ing=[(round(24*p,2),round(100*(1-v),2)) for p,v in zip(ph[i],d[i,1]/med)]
            # null: random epochs
            nul=[dep(t,d[:,1]/med,d[:,2]/med,P,T0,D,b,shift=s)[0] for s in np.linspace(0.12,0.88,60)]
            r['gnull']=np.nanstd(nul); epoch=np.round((t[i]-T0)/P).astype(int)
    print(line); print('    G in-transit (h from mid, %dip):',ing, 'null std %.2f'%r['gnull'])
    print('    epoch parity:', list(epoch%2))
    q=rv.loc[int(x['gaia_dr4'])] if int(x['gaia_dr4']) in rv.index else rv.iloc[0]*np.nan if False else rv.reindex([int(x['gaia_dr4'])]).iloc[0]
    print(f"    RVS: n={q.rv_nb_stat_transits} std={q.rv_std_dev:.2f} mean_err={q.rv_mean_of_errors:.2f} robust std={q.rv_std_dev_robust:.2f} err={q.rv_mean_of_errors_robust:.2f} uwe={q.rv_uwe:.3f}/{q.rv_uwe_robust:.3f} chi2p={q.rv_chisq_pvalue} amp_rob={q.rv_amplitude_robust:.1f} MAD={q.rv_mad:.2f} double={q.fraction_double_lined} vbroad={q.vbroad}+-{q.vbroad_error} sb2={q.rv_assumed_sb2} valid={q.radial_velocity_single_is_valid} err={q.radial_velocity_single_error}")
    # ZTF
    z=pd.read_pickle(f"{B}ztf/{tic}.pkl")
    fc=[c for c in z.columns if 'filt' in c.lower()][0]
    s=z[z.sep<1.8]
    zl="    ZTF:"
    for fid,nm in [(1,'g'),(2,'r'),(3,'i')]:
        TT=[];FF=[];EE=[];
        for k in s[s[fc]==fid].itertuples():
            lc=k.lightcurve
            if isinstance(lc,dict): h,m,e,c=[np.asarray(lc[a]) for a in ('hmjd','mag','magerr','catflags')]
            else:
                h,m,e,c=[np.array([q_[a] for q_ in lc]) for a in ('hmjd','mag','magerr','catflags')]
            ok=(c<32768)&np.isfinite(m)
            if ok.sum()<20: continue
            f=10**(-0.4*(m[ok]-np.median(m[ok])))
            TT.append(h[ok].astype(float)+2400000.5-2457000+69.184/86400); FF.append(f); EE.append(e[ok]*0.921)
        if not TT: zl+=f"  {nm} none"; continue
        t=np.concatenate(TT);f=np.concatenate(FF);e=np.concatenate(EE)
        y=dep(t,f,e,P,T0,D,nm); y2=dep(t,f,e,P,T0,D,nm,shift=0.5)
        nul=np.nanstd([dep(t,f,e,P,T0,D,nm,shift=s_)[0] for s_ in np.linspace(0.12,0.88,60)])
        ph=np.round((t-T0)/P).astype(int)%2
        yo=dep(t[ph==1],f[ph==1],e[ph==1],P,T0,D,nm); ye=dep(t[ph==0],f[ph==0],e[ph==0],P,T0,D,nm)
        zl+=f"\n      {nm} {y[0]:.2f}+-{y[1]:.2f}% (n={y[2]}/{y[3]}, null {nul:.2f}) sec {y2[0]:.2f}+-{y2[1]:.2f} odd {yo[0]:.2f}+-{yo[1]:.2f} even {ye[0]:.2f}+-{ye[1]:.2f}"
        r['z'+nm]=y[0]; r['z'+nm+'e']=y[1]; r['z'+nm+'nul']=nul; r['z'+nm+'n']=y[2]
        np.savez(f"{B}ztf/{tic}_{nm}.npz",t=t,f=f,e=e)
    print(zl,flush=True)
    rows.append(r)
  pd.DataFrame(rows).to_csv(B+'out/ground.csv',index=False)
