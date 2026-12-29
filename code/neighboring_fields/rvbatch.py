import sys, glob; import concurrent.futures as cf; from rvk2 import *; import pandas as pd
F=pd.concat([pd.read_csv(f) for f in glob.glob('work/finalists*.csv')]).drop_duplicates('tic').set_index('tic'); G=pd.read_csv('work/gauntlet.csv').drop_duplicates('tic',keep='last').set_index('tic')
TM={5240:[6512940226435062656,1107146846976017152,5060105897197110144,6501580720836818944,5357273275677035648]}
have=[(5240,TM[5240])]
for f in glob.glob('work/tmplset_*.txt'): a=open(f).read().split(); have.append((float(a[0]),[int(x) for x in a[1:]]))
def tset(teff,logg):
    c=min(have,key=lambda h:abs(h[0]-teff))
    if abs(c[0]-teff)<330: return c[1]
    try:
        q=f"SELECT TOP 12 source_id,rvs_spec_sig_to_noise AS sn FROM gaiadr4.gaia_source WHERE grvs_mag BETWEEN 6.8 AND 8.2 AND teff BETWEEN {teff-120:.0f} AND {teff+120:.0f} AND logg BETWEEN {logg-0.25:.2f} AND {logg+0.25:.2f} AND mh BETWEEN -0.4 AND 0.25"
        d=tapdf(q,t=120,tries=2).sort_values('sn',ascending=False); ss=[]
        for s in d.source_id.values[:5]:
            x=getspec(int(s))
            if x is not None: np.savez(f'/home/claude/east/work/tmpl_{s}.npz',w=x[0],f=x[1]); ss.append(int(s))
            if len(ss)>=3: break
        if ss: open(f'work/tmplset_{int(teff)}.txt','w').write(' '.join(map(str,[teff]+ss))); have.append((teff,ss)); return ss
    except Exception as e: print('template fallback',repr(e)[:80],flush=True)
    return c[1]
def fetch(tic):
    fn=f'work/rvs_{tic}.zip'
    if os.path.exists(fn): return tic,True
    u='https://gea.esac.esa.int/data-server/data?'+urllib.parse.urlencode({'RETRIEVAL_TYPE':'EPOCH_SPECTRUM_RVS','ID':f'Gaia DR4 {int(F.loc[tic].dr4)}','RELEASE':'Gaia DR4','FORMAT':'csv','DATA_STRUCTURE':'DATAMODEL_STANDARD'})
    for k in range(3):
        try:
            b=urllib.request.urlopen(u,timeout=200).read()
            if b[:2]==b'PK': open(fn,'wb').write(b); gaia_product(int(F.loc[tic].dr4),'EPOCH_PARAMETERS_RVS_SINGLE'); return tic,True
        except Exception as e: time.sleep(3)
    return tic,False
if __name__=='__main__':
    ids=[int(x) for x in sys.argv[1:]]; out='work/rvs_results.csv'; R=pd.read_csv(out).to_dict('records') if os.path.exists(out) else []
    with cf.ThreadPoolExecutor(5) as ex:
        for fu in cf.as_completed([ex.submit(fetch,t) for t in ids]):
            t,ok=fu.result()
            if not ok: print(t,'no spectra',flush=True); continue
            f=F.loc[t]; g=G.loc[t]
            try:
                V,L,p=run(t,f'work/rvs_{t}.zip',int(f.dr4),g.P,g.t0,tset(f.teff,f.logg)); s=L.sum(0); j=s.argmax(); sig=s[j]-np.median(s)
                Gm,K,Z=post(V,L,p,Kmax=120,dK=3); pk=np.exp(Z-Z.max()).sum(0); pk/=pk.sum(); c=np.cumsum(pk); q=[float(np.interp(x,c,K+(K[1]-K[0])/2)) for x in (.5,.16,.84,.025,.975,.0015,.9985)]
                M=f.mfl; Kstar=28.4329e-3*83.8*(M+.08)**(-2/3)*(g.P/365.25)**(-1/3); a=np.abs(K-Kstar).argmin(); z0=np.log(np.exp(Z-Z.max()).sum(0)); r=dict(tic=t,n=len(p),v=V[j],stack=sig,K=q[0],K16=q[1],K84=q[2],K975=q[4],K9985=q[6],Kstar=Kstar,dlnL_star=z0.max()-z0[a],Mmax3=q[6]/Kstar*83.8,Mmax2=q[4]/Kstar*83.8); R=[x for x in R if x['tic']!=t]+[r]; pd.DataFrame(R).to_csv(out,index=False)
                print(f"{t} n={len(p)} stack v={V[j]:.0f} (strength {sig:.0f}; Gaia rv {f.rv:.1f}+-{f.erv:.1f}) K={q[0]:.1f} [{q[1]:.1f},{q[2]:.1f}] 3sig<{q[6]:.1f} km/s | smallest star would give K={Kstar:.1f}: disfavoured by dlnL={r['dlnL_star']:.1f} | mass 2sig<{r['Mmax2']:.0f} 3sig<{r['Mmax3']:.0f} MJ",flush=True)
            except Exception as e: print(t,'ERR',repr(e)[:150],flush=True)
