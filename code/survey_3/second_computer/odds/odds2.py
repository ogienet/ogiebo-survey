
"""Odds program for the stars of the northern search that passed every rule. Same program and assumptions as for the 39 (odds.py); only the star table is built here."""
import os, sys, time, glob, json, pickle, subprocess, numpy as np, pandas as pd, concurrent.futures as cf
sys.path.insert(0,os.getcwd()); import phot; phot.C=os.environ['CS_WORKDIR']+'/.cache/fpp2/'; C2=phot.C; NO='.cache/north/'
def rows():
    L=[]
    for f in sorted(glob.glob(NO+'C_s*.csv')):
        try: c=pd.read_csv(f)
        except Exception: continue
        if 'bad' in c: c=c[(c.bad.isna()|(c.bad==''))&c.depth0.notna()].copy(); c.insert(0,'field',os.path.basename(f)[2:-4]); L.append(c)
    f=C2+'cloud_rows.csv'
    if os.path.exists(f): L.append(pd.read_csv(f))
    a=pd.concat(L,ignore_index=True).drop_duplicates('tic').reset_index(drop=True); m=pd.read_csv(C2+'list.csv',dtype={'dr4':'int64'}).drop_duplicates('tic',keep='last').set_index('tic').dr4; a['dr4']=np.array([int(m[int(t)]) if int(t) in m.index else int(d) for t,d in zip(a.tic,a.dr4)],dtype='int64'); return a
def table(a,V):
    R=[]
    for i,r in enumerate(a.to_dict('records')):
        f=r['template']=='free'; k,b=(r['k'],r['b']) if f else (r['k_p'],r['b_p']); ar=r['aR'] if f else (r['rho_gaia']*(r['P']*86400)**2*6.674e-8/(3*np.pi))**(1/3); T14=24*r['P']/np.pi*np.arcsin(np.clip(np.sqrt(max(0.05,(1+k)**2-b*b))/ar,0,1)); rel=max(1.,r['rel']) if np.isfinite(r['rel']) else 1.
        m=[(r['m_tide']*rel,1.3*r['em_tide']*rel)] if np.isfinite(r.get('m_tide',np.nan)) else []; v=V.get(int(r['tic']),{})
        if 'M' in v: m.append((v['M'],v['eM']))
        w=np.array([1/x[1]**2 for x in m]); Mc=(w*np.array([x[0] for x in m])).sum()/w.sum() if m else 0.; eMc=1/np.sqrt(w.sum()) if m else 500.
        R.append(dict(n=1000+i,tic=int(r['tic']),gaia=int(r['dr4']),ra=r['ra'],dec=r['dec'],T=r['T'],P=r['P'],Tc=r['t0'],D=T14,M=r['mfl'],R=r['rfl'],eR=.05*r['rfl'],Teff=r['teff'],E=(r['ag']/2.45 if np.isfinite(r['ag']) else .1),zg=r['zg'],ezg=r['ezg'],zr=r['zr'],ezr=r['ezr'],zi=r['zi'],ezi=r['ezi'],G=r['Gg'],eG=r['eGg'],Mc=Mc,eMc=eMc,k=k,Rp=r['Rpj'],twin=v.get('twin',0.),hid=0.,depth0=r['depth0'],field=r['field'],rel=rel))
    return pd.DataFrame(R)
def retime(r,LC):
    """period and mid-time from all sectors at once: each sector's own mid-time by a box, then a straight line"""
    D=r.D/24; W=max(1.7*D,.16); W=min(W,.42*r.P); O=[]
    for l in LC:
        if l['tic']!=r.tic or 'err' in l or not .05<l['cf']<1.4: continue
        F=phot.fold(l,r.P,r.Tc,D,W)
        if F is None: continue
        x,y,s,n=F; g=np.arange(-.022,.0221,.001); S=[]
        for d in g:
            i=np.abs(x-d)<.42*D; o=np.abs(x-d)>.6*D
            if i.sum()<3 or o.sum()<5: S.append(1e9); continue
            z=np.clip((.5*D-np.abs(x-d))/(.18*D),0,1); w=1/s**2; A=np.vstack([z,np.ones(len(z))]).T; c=np.linalg.solve((A*w[:,None]).T@A,(A*w[:,None]).T@y); S.append((w*(y-A@c)**2).sum() if c[0]<0 else 1e9)
        S=np.array(S); j=S.argmin()
        if S[j]>1e8 or j in(0,len(g)-1): continue
        p=np.polyfit(g[max(0,j-3):j+4],S[max(0,j-3):j+4],2)
        if p[0]<=0: continue
        O.append((np.median(n),-p[1]/2/p[0],max(1/np.sqrt(p[0]),.0007)))
    if len(O)<2: return r.P,r.Tc,len(O),np.nan
    O=np.array(O); n0=0; w=1/O[:,2]
    for _ in range(3):
        c=np.polyfit(O[:,0],O[:,1],1,w=w); q=np.abs(O[:,1]-np.polyval(c,O[:,0]))*1/O[:,2]; w=np.where(q>4,1e-3,1)/O[:,2]
    return r.P+c[0],r.Tc+c[1],len(O),float(np.sqrt(np.mean(np.minimum(q,6)**2)))
if __name__=='__main__':
    V=json.load(open(C2+'spectra.json')) if os.path.exists(C2+'spectra.json') else {}; V={int(k):v for k,v in V.items()}
    want=[int(x) for x in sys.argv[1:]]; A=table(rows(),V); f=C2+'table.csv'; old=pd.read_csv(f) if os.path.exists(f) else None
    if old is not None: # keep the numbers given before
        m=dict(zip(old.tic,old.n)); nx=int(old.n.max())+1
        for i,t in A.tic.items():
            if t in m: A.loc[i,'n']=m[t]
            else: A.loc[i,'n']=nx; nx+=1
    J=json.load(open(C2+'sectors.json')); pk=C2+'lc.pkl'; LC=pickle.load(open(pk,'rb')) if os.path.exists(pk) else []; have={(l['tic'],l['sec']) for l in LC}
    A=A[A.tic.isin([int(k) for k in J])]; todo=[(r.tic,r.gaia,s) for r in A.itertuples() for s in J[str(r.tic)] if (r.tic,s) not in have and os.path.exists(C2+f'cut/{r.tic}_{s}.npz')]
    if todo:
        with cf.ProcessPoolExecutor(6) as ex: LC+=list(ex.map(phot.one,todo))
        pickle.dump(LC,open(pk,'wb'))
    print(time.strftime('%H:%M:%S'),'light curves',len(LC),'not usable',[(l['tic'],l['sec'],l['err'][:60]) for l in LC if 'err' in l][:12],flush=True)
    for i in A.index:
        r=A.loc[i]; P,Tc,ns,q=retime(r,LC); A.loc[i,['P','Tc']]=P,Tc; A.loc[i,['nt','qt']]=ns,q
    A.to_csv(f,index=False)
    import odds, fakes; cp=odds.cp; N=pd.read_csv(C2+'neighbours.csv',dtype={'source_id':'int64'}); G=C2+'odds2.csv'; out=pd.read_csv(G).to_dict('records') if os.path.exists(G) else []
    def temp(): return int(subprocess.run(['/usr/lib/wsl/lib/nvidia-smi','--query-gpu=temperature.gpu','--format=csv,noheader,nounits'],capture_output=True,text=True,timeout=20).stdout)
    for _,r in A.iterrows():
        if want and r.tic not in want: continue
        if not want and any(o['tic']==r.tic for o in out): continue
        try:
            D=odds.load(r,LC); r=r.copy(); fac=r.depth0*100/D['depth']
            for c in ('zg','ezg','zr','ezr','zi','ezi','G','eG'): r[c]=r[c]*fac
            row=dict(n=int(r.n),tic=int(r.tic),field=r.field,P=r.P,Tc=r.Tc,D=r.D,fac=fac,depth=D['depth'],edepth=D['edepth'],sec=D['sec'],esec=D['esec'],oe=D['oe'],eoe=D['eoe'],share=D['cf'],nsec=D['nsec'],ndip=D['ndip'],dropped=D['drop'],Mc=r.Mc,eMc=r.eMc,twin=r.twin,nt=r.nt,qt=r.qt)
            for lab,cfg in (('base',{}),('caut',odds.CAUTIOUS)):
                while temp()>88: time.sleep(4)
                odds.CFG.update(odds.BASE); odds.CFG.update(cfg); q=odds.side(r,N); R=odds.run(r,D,q,nb=6,seed=11,keep=[0]); g=odds.groups(R['W']); b=R['best']; odds.CFG.update(odds.BASE)
                row.update({lab+'_'+k:v for k,v in g.items()}); row.update({lab+f'_b{i}':v for i,v in enumerate(b)}); row[lab+'_noise']=R['scale']
                if lab=='base':
                    row['dMS']=q['dMS']; K=[d for j,w,d in R['keep'] if j==0]
                    for k in ('Rp','b','k'):
                        z=np.concatenate([d[k] for d in K]) if K else np.array([np.nan]); row[k+'_fit']=float(np.median(z)); row['e'+k+'_fit']=float(np.std(z))
                    sh=fakes.shape(r,D,R['scale']); row['held'],row['free']=sh[0],sh[1]
            out=[o for o in out if o['tic']!=row['tic']]+[row]; pd.DataFrame(out).to_csv(G,index=False)
            print(f"{row['tic']} P {r.P:.6f} ({int(r.nt)} sectors, timing {r.qt:.1f}) depth {D['depth']:.2f}% share {D['cf']:.2f} | planet {row['base_planet']:.3f} cautious {row['caut_planet']:.3f} | brown dwarf {row['base_brown_dwarf']:.1e} small star {row['base_small_star']:.1e} hidden pair {row['base_hidden_pair']:.1e} twin {row['base_twin']:.1e} hidden planet {row['base_hidden_planet']:.1e} background {row['base_background']:.1e} | Rp {row['Rp_fit']:.2f}+-{row['eRp_fit']:.2f} b {row['b_fit']:.2f} | above MS {-row['dMS']:.2f} | shape {row['held']-row['free']:.1f} | sec {D['sec']:.3f}+-{D['esec']:.3f} oe {D['oe']:.2f}+-{D['eoe']:.2f} | fac {fac:.2f} Mc {r.Mc:.0f}+-{r.eMc:.0f} noise {row['base_noise']:.2f}",flush=True)
        except Exception as e:
            import traceback; print(int(r.tic),'FAILED',repr(e)[:200],traceback.format_exc()[-400:],flush=True)
    print('ODDS2 DONE',time.strftime('%H:%M:%S'),flush=True)
