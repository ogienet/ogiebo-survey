"""the Gaia part of the proof of place again, with the right Gaia DR4 numbers, for the signals of the cloud searches whose numbers had been rounded"""
import sys,glob,os,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/deep/w'); sys.path.insert(1,'/home/claude/gbulk'); import vet3; from vet3 import *; import fetch, catg
G='/home/claude/s6/gaia_right/'; os.makedirs(G,exist_ok=True)
d=pd.concat([pd.read_csv(p,dtype={'gaia':'int64','dr4':str}).assign(field=os.path.basename(p)[2:-4],base=b) for b in ('deep','s5') for p in glob.glob(f'/home/claude/{b}/C_s*.csv') if os.path.getsize(p)>60],ignore_index=True)
d=d[d.dr4.fillna('').str.contains('e+',regex=False)]; d=d[[int(float(a))!=b for a,b in zip(d.dr4,d.gaia)]].reset_index(drop=True); print(len(d),'signals'); O=[]
def gpart(r,s):
    fn=G+f'{s}.csv'
    if not os.path.exists(fn): g=fetch.grab(s); open(fn,'w').write('' if g is None or not len(g) else g.to_csv(index=False))
    if os.path.getsize(fn)<200: return None
    g=pd.read_csv(fn); g['btjd']=g.g_obs_time+2455197.5-2457000.0-19.5/86400; f=r; P,t0,dur,d0=r.P,r.t0,r.dur,r.depth0; U=LD(r.teff if np.isfinite(r.teff) else 5000.)
    if r.template=='planet': b,k=r.b_p,r.k_p; a=(r.rho_gaia*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3)
    else: b,k,a=r.b,r.k,r.aR
    o={}
    gsh=0.0
    for bn,u in (('g','G'),('bp','BP'),('rp','RP')):
        Y=g[bn+'_flux'].values.astype(float); X=g.btjd.values if bn=='g' else g[bn+'_obs_time'].values.astype(float)+2455197.5-2457000-19.5/86400; er=g[bn+'_flux_error'].values.astype(float); q=np.isfinite(Y)&np.isfinite(X); Y=Y[q];X=X[q];er=er[q]
        if len(Y)<8: continue
        er=er/np.median(Y); Y=Y/np.median(Y)-1; x=ph(X,P,t0); oo=np.abs(x)>0.6*dur; s=1.4826*np.median(np.abs(Y[oo]-np.median(Y[oo]))); Y=Y-np.median(Y[oo])
        def one(sh):
            m0=flux(ph(X,P,t0+sh),P,b,a,k,U[u],45/86400,1); q=np.isfinite(er)&(np.abs(Y)<0.25); q&=~((Y>4*s)|(Y<1.8*m0-4*s)&(m0<0)|(Y<-4*s)&(m0>-1e-9)); m=m0[q]; W=1/np.maximum(er[q],s)**2; den=(W*m*m).sum()
            if den<=0: return 1e9,np.nan,np.nan,0
            A1=(W*m*Y[q]).sum()/den; return (W*(Y[q]-A1*m)**2).sum()+(sh/0.0015)**2,A1,1/np.sqrt(den),int((m<-0.3*d0).sum())
        if bn=='g': gsh=min(np.linspace(-0.004,0.004,17),key=lambda v:one(v)[0])
        c2_,A1,eA,nn=one(gsh); o['G'+bn]=A1; o['eG'+bn]=eA; o['G'+bn+'_n']=nn; o['s'+bn]=s
    return o
for r in d.itertuples():
    m=catg.rows('nb',int(r.gaia),['dr3_source_id','source_id','probable_match','angular_distance'],'dr3_source_id')
    if not len(m): print(r.tic,'no DR4 match'); continue
    m['ok']=m.probable_match.astype(str).str.lower().isin(['true','t','1']); s=int(m.sort_values(['ok','angular_distance'],ascending=[False,True]).source_id.iloc[0]); g=gpart(r,s); q=r._asdict(); q['dr4']=s
    if g is None: q.update(bad2=r.bad,on2=r.onstar); O.append(q); print(r.tic,r.field,'no Gaia history'); continue
    q.update(g); q['nss']=None if pd.isna(q.get('nss')) else q['nss']; j=vet3.judge({**q,'eodd':q['eodd']*max(1,q.get('beta') or 1),'eeven':q['eeven']*max(1,q.get('beta') or 1),'esec':q['esec']*max(1,q.get('beta') or 1)}); q.update(on2=j['onstar'],bad2=j['bad'],Rpj2=j['Rpj'],rel2=j['rel']); O.append(q)
    print(int(r.tic),r.field,'P %.4f T %.2f Rp %.2f'%(r.P,r.T,j['Rpj']),'G %.2f+-%.2f (n %d)'%(g.get('Gg',np.nan),g.get('eGg',np.nan),g.get('Gg_n',0)),'on-star %.1f -> %.1f'%(r.onstar,j['onstar']),'| was:',r.bad if isinstance(r.bad,str) else 'pass','| now:',j['bad'] or 'PASS',flush=True)
pd.DataFrame(O).to_csv('/home/claude/s6/regaia.csv',index=False)
