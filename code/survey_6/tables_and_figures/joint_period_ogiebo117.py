"""the period of Ogiebo-117 (TIC 386744543) from three TESS transit times, Gaia G and ZTF g, r, i together: a scan with the TESS mid-time held, then the joint posterior of period and mid-time"""
import sys,os; os.chdir('/home/claude/np16'); sys.path.insert(0,'/home/claude/np16')
import numpy as np, pandas as pd, pickle, glob, re, ffi
from gauntlet import flux
t=386744543; R=pd.read_csv('work/final3.csv').set_index('tic').loc[t]; f=pd.read_csv('work/finalists.csv').set_index('tic').loc[t]
O='/home/claude/skeptic34/out/'
D={}
for b in ('zg','zr','zi','Gg','Gbp','Grp'):
    a=np.load(O+f'{t}_{b}.npy',allow_pickle=True); print(b,a.shape,a[:2].tolist() if a.ndim==2 else a); D[b]=a
for fn in sorted(glob.glob(f'tpf/{t}_s*.fits')):
    s=int(re.search(r'_s(\d+)',fn).group(1))
    try: p=ffi.phot(fn,f.ra,f.dec,2.88440,2537.0845,.17)
    except Exception as e: print(s,'error',repr(e)[:100]); continue
    print(s,None if p is None else (len(p['t']),'scatter %.4f'%p['s'],'t %.1f-%.1f'%(p['t'].min(),p['t'].max()),'cad',p['cad']))
print('fit',R.P,R.T0,R.b,R.aR,R.k,R.T14h)
from vetlib import ph
Tm,eT=2537.0845,0.0021   # middle of the three good sectors (epoch 12), 44:2511.13216 45:2537.08449 46:2563.03665
U={'T':(.3,.2)}
q=pickle.load(open(f'work/final3_{t}.pkl','rb')); print(type(q),list(q)[:20] if isinstance(q,dict) else '')
Uq=q['U'] if isinstance(q,dict) and 'U' in q else None; print(Uq)
def model(x,P): return flux(x,P,R.b,R.aR,R.k,Uq['T'] if Uq else (.3,.2),.0003,1)
Ps=np.arange(2.8815,2.8876,5e-6); res={}
for b in ('zg','zr','zi','Gg'):
    a=D[b]; tt,y,e=a[:,0].astype(float),a[:,1].astype(float),a[:,2].astype(float); g=np.isfinite(y)&np.isfinite(e); tt,y,e=tt[g],y[g],e[g]; m0=np.median(y); s=1.4826*np.median(abs(y-m0)); g=abs(y-m0)<5*max(s,1e-4); tt,y,e=tt[g],y[g]/m0,np.maximum(e[g],s); out=[]
    for P in Ps:
        x=ph(tt,P,Tm); m=model(x,P); d=m-np.nanmax(m); w=1/e**2; A=np.vstack([d,np.ones(len(d))]).T
        d=np.nan_to_num(d); 
        if (d<-1e-5).sum()<1 or np.ptp(d)<1e-6: out.append((0,9,0,0)); continue
        C=np.linalg.inv((A*w[:,None]).T@A+np.diag([1e-6,1e-6])); c=C@((A*w[:,None]).T@y); dchi=(w*(y-(w*y).sum()/w.sum())**2).sum()-(w*(y-A@c)**2).sum(); chi1=(w*(y-(w*y).sum()/w.sum())**2).sum()-(w*(y-(1+d)*((w*y*(1+d)).sum()/(w*(1+d)**2).sum()))**2).sum(); out.append((c[0],C[0,0]**.5,dchi,chi1))
    res[b]=np.array(out)
tot=sum(res[b][:,3] for b in res)   # gain of the full-depth dip over no dip, all bands
i=np.argsort(-tot)[:1]; best=[]
o=np.argsort(-tot); 
for j in o:
    if all(abs(Ps[j]-Ps[k])>6e-5 for k in best): best.append(j)
    if len(best)>=8: break
P1,eP1=2.8835835,0.0002767
for j in best: print('P %.6f'%Ps[j],'gain %.1f'%tot[j],'TESS off %.1f sig'%((Ps[j]-P1)/eP1),{b:'%.2f+-%.2f'%tuple(res[b][j,:2]) for b in res})
for P in (2.884357,2.884457,2.883584): j=np.argmin(abs(Ps-P)); print('at %.6f'%Ps[j],'gain %.1f'%tot[j],{b:'%.2f+-%.2f'%tuple(res[b][j,:2]) for b in res})
print('typical best gain elsewhere: outside 5 sigma of TESS', np.sort(tot[abs(Ps-P1)>5*eP1])[-3:])
np.save('scan_ogiebo117.npy',np.vstack([Ps,tot]))

# ---- second part: joint posterior
# joint posterior of P and Tc (middle of sector 45): three TESS times + Gaia G, ZTF g r i with the full-depth model
TT=np.array([[-9,2511.1321603412894,.0031234592351792],[0,2537.0844929868936,.003587883624048],[9,2563.0366493743686,.0039344700777986]])
S={}
for b in ('zg','zr','zi','Gg'):
    a=D[b]; tt,y,e=a[:,0].astype(float),a[:,1].astype(float),a[:,2].astype(float); g=np.isfinite(y)&np.isfinite(e); tt,y,e=tt[g],y[g],e[g]; m0=np.median(y); s=1.4826*np.median(abs(y-m0)); g=abs(y-m0)<5*max(s,1e-4); S[b]=(tt[g],y[g]/m0,np.maximum(e[g],s))
Pg=np.arange(2.8836,2.88521,1e-5); Tg=np.arange(2537.0845-.016,2537.0845+.0161,.001); G=np.zeros((len(Pg),len(Tg))); 
xx=np.arange(-1.45,1.45,.001); mm=model(xx,2.8844); mm=mm-np.nanmax(mm); mm=np.nan_to_num(mm)
for b,(tt,y,e) in S.items():
    w=1/e**2; n0=(w*(y-(w*y).sum()/w.sum())**2).sum()
    for i,P in enumerate(Pg):
        for j,T in enumerate(Tg):
            d=np.interp(ph(tt,P,T),xx,mm); f=1+d; G[i,j]+=n0-(w*(y-f*((w*y*f).sum()/(w*f*f).sum()))**2).sum()
for inf in (1,1.5,2):
    C=np.zeros_like(G)
    for E,T0,e in TT: C+=((T0-(Tg[None,:]+E*Pg[:,None]))/(e*inf))**2
    L=G-C; i,j=np.unravel_index(L.argmax(),L.shape); W=np.exp((L-L.max())/2); pp=W.sum(1)/W.sum(); pt=W.sum(0)/W.sum(); mP=(pp*Pg).sum(); sP=((pp*(Pg-mP)**2).sum())**.5; mT=(pt*Tg).sum(); sT=((pt*(Tg-mT)**2).sum())**.5
    print('timing errors x%.1f'%inf,'best P %.5f T %.4f gain %.1f timing chi2 %.1f net %.1f'%(Pg[i],Tg[j],G[i,j],C[i,j],L[i,j]),'| mean P %.5f +- %.5f Tc %.4f +- %.4f'%(mP,sP,mT,sT))
q=pd.DataFrame([dict(b=b,n=len(v[0])) for b,v in S.items()]); print(q.to_string(index=False)); i,j=np.unravel_index((G-sum(((T0-(Tg[None,:]+E*Pg[:,None]))/(e*1.5))**2 for E,T0,e in TT)).argmax(),G.shape)
P,T=Pg[i],Tg[j]
for b,(tt,y,e) in S.items():
    x=ph(tt,P,T); d=np.interp(x,xx,mm); w=1/e**2; A=np.vstack([d,np.ones(len(d))]).T; C=np.linalg.inv((A*w[:,None]).T@A); c=C@((A*w[:,None]).T@y); k=abs(x)<.0868; print(b,'relative depth %.2f +- %.2f'%(c[0],C[0,0]**.5),'points inside',k.sum(),'years',sorted({int(2014.93+(v+100)/365.25) if 0 else int(2015+(v+2457000-2457023.5)/365.25) for v in tt[k]}))
