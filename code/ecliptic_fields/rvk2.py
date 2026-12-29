import sys; from rvk import *; from scipy.ndimage import gaussian_filter1d
def run(tic,zipf,rvfile_sid,P,T0,tmpls,verbose=True,shuffle=None):
    E=load_epochs(zipf); r=gaia_product(rvfile_sid,'EPOCH_PARAMETERS_RVS_SINGLE'); tt=dict(zip(r.transit_id.astype(int),r.obs_time_rv.values.astype(float)+2455197.5-2457000.0))
    V=np.arange(-420,421,2.0); L=np.zeros((len(E),len(V))); phs=[]; 
    T=[np.load(f'/home/claude/belt/work/tmpl_{s}.npz') for s in tmpls]; w0=T[0]['w']; tf=np.nanmean([np.interp(w0,x['w'][np.isfinite(x['f'])],x['f'][np.isfinite(x['f'])]) for x in T],axis=0)
    for i,(tid,w,f,e) in enumerate(E):
        k=np.isfinite(f)&np.isfinite(e)&(w>846.8)&(w<869.2); w,f,e=w[k],f[k],e[k]; k=np.abs(f-np.median(f))<6*np.median(e); w,f,e=w[k],f[k],e[k]
        for j,v in enumerate(V):
            m=np.interp(w/(1+v/c0),w0,tf)            # template shifted to velocity v
            # free continuum level (a+b*x) times template
            x=(w-858)/12; A=np.vstack([m,m*x]).T/e[:,None]; co,_,_,_=np.linalg.lstsq(A,f/e,rcond=None); res=f/e-A@co; L[i,j]=-0.5*res@res
        phs.append(ph(tt.get(tid,np.nan),P,T0)/P)
    phs=np.array(phs); L-=L.max(1,keepdims=True)
    return V,L,phs
def post(V,L,phs,Kmax=160,dK=2.0,sg=1):
    G=np.arange(-200,201,2.0); K=np.arange(-Kmax,Kmax+0.1,dK); Z=np.zeros((len(G),len(K))); ok=np.isfinite(phs); ph_,L_=phs[ok],L[ok]
    for b,k in enumerate(K):
        dv=-k*np.sin(2*np.pi*ph_)
        for a,g in enumerate(G): Z[a,b]=sum(np.interp(g+d,V,l) for d,l in zip(dv,L_))
    return G,K,Z
if __name__=='__main__':
    tm=[6512940226435062656,1107146846976017152,5060105897197110144,6501580720836818944,5357273275677035648]
    V,L,p=run(393946979,'/home/claude/belt/work/EPOCH_SPECTRUM_RVS.csv',1505354945981466496,1.12014983,1739.38426,tm); np.savez('/home/claude/belt/work/rvk_393946979.npz',V=V,L=L,p=p)
    s=L.sum(0); j=s.argmax(); print('stack, no orbital motion: best v',V[j],'dlnL over median',s[j]-np.median(s)); q=V[(s[j]-s)<0.5]; print(' 1-sigma',q.min(),q.max()); print('phases ok',np.isfinite(p).sum(), np.histogram(p,bins=[-.5,-.25,0,.25,.5])[0])
    G,K,Z=post(V,L,p); a,b=np.unravel_index(Z.argmax(),Z.shape); print('best gamma,K',G[a],K[b],'lnL gain over K=0:',Z.max()-Z[:,np.abs(K).argmin()].max())
    pk=np.exp(Z-Z.max()).sum(0); pk/=pk.sum(); cdf=np.cumsum(pk); print('K median %.1f, 68%% [%.1f,%.1f], 95%% [%.1f,%.1f], 99.7%% [%.1f,%.1f] km/s'%tuple(np.interp(x,cdf,K+(K[1]-K[0])/2) for x in (.5,.16,.84,.025,.975,.0015,.9985)))
    np.savez('/home/claude/belt/work/rvkpost_393946979.npz',G=G,K=K,Z=Z,pk=pk)
    # injection check: what would a 0.12 Msun companion (K=25 km/s) look like?
