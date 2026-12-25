# every test again on the final list with the precise periods; errors from the scatter of the same measurement at other phases
import sys, pickle, numpy as np, pandas as pd; from final_fit2 import load, F; from gauntlet import flux; from vetlib import ph
R=pd.read_csv('work/final.csv').drop_duplicates('tic').set_index('tic'); E=pd.read_csv('work/ephem_all.csv').set_index('tic'); out=[]
def amp(X,Y,W,m,q):
    # least squares amplitude with a free offset, using points in q
    w=W[q]; mm=m[q]; y=Y[q]; sw=w.sum()
    if sw<=0: return np.nan
    mb=(w*mm).sum()/sw; yb=(w*y).sum()/sw; d=(w*(mm-mb)**2).sum(); return (w*(mm-mb)*(y-yb)).sum()/d if d>0 else np.nan
for t in [int(a) for a in sys.argv[1:]] or list(R.index):
    q=pickle.load(open(f'work/final_{t}.pkl','rb')); P,T0,dur,U,D=load(t); dt,b,lr,k,Dl=q['best']; a=(np.exp(lr)*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3); T=[v for v in D if v[0]=='T']; hw=max(R.loc[t].T14h/24*0.5,0.03); win=hw*2.2
    X=np.concatenate([v[1] for v in T]); Y=np.concatenate([v[2] for v in T]); W=np.concatenate([v[3] for v in T]); ex=np.concatenate([np.full(len(v[1]),v[4]) for v in T]); T1=q['T1']+dt
    gx=np.arange(-win*1.1,win*1.1,0.0004); tm={e:flux(gx,P,b,a,k,U['T'],e,11 if e>.015 else 5 if e>.005 else 3) for e in np.unique(np.round(ex,6))}; exr=np.round(ex,6)
    def model(x): 
        m=np.zeros(len(x))
        for e,v in tm.items(): z=exr==e; m[z]=np.interp(x[z],gx,v,left=0,right=0)
        return m
    n=np.round((X-T1)/P).astype(int); x=X-T1-n*P; m=model(x); I=np.abs(x)<win; A0=amp(X,Y,W,m,I); 
    # null amplitudes at other phases
    ph0=np.linspace(0,1,61)[:-1]; ph0=ph0[(ph0>1.15*2*win/P/2+win/P)&(ph0<1-1.15*win/P-win/P)]; N=[];NO=[];NE=[]
    for f0 in ph0:
        xs=ph(X,P,T1+f0*P); ms=model(xs); J=np.abs(xs)<win; N.append(amp(X,Y,W,ms,J)); nn=np.round((X-T1-f0*P)/P).astype(int); NO.append(amp(X,Y,W,ms,J&(nn%2==1))); NE.append(amp(X,Y,W,ms,J&(nn%2==0)))
    N=np.array(N); sd=np.nanstd(N); so=np.nanstd(NO); se=np.nanstd(NE); odd=amp(X,Y,W,m,I&(n%2==1)); ev=amp(X,Y,W,m,I&(n%2==0)); xs=ph(X,P,T1+P/2); sec=amp(X,Y,W,model(xs),np.abs(xs)<win)
    r=R.loc[t]; ok={bn:(r.get('A_'+bn,np.nan),r.get('eA_'+bn,np.nan)) for bn in('g','r','i','G')}; ok={k_:v for k_,v in ok.items() if np.isfinite(v[0]) and np.isfinite(v[1]) and v[1]<2}; on=np.sqrt(sum(max(0,v[0]/v[1])**2 for v in ok.values()))
    w=np.array([1/(v[1]**2+(0.10*max(v[0],.1))**2) for v in ok.values()]); xx=np.array([v[0] for v in ok.values()]); mm=(w*xx).sum()/w.sum(); chi=((xx-mm)**2*w).sum()
    o=dict(tic=t,P=P,snr=A0/sd,odd=odd/A0,eodd=so/A0,even=ev/A0,eeven=se/A0,oe_sig=abs(odd-ev)/np.hypot(so,se),sec=100*sec/A0,esec=100*sd/A0,sec_sig=sec/sd,maxnull=np.nanmax(np.abs(N))/A0,onstar=on,nband=len(ok),chicol=chi,Rp=r.k*F.loc[t].rfl*9.731,eRp=r.e_k*F.loc[t].rfl*9.731,b=r.b,eb=r.e_b,k=r.k,graz=r.b+r.k); out.append(o); print({a_:(round(float(v),3) if isinstance(v,(float,np.floating)) else v) for a_,v in o.items()},flush=True)
pd.DataFrame(out).to_csv('work/finaltests.csv',index=False)
