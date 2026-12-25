
"""Odds that a dip is a planet: brute-force simulation of planets and of every look-alike on the graphics card.
Each explanation is simulated tens of millions of times from its prior; the average likelihood times the prior rate is its weight."""
import os, json, pickle, numpy as np, pandas as pd
import gpu_transit_search            # loads the NVIDIA libraries before CuPy
import cupy as cp
import phot
C=phot.C; RJ=9.731                   # Jupiter radii in one solar radius
f4=cp.float32
# main sequence: mass, radius, temperature, absolute G, BP-RP
MT=np.array([[1.33,1.47,6550,3.20,.587],[1.18,1.25,6170,3.97,.694],[1.06,1.10,5930,4.37,.782],[1.00,1.01,5770,4.68,.823],[.98,.977,5660,4.80,.850],[.94,.914,5480,5.15,.913],[.88,.813,5270,5.62,.983],[.82,.783,5100,5.93,1.08],[.78,.755,4830,6.30,1.21],[.73,.713,4600,6.77,1.35],[.70,.701,4440,7.04,1.45],[.69,.669,4300,7.33,1.57],[.64,.630,4100,7.64,1.71],[.59,.608,3930,8.01,1.82],[.57,.588,3850,8.20,1.86],[.50,.501,3660,8.90,2.09],[.44,.446,3560,9.46,2.23],[.37,.361,3430,10.2,2.39],[.23,.274,3210,11.48,2.79],[.162,.196,3060,12.94,3.35],[.102,.137,2810,14.38,3.9],[.08,.103,2400,17.2,4.7]])[::-1]
ms=lambda M,j: np.interp(M,MT[:,0],MT[:,j])
# main-sequence line of nearby Gaia stars: colour, absolute G, 5% and 95% offsets
RC=np.arange(.65,2.201,.05); RM=np.array([3.84,3.99,4.34,4.62,4.91,5.19,5.40,5.61,5.82,5.99,6.16,6.32,6.48,6.60,6.74,6.89,7.01,7.13,7.27,7.39,7.52,7.65,7.78,7.92,8.09,8.23,8.36,8.52,8.64,8.80,8.96,9.04])
R5=np.array([.87,.83,.80,.82,.92,.55,.41,.35,.29,.30,.27,.27,.26,.26,.23,.23,.22,.22,.24,.25,.27,.26,.25,.27,.27,.32,.34,.42,.34,.41,.44,.43]); R95=np.array([.33,.48,.40,.43,.39,.34,.30,.35,.29,.26,.28,.32,.26,.26,.28,.27,.27,.27,.30,.28,.35,.36,.37,.39,.45,.49,.52,.55,.58,.62,.67,.71])
AB=dict(zg=3.3,zr=2.3,zi=1.7,T=1.85,Gg=2.45,Gbp=3.1,Grp=1.85)     # extinction per E(B-V)
bpg=lambda x: np.interp(x,[.5,.8,1.,1.4,1.7,2.,2.4,2.8,3.3,3.9],[.21,.33,.44,.65,.80,1.05,1.40,1.85,2.45,3.1])
def bands(G,x):
    x=np.clip(x,.3,3.9); g=G-(.2199-.6365*x-.1548*x**2+.0064*x**3); r=G-(-.09837+.08592*x+.1907*x**2-.1701*x**3+.02263*x**4); i=G-(-.293+.6404*x-.09609*x**2-.002104*x**3); T=G-.00522555*x**3+.0891337*x**2-.633923*x+.0324473
    BP=G+bpg(x); return dict(zg=g,zr=r,zi=i,T=T,Gg=G,Gbp=BP,Grp=BP-x)
# mass -> radius for the dark body: brown dwarfs, small stars, stars (solar units)
XM=np.array([.0124,.019,.0286,.038,.048,.057,.067,.0715,.08,.085,.09,.10,.11,.13,.15,.17,.20,.25,.30,.40,.50,.60,.70,.78,.88,.94,1.0,1.06,1.18,1.33]); XR=np.array([1.10/RJ,1.05/RJ,.97/RJ,.92/RJ,.88/RJ,.85/RJ,.83/RJ,.90/RJ,.103,.108,.114,.126,.137,.159,.179,.198,.224,.267,.31,.40,.49,.595,.69,.755,.813,.914,1.01,1.10,1.25,1.47])
XT=np.array([.075,.08,.085,.09,.10,.11,.13,.15,.17,.20,.25,.30,.40,.50,.60,.70,.78,.88,1.0,1.18,1.33]); XTm=np.array([15.9,14.9,14.3,13.75,13.05,12.75,12.25,11.85,11.5,11.05,10.45,9.95,9.05,8.05,7.15,6.35,5.75,5.15,4.25,3.55,2.85])   # absolute T magnitude
# ---- transit depth table: share of a limb-darkened star hidden by a dark disc of size k at distance z
NK,NZ=641,513; LDT=(6000,5500,4900,4300,0); LDU=((.30,.26),(.35,.23),(.40,.20),(.45,.16),(.30,.28)); ldcls=lambda T: next(i for i,t in enumerate(LDT) if T>=t)
def table(NR=1500):
    r=(cp.arange(NR,dtype=cp.float64)+.5)/NR; out=[]
    for u1,u2 in LDU:
        mu=cp.sqrt(1-r*r); I=(1-u1*(1-mu)-u2*(1-mu)**2)*r; I/=2*np.pi*I.sum(); t=cp.zeros((NK,NZ))
        for a in range(0,NK,32):
            k=(cp.arange(a,min(a+32,NK))*1.6/(NK-1))[:,None,None]; z=cp.linspace(0,1,NZ)[None,:,None]*(1+k); c=(z*z+r*r-k*k)/cp.maximum(2*z*r,1e-12); ka=cp.arccos(cp.clip(c,-1,1)); ka=cp.where(z+r<=k,np.pi,cp.where(cp.abs(z-r)>=k,0,ka)); t[a:a+32]=(2*ka*I).sum(-1)
        out.append(t)
    return cp.stack(out).astype(f4).ravel()
TAB=table()
PRE="""
#define NK 641
#define NZ 513
__device__ inline float tab(const float* T,int l,float k,float z){ float zz=z/(1.f+k); if(!(zz<1.f)||k<=0.f) return 0.f; float a=k*400.f; int i=(int)a; if(i>NK-2)i=NK-2; float u=a-i; if(u>1.f)u=1.f; float c=zz*512.f; int j=(int)c; if(j>NZ-2)j=NZ-2; float v=c-j; const float* p=T+(l*NK+i)*NZ+j; return (1.f-u)*((1.f-v)*p[0]+v*p[1])+u*((1.f-v)*p[NZ]+v*p[NZ+1]); }
"""
mid=cp.ElementwiseKernel('raw float32 T, int32 l, float32 k, float32 z','float32 y','y=tab(&T[0],l,k,z)','cs_mid',preamble=PRE)
KER=cp.RawKernel(PRE+r"""
extern "C" __global__ void chi(const int N,const int nb,const float* T,const float* x,const float* y,const float* w,const float* ex,const int* ns,const int two,const float P,
 const float* k,const float* b,const float* a,const float* f,const int* l,const float* k2,const float* b2,const float* a2,const float* f2,const int* l2,const float* dt,float* out){
 const int i=blockIdx.x*blockDim.x+threadIdx.x; if(i>=N) return; float S0=0.f,S1=0.f,S2=0.f; const float om=6.28318531f/P;
 for(int j=0;j<nb;j++){ float m=0.f; const int n=ns[j]; for(int s=0;s<n;s++){ const float p=om*(x[j]-dt[i]+((s+.5f)/n-.5f)*ex[j]); const float sp=sinf(p),cp=cosf(p); float A=a[i]*sp,B=b[i]*cp; float v=f[i]*tab(T,l[i],k[i],sqrtf(A*A+B*B)); if(two){ A=a2[i]*sp;B=b2[i]*cp; v=.5f*(v+f2[i]*tab(T,l2[i],k2[i],sqrtf(A*A+B*B))); } m+=v; }
  const float r=y[j]+m/n; S0+=w[j]; S1+=w[j]*r; S2+=w[j]*r*r; }
 out[i]=S2-S1*S1/S0; }""",'chi',options=('-use_fast_math',))
def chi2(D,P,c1,dt,c2=None):
    N=dt.size; o=cp.empty(N,f4); z=c2 or c1; st=2**17
    for s in range(0,N,st):
        n=min(st,N-s); q=[v[s:s+n] for v in c1]; r=[v[s:s+n] for v in z]
        KER(((n+127)//128,),(128,),(np.int32(n),np.int32(D['x'].size),TAB,D['x'],D['y'],D['w'],D['ex'],D['ns'],np.int32(c2 is not None),np.float32(P),*q,*r,dt[s:s+n],o[s:s+n]))
    cp.cuda.Stream.null.synchronize(); return o

# ---- random numbers made on the card (counter hashed with splitmix64), so no extra NVIDIA library is needed
_SM="""
__device__ inline unsigned long long sm(unsigned long long x){ x=(x^(x>>30))*0xBF58476D1CE4E5B9ULL; x=(x^(x>>27))*0x94D049BB133111EBULL; return x^(x>>31); }
"""
_unif=cp.ElementwiseKernel('uint64 key','float32 y','unsigned long long z=sm(key+(unsigned long long)(i+1)*0x9E3779B97F4A7C15ULL); y=(float)(z>>40)*5.9604645e-8f','cs_unif',preamble=_SM)
_norm=cp.ElementwiseKernel('uint64 key','float32 y','unsigned long long z=sm(key+(unsigned long long)(i+1)*0x9E3779B97F4A7C15ULL); float a=((float)(z>>40)+.5f)*5.9604645e-8f, b=(float)(z&0xFFFFFFULL)*5.9604645e-8f; y=sqrtf(-2.f*logf(a))*cosf(6.2831853f*b)','cs_norm',preamble=_SM)
class RS:
    def __init__(s,seed): s.r=np.random.default_rng(seed)
    def _k(s): return np.uint64(s.r.integers(0,2**63))
    def random_sample(s,N,dtype=None): return _unif(s._k(),size=N)
    def standard_normal(s,N,dtype=None): return _norm(s._k(),size=N)
# ---- data of one star
def wavg(v,s): w=1/s**2; return (w*v).sum()/w.sum(),1/np.sqrt(w.sum())
def dipdepth(F,D):
    """mean depth in the middle of the dip, per orbit then averaged (percent); error from the scatter between orbits"""
    if F is None: return np.nan,np.nan,None
    x,y,s,n=F; i=np.abs(x)<.36*D; u,inv=np.unique(n[i],return_inverse=True); w=1/s[i]**2; sw=np.bincount(inv,w); d=-100*np.bincount(inv,w*y[i])/sw; e=100/np.sqrt(sw); m,em=wavg(d,e); c=((d-m)**2/e**2).sum()/max(1,len(d)-1); return m,em*max(1,np.sqrt(c)),(u,d,e*max(1,np.sqrt(c)))
def load(r,LC):
    """folded TESS light curve (binned by exposure length), depth, second eclipse and odd/even difference"""
    D=r.D/24; W=max(1.7*D,.16); W=min(W,.42*r.P); B=[]; pr=[];se=[]
    Ls=[l for l in LC if l['tic']==r.tic and 'err' not in l]; big={}
    # a sector is left out when the star's share of the light is not credible, or when its dip is far too deep or shallow compared with the others
    Ls=[l for l in Ls if .05<l['cf']<1.4 and max(abs(l['dx']),abs(l['dy']))<.8]; q=[]
    for l in Ls: F=phot.fold(l,r.P,r.Tc,D,W); q.append(dipdepth(F,D)[:2] if F is not None else (np.nan,np.nan))
    q=np.array(q); med=np.nanmedian(q[:,0]); bad=np.abs(q[:,0]-med)>4*np.hypot(q[:,1],.10*med); drop=[l['sec'] for l,b in zip(Ls,bad) if b]; Ls=[l for l,b in zip(Ls,bad) if not b]
    for l in Ls:
        F=phot.fold(l,r.P,r.Tc,D,W)
        if F is None: continue
        off=int(round((np.median(l['t'])-r.Tc)/r.P))*0; pr.append(F); big.setdefault(int(round(l['cad']*864)),[]).append((F,l['cad']))
        G=phot.fold(l,r.P,r.Tc+.5*r.P,D,W); se.append(G) if G is not None else None
    X=[];Y=[];E=[];ex=[];ns=[]; T=[]
    for c,q in big.items():
        x,y,s,n=(np.concatenate([a[0][j] for a in q]) for j in range(4)); cad=np.median([a[1] for a in q]); bw=max(cad/3,.004); i=np.floor(x/bw).astype(int); u,inv=np.unique(i,return_inverse=True); w=1/s**2; m0=np.bincount(inv,w*y)/np.bincount(inv,w); g=np.abs(y-m0[inv])<5*s; w=w*g; sw=np.bincount(inv,w)
        ok=sw>0; X.append((np.bincount(inv,w*x)/np.maximum(sw,1e-9))[ok]); Y.append((np.bincount(inv,w*y)/np.maximum(sw,1e-9))[ok]); E.append(1/np.sqrt(sw[ok])); ex.append(np.full(ok.sum(),max(cad,bw))); ns.append(np.full(ok.sum(),9 if cad>.015 else 5 if cad>.005 else 3))
    X,Y,E,ex,ns=map(np.concatenate,(X,Y,E,ex,ns)); cat=lambda L: tuple(np.concatenate([a[j] for a in L]) for j in range(4)) if L else None
    d,ed,(n,dd,ee)=dipdepth(cat(pr),D); s,es,_=dipdepth(cat(se),D); o=n%2!=0; od=wavg(dd[o],ee[o]) if o.any() else (np.nan,9.); ev=wavg(dd[~o],ee[~o]) if (~o).any() else (np.nan,9.)
    cf=np.median([l['cf'] for l in Ls])
    return dict(X=X,Y=Y,E=E,EX=ex,NS=ns,depth=d,edepth=ed,sec=s,esec=max(es,.02) if np.isfinite(es) else 9.,oe=od[0]-ev[0] if np.isfinite(od[0]-ev[0]) else 0.,eoe=np.hypot(od[1],ev[1]) if np.isfinite(od[0]-ev[0]) else 9.,cf=cf,nsec=len(pr),ndip=len(n),drop=str(drop))
def gpu(D,scale=1.):
    D=dict(D); D.update(x=cp.asarray(D['X'],f4),y=cp.asarray(D['Y'],f4),w=cp.asarray(1/(D['E']**2*scale),f4),ex=cp.asarray(D['EX'],f4),ns=cp.asarray(D['NS'],cp.int32)); return D
NG=160
def side(r,N):
    """what a hidden star of every mass would do to the star's brightness and to the depth in each colour"""
    me=N[(N.tic==r.tic)&(N.source_id==r.gaia)].iloc[0]; mu=-5*np.log10(me.parallax/100); tot=bands(me.g,me.bp_rp); G=np.linspace(.08,max(1.02*r.M,.2),NG); q={}
    b=bands(ms(G,3),ms(G,4)); fr={k:10**(-.4*(b[k]+mu+AB[k]*r.E-tot[k])) for k in AB}; q['G']=G; q['fT']=np.minimum(fr['T'],.98)
    ob=[(k,getattr(r,v),getattr(r,e)) for k,v,e in (('zg','zg','ezg'),('zr','zr','ezr'),('zi','zi','ezi'),('Gg','G','eG')) if np.isfinite(getattr(r,v))]; q['col']=ob; q['ratio']={k:fr[k]/fr['T'] for k in AB}; q['ratioA']={k:np.maximum(1-fr[k],1e-3)/np.maximum(1-fr['T'],1e-3) for k in AB}
    # light left for the visible star after taking out B (rows) and C (columns; first column: C is dark)
    def lum(E):
        bb=bands(ms(G,3),ms(G,4)); f=lambda k,m: 10**(-.4*(bb[k]+mu+AB[k]*E-m)); o={}
        for k,m in (('Gg',me.g),('Gbp',me.bp),('Grp',me.rp)): h=f(k,m); a=1-h; o[k]=np.c_[np.r_[1.,a],np.r_[1.,a][:,None]-h[None,:]]
        with np.errstate(all='ignore'):
            GA=me.g-2.5*np.log10(o['Gg']); cA=(me.bp-me.rp)-2.5*np.log10(o['Gbp']/o['Grp'])-1.25*E; d=GA-mu-2.45*E-np.where(cA<.65,3.84-4.6*(.65-cA),np.interp(cA,RC,RM)); s=np.where(d>0,np.interp(cA,RC,R95),np.interp(cA,RC,R5))/1.645; L=np.exp(-.5*(d/np.maximum(s,CFG['lum']))**2); L[~np.isfinite(L)|(cA<.45)|(cA>2.4)]=0
        return L,d[0,0]
    Es=r.E*np.array([.5,.65,.8,.95,1.1]) if r.E>.03 else [r.E]; A=[lum(e) for e in Es]; q['L']=np.mean([a[0] for a in A],0); q['dMS']=lum(r.E)[1]; q['mu']=mu; q['MTtot']=tot['T']-mu-1.85*r.E; q['tot']=tot
    p=N[(N.tic==r.tic)&(N.sep>2)&N.bp_rp.notna()]; pt=np.array([bands(a.g,a.bp_rp)['T'] for a in p.itertuples()]); k=pt<tot['T']+5.5; q['pool']=(pt[k]-tot['T'],p.bp_rp.values[k],len(p)); return q
def colchi(q,sq,R):
    """R: band -> depth relative to TESS (array); returns chi2 with a free common scale within sq"""
    if not q['col']: return 0.
    a=b=c=0.; 
    for k,v,e in q['col']: e2=e*e+CFG['col']**2; a=a+v*R[k]/e2; b=b+R[k]**2/e2; c=c+v*v/e2
    s=(a+1/sq**2)/(b+1/sq**2); return c-2*s*a+s*s*b+(s-1)**2/sq**2
def cover(rc,rb,d):
    """share of the disc rc hidden by the disc rb at distance d"""
    rc,rb,d=(v.astype(cp.float64) for v in (rc,rb,cp.maximum(d,1e-6))); a=cp.arccos(cp.clip((d*d+rc*rc-rb*rb)/(2*d*rc),-1,1)); b=cp.arccos(cp.clip((d*d+rb*rb-rc*rc)/(2*d*rb),-1,1)); A=rc*rc*(a-cp.sin(2*a)/2)+rb*rb*(b-cp.sin(2*b)/2); A=cp.where(d>=rc+rb,0,cp.where(d<=cp.abs(rb-rc),np.pi*cp.minimum(rc,rb)**2,A)); return (A/(np.pi*rc*rc)).astype(f4)
CFG=dict(planet=1.,bd=1.,binary=1.,comp=.35,triple=2.5,mass=1.,col=.04,lum=.15,noise=1.)      # baseline
BASE=dict(CFG); CAUTIOUS=dict(planet=.5,bd=1.,binary=1.5,comp=.45,triple=4.,mass=1.5,col=.08,lum=.25,noise=1.5)
# ---- prior rates per star and per factor of ten in period
def rates(P):
    pl=.5*.0025*P**.37*(1-np.exp(-(P/1.7)**4.1)); return dict(planet=pl*CFG['planet'],bd=pl/10*CFG['bd'],binary=.012*CFG['binary'],comp=CFG['comp'],triple=CFG['triple'])
NAMES=['planet','planet, unseen companion star','brown dwarf','brown dwarf, unseen companion','small star','small star, unseen companion','hidden pair','hidden pair, twice the period','two similar stars, twice the period','planet of a hidden star','background pair']
GROUP=dict(planet=[0,1],hidden_planet=[9],brown_dwarf=[2,3],small_star=[4,5],hidden_pair=[6,7],twin=[8],background=[10])
def run(r,D,q,nb=4,N=2**22,seed=1,scale=None,keep=None,only=None):
    """weight of every explanation for star r with data D"""
    from types import SimpleNamespace as NS_
    r0_=r; g_=(lambda k: r[k]) if hasattr(r,'index') else (lambda k: getattr(r,k)); r=NS_(**{k:(float(g_(k)) if k not in('n','tic','gaia') else int(g_(k))) for k in phot.COL}); D={k:(float(v) if np.isscalar(v) and not isinstance(v,str) else v) for k,v in D.items()}; r.eMc=r.eMc*(CFG['mass'] if hasattr(r0_,'index') else 1.)
    rs=RS(seed); U=lambda a=0.,b=1.: (a+(b-a)*rs.random_sample(N,dtype=f4)).astype(f4); Z=lambda s=1.,m=0.: (m+s*rs.standard_normal(N,dtype=f4)).astype(f4); I=lambda x,X,Y: cp.interp(x,cp.asarray(X,f4),cp.asarray(Y,f4)).astype(f4)
    if scale is None:
        scale=1.; w,b=run(r,gpu(D),q,1,N,seed,1.,only=[0]); scale=max(1.,b[0]/(D['X'].size-5))*CFG['noise']
    G=gpu(D,scale); P=r.P; sq=float(np.hypot(.03,.02+.08*(1-D['cf']))); RA=rates(P); dobs=D['depth']/100; Dd=r.D/24; g=cp.asarray(q['G'],f4); LL=cp.asarray(q['L'],f4); a0=4.2083*P**(2/3)
    gi=lambda m: cp.clip(cp.rint((m-g[0])/(g[1]-g[0])).astype(cp.int32),0,NG-1); fT=lambda m: I(m,q['G'],q['fT']); lsec=lambda p: -.5*((D['sec']-p)/D['esec'])**2
    cB=I_=None; colB=colchi(q,sq,q['ratio']); colA=colchi(q,sq,q['ratioA']); one=float(colchi(q,sq,{k:1. for k in AB})); colB=cp.asarray(colB*np.ones(NG),f4); colA=cp.asarray(colA*np.ones(NG),f4)
    tclsB=np.array([ldcls(t) for t in ms(q['G'],2)]); tclsB=cp.asarray(tclsB,cp.int32); lA=ldcls(r.Teff)
    W=np.zeros((nb,11)); BEST=np.full(11,1e9); KEEP=[]
    def score(j,it,prior,geo,extra,P_,c1,dt,c2=None,info=None):
        """prior: number; geo: array of weights; extra: array of log likelihoods other than the light curve"""
        c1,c2=([v if v.dtype.kind=='i' else v.astype(f4,copy=False) for v in c] if c is not None else None for c in (c1,c2)); geo=geo.astype(f4,copy=False); extra=extra.astype(f4,copy=False)
        m=c1[3]*mid(TAB,c1[4],c1[0],c1[1])
        if c2 is not None: m=.5*(m+c2[3]*mid(TAB,c2[4],c2[0],c2[1]))
        t14=P_/np.pi*cp.arcsin(cp.clip(cp.sqrt(cp.maximum((1+c1[0])**2-c1[1]**2,0))/c1[2],0,1)); ok=(m>.55*dobs)&(m<2.2*dobs)&(t14>.55*Dd)&(t14<1.9*Dd)&(geo>0)&cp.isfinite(extra); i=cp.flatnonzero(ok)
        if i.size==0: return
        s=lambda c: [v[i] for v in c] if c is not None else None; x=chi2(G,P_,s(c1),dt[i],s(c2)); l=-.5*x+extra[i]; W[it,j]=float((geo[i].astype(cp.float64)*cp.exp(l.astype(cp.float64)+LREF)).sum())/N*prior; k=int(l.argmax()); v=float(-2*l[k])
        if v<BEST[j]: BEST[j]=v
        if keep is not None and j in keep:
            p=geo[i].astype(cp.float64)*cp.exp(l.astype(cp.float64)+LREF); p/=p.sum(); jj=cp.searchsorted(cp.cumsum(p),rs.random_sample(400)).clip(0,i.size-1); KEEP.append((j,W[it,j],{a:cp.asnumpy(b[i][jj]) for a,b in (info or {}).items()}))
    LREF=0.
    if scale is not None: LREF=.5*(D['X'].size-5)      # keeps the numbers in range
    full=lambda v: cp.full(N,v,f4); ll=lambda v: cp.log(cp.maximum(v,1e-30)); L0=float(q['L'][0,0]); none=[j for j in range(11)] if only is None else only
    for it in range(nb):
        dt=Z(.0007); Dl=1+sq*Z(); Dl=cp.maximum(Dl,.3); M1=cp.maximum(r.M*(1+.07*Z()),.1); R1=cp.maximum(r.R+max(r.eR,.04*r.R)*Z(),.2)
        MB=r.M*U(.09,1.); tw=U()<.1; MB=cp.where(tw,r.M*U(.95,1.),MB); MB=cp.maximum(MB,.08); iB=gi(MB); fB=cp.minimum(fT(MB),.97); LB=LL[iB+1,0]
        for comp in (0,1):
            pc=RA['comp'] if comp else 1-RA['comp']; dil=(1-fB) if comp else full(1.); RA1=R1*cp.sqrt(dil); lum=cp.where(fB<.5,ll(LB),-1e6) if comp else full(np.log(max(L0,1e-30))); co=-.5*colA[iB] if comp else full(-.5*one)
            if comp in none or comp==0 and 0 in none:                      # planet on the star we see
                Rp=1.25+.27*Z(); k=cp.abs(Rp)/RJ/RA1; a=a0*M1**(1/3)/RA1; b=U()*(1+k); geo=cp.where((Rp>.5)&(Rp<2.3),(1+k)/a,0); score(0+comp,it,RA['planet']*pc,geo,lum+co+lsec(.01)-.5*((1.5-r.Mc)/r.eMc)**2,P,[k,b,a,Dl*dil,cp.full(N,lA,cp.int32)],dt,None,dict(Rp=Rp,b=b,k=k,MB=MB*comp))
            if 2+comp in none:                                              # brown dwarf
                m=U(13.,78.); Rc=I(m/1047.6,XM,XR)*cp.where(U()<.1,1+.45*U(),1+.05*cp.abs(Z())+.05*Z()); k=Rc/RA1; a=a0*(M1+m/1047.6)**(1/3)/RA1; b=U()*(1+k); score(2+comp,it,RA['bd']*pc,(1+k)/a,lum+co+lsec(.01)-.5*((m-r.Mc)/r.eMc)**2,P,[k,b,a,Dl*dil,cp.full(N,lA,cp.int32)],dt,None,dict(m=m,b=b))
            if 4+comp in none:                                              # star around the star we see
                q0=.08/r.M; mc=r.M*U(q0,1.); Rc=I(mc,XM,XR)*(1+.03*cp.abs(Z())+.04*Z()); iC=gi(mc); fC=cp.minimum(10**(-.4*(I(mc,XT,XTm)-q['MTtot'])),.95); da=cp.maximum(dil-fC,.02); RA2=R1*cp.sqrt(da); k=Rc/RA2; a=a0*(M1+mc)**(1/3)/RA2; b=U()*(1+k); lu=ll(LL[(iB+1) if comp else cp.zeros(N,cp.int32),iC+1]) ; lu=cp.where(mc<.3,lum,lu); ps=100*fC*cover(Rc,RA2,b*RA2); score(4+comp,it,RA['binary']/.9*(1-q0)*pc,(1+k)/a,lu+co+lsec(ps)-.5*((mc*1047.6-r.Mc)/r.eMc)**2,P,[k,b,a,Dl*da,cp.full(N,lA,cp.int32)],dt,None,dict(mc=mc,b=b))
        RB=I(MB,MT[:,0],MT[:,1])*(1+.04*Z()); cls=tclsB[iB]; lu=cp.where(fB<.5,ll(LB),-1e6); lh=lambda m: -.5*((m*1047.6*cp.clip((fB-.4)/.3,0,1)-r.Mc)/r.eMc)**2+.5*((1.5-r.Mc)/r.eMc)**2; m0=-.5*((1.5-r.Mc)/r.eMc)**2
        if 6 in none:                                                       # hidden pair, eclipses at the period seen
            q0=.08/MB; mc=MB*(q0+(1-q0)*U()); Rc=I(mc,XM,XR)*(1+.04*Z()); fC=cp.minimum(10**(-.4*(I(mc,XT,XTm)-q['MTtot'])),.95); k=Rc/RB; a=a0*(MB+mc)**(1/3)/RB; b=U()*(1+k); l2=cp.where(mc<.3,lu,ll(LL[iB+1,gi(mc)+1])); ps=100*fC*cover(Rc,RB,b*RB); score(6,it,RA['comp']*RA['triple']*RA['binary']/.9,cp.maximum(1-q0,0)*(1+k)/a,l2+cp.where(fB<.5,0,-1e6)-.5*colB[iB]+lsec(ps)+lh(mc)+m0,P,[k,b,a,Dl*fB,cls],dt,None,dict(MB=MB,mc=mc,b=b,k=k,fB=fB,fC=fC))
        def pair2(M_a,R_a,f_a,cl,pt=.31):
            t=U()<pt; qq=cp.where(t,U(.95,1.),U(.8,1.)); mc=M_a*qq; return mc
        if 7 in none:                                                       # hidden pair of similar stars at twice the period
            mc=cp.maximum(pair2(MB,RB,fB,cls),.08); Rc=I(mc,MT[:,0],MT[:,1])*(1+.04*Z()); fC=cp.minimum(fT(mc),.97); k=Rc/RB; a=a0*2**(2/3)*(MB+mc)**(1/3)/RB; b=U()*(1+k); f1=Dl*fB; f2=Dl*fC; b2=b*RB/Rc; k2=1/k; aa=a*RB/Rc; d1=f1*mid(TAB,cls,k.astype(f4),b.astype(f4)); d2=f2*mid(TAB,cls,k2.astype(f4),b2.astype(f4)); oe=100*(d1-d2); loe=cp.logaddexp(-.5*((oe-D['oe'])/D['eoe'])**2,-.5*((oe+D['oe'])/D['eoe'])**2)-np.log(2.)
            score(7,it,RA['comp']*RA['triple']*RA['binary']*.322*1.2,(1+k)/a,ll(LL[iB+1,gi(mc)+1])+cp.where(fB<.5,0,-1e6)-.5*colB[iB]+loe+lsec(0.)+m0,2*P,[k,b,a,f1,cls],dt,[k2,b2,aa,f2,cls],dict(MB=MB,mc=mc,b=b,fB=fB,fC=fC))
        if 8 in none:                                                       # the star itself is two similar stars at twice the period
            mc=pair2(full(r.M),R1,None,None); fC=cp.minimum(fT(mc),.6); da=1-fC; RA2=R1*cp.sqrt(da); Rc=I(mc,MT[:,0],MT[:,1])*(1+.04*Z()); k=Rc/RA2; a=a0*2**(2/3)*(M1+mc)**(1/3)/RA2; b=U()*(1+k); f1=Dl*da; f2=Dl*fC; b2=b*RA2/Rc; k2=1/k; aa=a*RA2/Rc; lc=cp.full(N,lA,cp.int32); d1=f1*mid(TAB,lc,k.astype(f4),b.astype(f4)); d2=f2*mid(TAB,lc,k2.astype(f4),b2.astype(f4)); oe=100*(d1-d2); loe=cp.logaddexp(-.5*((oe-D['oe'])/D['eoe'])**2,-.5*((oe+D['oe'])/D['eoe'])**2)-np.log(2.)
            score(8,it,RA['binary']*.322*1.2,(1+k)/a,ll(LL[0,gi(mc)+1])-.5*one+loe+lsec(0.)+min(r.twin,0.)-.5*((1.5-r.Mc)/r.eMc)**2,2*P,[k,b,a,f1,lc],dt,[k2,b2,aa,f2,lc],dict(mc=mc,b=b))
        if 9 in none:                                                       # planet around the hidden star
            Rp=1.25+.27*Z(); k=cp.abs(Rp)/RJ/RB; a=a0*MB**(1/3)/RB; b=U()*(1+k); ga=cp.clip((MB-.3)/.4,.1,1); score(9,it,RA['comp']*RA['planet'],cp.where((Rp>.5)&(Rp<2.3),ga*(1+k)/a,0),lu-.5*colB[iB]+lsec(.01)+m0,P,[k,b,a,Dl*fB,cls],dt,None,dict(Rp=Rp,MB=MB,b=b))
        dT,xb,n180=q['pool']
        if 10 in none and len(dT):                                          # unrelated pair behind or in front, inside 0.8 arcsec
            j=(U()*len(dT)).astype(cp.int32).clip(0,len(dT)-1); mb=np.interp(np.clip(xb-1.25*r.E*.8,.5,3.9),MT[:,4][::-1],MT[:,0][::-1]); Mb=cp.asarray(mb,f4)[j]; Rb=I(Mb,MT[:,0],MT[:,1]); rr=10**(-.4*dT); fb=cp.asarray(rr/(1+rr),f4)[j]; tb=q['tot']; cc=[]
            for x in xb: bb=bands(0.,x); cc.append(float(colchi(q,sq,{k:10**(-.4*((bb[k]-bb['T'])-(tb[k]-tb['T']))) for k in AB})))
            q0=.08/Mb; mc=Mb*(q0+(1-q0)*U()); Rc=I(mc,XM,XR); k=Rc/Rb; a=a0*(Mb+mc)**(1/3)/Rb; b=U()*(1+k); lb=I(mc,XT,XTm)-I(Mb,XT,XTm); ps=100*fb*10**(-.4*lb)*cover(Rc,Rb,b*Rb)
            score(10,it,len(dT)/180**2*.8**2*RA['binary']/.9,cp.maximum(1-q0,0)*(1+k)/a,np.log(max(L0,1e-30))-.5*cp.asarray(cc,f4)[j]+lsec(ps)+m0,P,[k,b,a,Dl*fb,cp.asarray([ldcls(np.interp(m,MT[:,0],MT[:,2])) for m in mb],cp.int32)[j]],dt)
    if only is not None and scale==1.: return W.mean(0),BEST[only]
    return dict(W=W.mean(0),eW=W.std(0)/np.sqrt(max(1,nb-1)),best=BEST,scale=scale,keep=KEEP)
def groups(W):
    s=W.sum(); return {k:W[v].sum()/s for k,v in GROUP.items()}
