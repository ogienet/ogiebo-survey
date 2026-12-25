
"""Fake systems with a known answer (does the odds program get them right?), and a blind search of each candidate's light curve."""
import numpy as np, pandas as pd, odds, phot, gpu_transit_search as g
from scipy.stats import chi2 as ch2
from scipy.ndimage import median_filter
cp=odds.cp; TABN=cp.asnumpy(odds.TAB).reshape(5,odds.NK,odds.NZ); RJ=odds.RJ
def tab(l,k,z):
    zz=np.asarray(z)/(1+k); a=min(k*400,odds.NK-1.001); i=int(a); u=a-i; c=np.minimum(zz*512,511.999); j=c.astype(int); v=c-j; p=TABN[l]; o=(1-u)*((1-v)*p[i,j]+v*p[i,j+1])+u*((1-v)*p[i+1,j]+v*p[i+1,j+1]); return np.where(zz<1,o,0)
def curve(D,P,k,b,a,f,l):
    m=np.zeros(D['X'].size)
    for n in np.unique(D['NS']):
        q=D['NS']==n; o=(np.arange(n)+.5)/n-.5; p=2*np.pi*(D['X'][q][:,None]+o*D['EX'][q][:,None])/P; m[q]=f*tab(l,k,np.sqrt((a*np.sin(p))**2+(b*np.cos(p))**2)).mean(1)
    return m
def fake(kind,r,D,N,scale,rng):
    """one invented system seen with this star's real noise; returns (star row, data, side table, truth) or None if it would not have looked like a candidate"""
    P=r['P']; a0=4.2083*P**(2/3); M=r['M']; me=N[(N.tic==r['tic'])&(N.source_id==r['gaia'])].iloc[0]; E=r['E']; mu=-5*np.log10(me.parallax/100); r=r.copy(); cover=lambda rc,rb,d: float(odds.cover(cp.asarray([rc],'f4'),cp.asarray([rb],'f4'),cp.asarray([d],'f4'))[0])
    q0=odds.side(r,N); NN=N
    for c_ in range(6000):
        if kind=='planet':
            Rp=rng.normal(1.25,.27); R1=r['R']; k=Rp/RJ/R1; a=a0*M**(1/3)/R1; b=rng.uniform(0,1+k); f=1.; l=odds.ldcls(r['Teff']); mc=1.5/1047.6; ps=.01; meff=1.5; rat={x:1. for x in odds.AB}; truth=dict(Rp=Rp)
            if not .6<Rp<2.2 or rng.uniform()>(1+k)/a/.6: continue
        elif kind in('small star','brown dwarf'):
            m=rng.uniform(80,180) if kind=='small star' else rng.uniform(13,78); mc=m/1047.6; Rc=np.interp(mc,odds.XM,odds.XR)*(1+.04*rng.normal()); R1=r['R']; k=Rc/R1; a=a0*(M+mc)**(1/3)/R1; b=rng.uniform(0,1+k); f=1.; l=odds.ldcls(r['Teff']); fC=10**(-.4*(np.interp(mc,odds.XT,odds.XTm)-q0['MTtot'])) if kind=='small star' else 0.; meff=m; rat={x:1. for x in odds.AB}; truth=dict(m=m)
            if rng.uniform()>(1+k)/a/.6: continue
            ps=100*fC*cover(Rc,R1,b*R1)
        else:                                               # hidden pair: an ordinary star, plus a fainter star that is eclipsed by a smaller one
            MB=max(.1,M*rng.uniform(.15,1.)); mc=rng.uniform(.08,MB) if MB>.081 else .08; RB=np.interp(MB,odds.MT[:,0],odds.MT[:,1])*(1+.04*rng.normal()); Rc=np.interp(mc,odds.XM,odds.XR)*(1+.04*rng.normal()); k=min(Rc/RB,1.5); a=a0*(MB+mc)**(1/3)/RB; b=rng.uniform(0,1+k)
            if rng.uniform()>(1+k)/a/.9: continue
            # total light: star A on the main-sequence line (with its natural scatter) plus B plus C
            cA=np.interp(M,odds.MT[:,0],odds.MT[:,4]); GA=np.interp(cA,odds.RC,odds.RM) if cA>.65 else 3.84-4.6*(.65-cA); z=rng.normal(); GA+=z*(np.interp(cA,odds.RC,odds.R95) if z>0 else np.interp(cA,odds.RC,odds.R5))/1.645
            sb=[odds.bands(GA,cA)]+[odds.bands(odds.ms(x,3),odds.ms(x,4)) for x in (MB,mc)]; F={x:[10**(-.4*(s[x]+odds.AB[x]*E)) for s in sb] for x in odds.AB}; tot={x:sum(v) for x,v in F.items()}; fr={x:F[x][1]/tot[x] for x in F}; f=fr['T']; fC=F['T'][2]/tot['T']
            if f>=.5: continue
            l=odds.ldcls(odds.ms(MB,2)); ps=100*fC*cover(Rc,RB,b*RB); meff=mc*1047.6*np.clip((f-.4)/.3,0,1); rat={x:fr[x]/f for x in F}; truth=dict(MB=MB,mc=mc,f=f)
        c=float(f*tab(l,k,np.array([b]))[0]); t14=P/np.pi*np.arcsin(min(1,np.sqrt(max(0,(1+k)**2-b*b))/a))
        if not .006<c<.045 or t14<.045: continue
        if kind=='hidden pair':
            NN=N[(N.tic==r['tic'])].copy(); i=NN.index[NN.source_id==r['gaia']][0]; mm={x:-2.5*np.log10(tot[x])+mu for x in ('Gg','Gbp','Grp')}; NN.loc[i,['g','bp','rp','bp_rp']]=[mm['Gg'],mm['Gbp'],mm['Grp'],mm['Gbp']-mm['Grp']]; r['R']=np.interp(M,odds.MT[:,0],odds.MT[:,1])*np.sqrt(1/(1-f)); r['eR']=.05*r['R']
        Rapp=np.sqrt(c)*r['R']*RJ
        if Rapp>2. or Rapp<.75: continue
        D2=dict(D); e=D['E']*np.sqrt(scale); D2['Y']=-curve(D,P,k,b,a,f,l)*(1+.03*rng.normal())+rng.normal(size=e.size)*e; D2['depth']=100*c*.97+rng.normal()*D['edepth']; D2['sec']=ps+rng.normal()*D['esec']; D2['oe']=rng.normal()*D['eoe']; r['D']=24*t14; r['Mc']=meff+rng.normal()*r['eMc']; r['twin']=min(r['twin'],0)
        n=0; x2=0
        for v,ev,x in (('zg','ezg','zg'),('zr','ezr','zr'),('zi','ezi','zi'),('G','eG','Gg')):
            if np.isfinite(r[v]): r[v]=rat[x]+rng.normal()*r[ev]; n+=1; x2+=((r[v]-1)/np.hypot(r[ev],.04))**2
        ok=(n==0 or x2<ch2.ppf(.99,n)) and abs(D2['sec'])<3.5*D['esec'] and r['Mc']<3*r['eMc']    # the paper's limits on colour, second eclipse and mass
        q=odds.side(r,NN); return r,D2,q,dict(truth,b=b,k=k,passes=bool(ok),depth=100*c,t14=24*t14,draws=c_+1)
    return None
def flat(LC,tic,binm=20):
    """all sectors joined, slow changes removed with a one-day running median; knows nothing of the period"""
    T=[];Y=[];S=[]
    for L in LC:
        if L['tic']!=tic or 'err' in L: continue
        t,y=phot.cleaned(L); y=1+(y-1)/L['cf']; per=1440/binm; i=np.floor(t*per).astype(int); u,inv=np.unique(i,return_inverse=True); n=np.bincount(inv); tb=np.bincount(inv,t)/n; yb=np.bincount(inv,y)/n; step=np.median(np.diff(tb)); w=int(round(1/step))|1; seg=np.r_[0,np.where(np.diff(tb)>.3)[0]+1,tb.size]; o=np.full(tb.size,np.nan); cut=int(round(.15/step))
        for a,c in zip(seg[:-1],seg[1:]):
            if c-a<w+2*cut: continue
            v=yb[a:c]/median_filter(yb[a:c],size=w,mode='nearest'); v[:cut]=np.nan; v[-cut:]=np.nan; o[a:c]=v
        k=np.isfinite(o); 
        if k.sum()<150: continue
        v=o[k]-1; s=1.4826*np.median(np.abs(v-np.median(v))); q=(v<3.5*s)&(v>-.12-5*s); T.append(tb[k][q]); Y.append(v[q]); S.append(np.full(q.sum(),s))
    t,y,s=map(np.concatenate,(T,Y,S)); o=np.argsort(t); return t[o],y[o],s[o]

def shape(r,D,scale,n=2**20,seed=3):
    """the paper's shape test: how much better does the dip fit when the star's density is left free? (chi-square with the density held, and free)"""
    G=odds.gpu({k:(float(v) if np.isscalar(v) and not isinstance(v,str) else v) for k,v in D.items()},float(scale)); rs=odds.RS(seed); U=lambda a,b: (a+(b-a)*rs.random_sample(n)).astype('f4'); P=float(r['P']); d=float(D['depth'])/100; l=cp.full(n,odds.ldcls(float(r['Teff'])),'i4'); a0=float(4.2083*P**(2/3)*r['M']**(1/3)/r['R']); out=[]
    for free in (0,1):
        k=U(.75,1.9)*np.float32(np.sqrt(d)); b=U(0.,1.25); a=np.float32(a0)*cp.exp(U(-1.05,.6) if free else np.float32(.05)*rs.standard_normal(n)); f=(1+np.float32(.05)*rs.standard_normal(n)).astype('f4'); dt=(np.float32(.001)*rs.standard_normal(n)).astype('f4'); m=f*odds.mid(odds.TAB,l,k,b); i=cp.flatnonzero((m>.6*d)&(m<1.9*d)&(b<a)&(b<1+k)); out.append(float(odds.chi2(G,P,[v[i].astype(v.dtype) for v in (k,b,a.astype('f4'),f,l)],dt[i]).min()))
    return out
