# hierarchical / hidden-companion test. The eclipsed star is B (main sequence, mass MB) at the same distance, hidden in the light of the star Gaia sees.
# fits my own folded TESS curve with the density of B and its share of the light fixed; then adds the depth predicted in every colour.
import sys, json; sys.path.insert(0,'/home/claude/skeptic3/code16'); from lc import *
from scipy.optimize import least_squares
# M, R, Teff, M_G, BP-RP  main sequence (Pecaut & Mamajek type sequence)
MT=np.array([[1.33,1.47,6550,3.20,.587],[1.18,1.25,6170,3.97,.694],[1.06,1.10,5930,4.37,.782],[1.00,1.01,5770,4.68,.823],[.98,.977,5660,4.80,.850],[.94,.914,5480,5.15,.913],[.88,.813,5270,5.62,.983],[.82,.783,5100,5.93,1.08],[.78,.755,4830,6.30,1.21],[.73,.713,4600,6.77,1.35],[.70,.701,4440,7.04,1.45],[.69,.669,4300,7.33,1.57],[.64,.630,4100,7.64,1.71],[.59,.608,3930,8.01,1.82],[.57,.588,3850,8.20,1.86],[.50,.501,3660,8.90,2.09],[.44,.446,3560,9.46,2.23],[.37,.361,3430,10.2,2.39],[.23,.274,3210,11.48,2.79],[.162,.196,3060,12.94,3.35],[.102,.137,2810,14.38,3.9]])[::-1]
def ms(M): return [np.interp(M,MT[:,0],MT[:,j]) for j in (1,2,3,4)]
def bands(G,x):
    """apparent magnitudes in every band from G and BP-RP (Gaia DR3 relations, Stassun T)"""
    g=G-(.2199-.6365*x-.1548*x**2+.0064*x**3); r=G-(-.09837+.08592*x+.1907*x**2-.1701*x**3+.02263*x**4); i=G-(-.293+.6404*x-.09609*x**2-.002104*x**3); T=G-.00522555*x**3+.0891337*x**2-.633923*x+.0324473
    d=lambda x: np.interp(x,[.5,.8,1.,1.4,1.7,2.,2.4,2.8,3.3,3.9],[.21,.33,.44,.65,.80,1.05,1.40,1.85,2.45,3.1]) # BP-G
    BP=G+d(x); RP=BP-x; return dict(zg=g,zr=r,zi=i,T=T,Gg=G,Gbp=BP,Grp=RP)
from cfg16 import EBV,NOM,GR,AP,TG
AB=dict(zg=3.3,zr=2.3,zi=1.7,T=1.85,Gg=2.45,Gbp=3.1,Grp=1.85)
COL=pd.read_csv(O+'color.csv')
SHARE=pd.read_csv(O+'share.csv').set_index('tic')
def RI(tic): return 0 if SHARE.loc[tic].c15<.8 or SHARE.loc[tic]['T']>14.65 else 1
def folded(tic):
    P,T0,D=EP[tic]; Dd=D/24; S=load(tic,ri=RI(tic)); W=max(1.7*Dd,.16); out={}
    for s in S:
        n=np.round((s['t']-T0)/P); x=s['t']-T0-n*P; k=np.abs(x)<W; cl=int(round(s['cad']*86400/100)*100)
        for u in np.unique(n[k]):
            j=k&(n==u); a=x[j]; b=s['y'][j]; o=np.abs(a)>.58*Dd
            if (a[o]<0).sum()<2 or (a[o]>0).sum()<2: continue
            c=np.polyfit(a[o],b[o],1 if o.sum()>=6 else 0); out.setdefault(cl,[]).append(np.c_[a,b-np.polyval(c,a),np.full(len(a),s['sig'])])
    F=[]
    for cl,l in out.items():
        q=np.vstack(l); bw=max(cl/86400/3,.004); i=np.floor(q[:,0]/bw).astype(int); u,inv=np.unique(i,return_inverse=True); w=1/q[:,2]**2; med=np.bincount(inv,w*q[:,1])/np.bincount(inv,w); good=np.abs(q[:,1]-med[inv])<4.5*q[:,2]; w=w*good; sw=np.bincount(inv,w); F.append((np.bincount(inv,w*q[:,0])/sw,np.bincount(inv,w*q[:,1])/sw,1/np.sqrt(sw),cl/86400*.99))
    return F
def lcm(x,P,k,b,ar,ex,u=(.4,.2)):
    p=batman.TransitParams(); p.t0=0;p.per=P;p.rp=k;p.a=ar;p.inc=np.degrees(np.arccos(np.clip(b/ar,0,1)));p.ecc=0;p.w=90;p.u=list(u);p.limb_dark='quadratic'; return 1-batman.TransitModel(p,x,supersample_factor=7 if ex>.01 else 5,exp_time=ex).light_curve(p)
def fit(F,P,arf,dil,kind,starts,sl=.05,free_dil=False):
    """arf(k)->a/R of the eclipsed star; dil = share of the TESS light that belongs to the eclipsed star (pair)"""
    def res(p):
        k,b,la,t0=p[:4]; ar=arf(k)*np.exp(la); o=[]; dl=p[4] if free_dil else dil
        for x,y,e,ex in F:
            m=dl*(lcm(x-t0,P,k,b,ar,ex) if kind!='twin' else .5*lcm(x-t0,2*P,.9999,b,ar,ex)); w=1/e**2; r=y+m; c=(w*r).sum()/w.sum(); o.append((r-c)/e)
        return np.r_[np.concatenate(o),la/sl]
    best=None
    for s in starts:
        lo=[.02,0,-.6,-.02]; hi=[1.3,2.2,.6,.02]; s=list(s)
        if kind=='twin': lo[0]=.999;hi[0]=1.0;s[0]=.9995
        if free_dil: lo.append(.005);hi.append(1.);s.append(dil)
        try: o=least_squares(res,s,bounds=(lo,hi),diff_step=2e-3,x_scale=[.03,.15,.05,.002]+([.1] if free_dil else []))
        except Exception as ex_: continue
        if best is None or o.cost<best.cost: best=o
    return best
_AP=pd.read_csv(O+'aper.csv')
def SQ(tic):
    r=_AP[(_AP.tic==tic)&(_AP.r==1.0)].iloc[0]; return float(np.hypot(r.ecor/r.cor,.02+.08*(1-r.cf)))   # TESS depth scale: noise plus crowding uncertainty
# limb darkening per band (the coordinator's gauntlet.LD table), used for the depth ratio between bands
_LD=[(6000,dict(T=(.30,.26),zg=(.55,.21),zr=(.38,.27),zi=(.30,.27),Gg=(.38,.26),Gbp=(.48,.23),Grp=(.30,.27))),(5500,dict(T=(.35,.23),zg=(.65,.14),zr=(.45,.22),zi=(.36,.24),Gg=(.45,.22),Gbp=(.56,.18),Grp=(.35,.24))),(4900,dict(T=(.40,.20),zg=(.74,.07),zr=(.54,.17),zi=(.42,.20),Gg=(.52,.18),Gbp=(.66,.11),Grp=(.40,.21))),(4300,dict(T=(.45,.16),zg=(.83,.0),zr=(.64,.10),zi=(.48,.17),Gg=(.60,.13),Gbp=(.74,.05),Grp=(.45,.18))),(0,dict(T=(.30,.28),zg=(.55,.25),zr=(.50,.25),zi=(.33,.28),Gg=(.40,.27),Gbp=(.52,.25),Grp=(.30,.29)))]
TEFF={t:float(AP[TG[t][2]].teff_gspphot) for t in EP}
def ldratio(teff,geo,P):
    u=next(v for T,v in _LD if teff>=T); k,b,ar=geo
    d={x:lcm(np.array([0.]),P,k,b,ar,1e-5,u=u[x])[0] for x in u}; return {x:(d[x]/d['T'] if d['T']>0 else 1.) for x in d}
import os
_PR=pd.read_csv(O+'pairs.csv') if os.path.exists(O+'pairs.csv') else None
def colour_data(tic):
    """ZTF from color.csv; Gaia from hours-apart pairs when there is one, else the running-median value"""
    q=COL[(COL.tic==tic)&(COL.band!='T')]; o={r.band:(r.d,r.e) for r in q.itertuples() if r.band[0]=='z'}; g={r.band:(r.d,r.e) for r in q.itertuples() if r.band[0]=='G'}
    if _PR is not None:
        for r in _PR[_PR.tic==tic].itertuples(): g['G'+r.band]=(r.A,r.eA)
    o.update(g); return {k:v for k,v in o.items() if not v[0]<-2*v[1]}
def colchi(tic,frac,fT,dT,skipbright=True,geo=None,teff=None):
    """frac: band -> share of light of the eclipsed star. Predicted depth = scale*dT*frac/fT*(limb-darkening ratio); the scale is free within SQ, the same freedom for every hypothesis"""
    c=colour_data(tic); sq=SQ(tic)
    if not c: return 0.,0,''
    lr=ldratio(teff,geo,EP[tic][0]) if geo is not None else {b:1. for b in c}; bs=list(c); d=np.array([c[b][0] for b in bs]); e=np.array([c[b][1] for b in bs]); pr=np.array([dT*frac[b]/fT*lr[b] for b in bs])
    sc=((d*pr/e**2).sum()+1/sq**2)/((pr**2/e**2).sum()+1/sq**2); x=(((d-sc*pr)/e)**2).sum()+((sc-1)/sq)**2; return x,len(d),' '.join(f"{b}:{y:.2f}({z:.2f})/{sc*p:.2f}" for b,y,z,p in zip(bs,d,e,pr))
if __name__=='__main__':
    out=[]
    for tic in ([int(a) for a in sys.argv[1:]] or EP):
        P,T0,D=EP[tic]; F=folded(tic); nd=sum(len(f[0]) for f in F); g=GR.loc[tic]; MG=g.phot_g_mean_mag+5*np.log10(g.parallax/100); E=EBV[tic]; tot=bands(g.phot_g_mean_mag,g.bp_rp); 
        M,R=NOM[tic]; arA=(74.6*M*P**2)**(1/3)/R; dT=pd.read_csv(O+'aper.csv').query('tic==@tic and r==1.0').cor.iloc[0]
        k0=np.sqrt(dT/100)*.95; o=fit(F,P,lambda k:arA,1.0,'pl',[(k0,b,0,0) for b in (.05,.5,.8)]); cA=2*o.cost; one={b:1. for b in AB}; cc,n,txt=colchi(tic,one,1.,dT); scl=max(1,cA/(nd-5))
        # stellar-density-free fit: what density does the dip itself want?
        of=fit(F,P,lambda k:arA,1.0,'pl',[(k0,b,0,0) for b in (.05,.5,.8)],sl=5.); rho=np.exp(3*of.x[2])
        grz=fit(F,P,lambda k:arA,1.0,'pl',[(.25,1.02,0,0),(.35,1.1,0,0)])
        print(f"\nTIC {tic} nbins {nd}: PLANET on the star itself chi2 {cA:.1f} k={o.x[0]:.4f} b={o.x[1]:.2f} lna={o.x[2]:+.2f} Rc={o.x[0]*R*9.731:.2f} RJ | density-free: rho/rho_star={rho:.2f} b={of.x[1]:.2f} chi2 {2*of.cost:.1f} | colour chi2 {cc:.1f}/{n}  {txt}")
        for MB in (1.0,.9,.8,.7,.6,.5,.4,.3,.2):
            RB,TB,GB,xB=ms(MB); 
            if MB>M*1.02: continue
            ap=bands(GB-5*np.log10(g.parallax/100)+0.,xB); fr={b:10**(-.4*(ap[b]+AB[b]*E-tot[b])) for b in AB}; fT=fr['T']
            if fT>.95: continue
            need=dT/100/fT
            if need>1.02: out.append(dict(tic=tic,MB=MB,fT=fT,need=need)); print(f"   B={MB:.1f} Msun: share of TESS light {fT:.3f}: needs {100*need:.0f}% of B hidden -> impossible"); continue
            # eclipser radius k*RB; mass of eclipser from radius if stellar
            arB=lambda k: (74.6*(MB+(0.0 if k*RB<.12 else np.interp(k*RB,MT[:,1],MT[:,0])))*P**2)**(1/3)/RB
            kk=np.sqrt(min(need,1.)); ob=fit(F,P,arB,fT,'pl',[(min(kk*1.0,1.2),b,0,0) for b in (.05,.5,.8)]+[(min(kk*1.3,1.25),1.0,0,0)]); cB=2*ob.cost; ch,_,tx=colchi(tic,fr,fT,dT); rc=ob.x[0]*RB
            # twin pair 2P: two B stars
            f2=min(2*fT,.98); tw=None
            if dT/100<=.5*f2*1.02:
                ar2=(74.6*2*MB*(2*P)**2)**(1/3)/RB; tw=fit(F,P,lambda k:ar2,f2,'twin',[(1,b,0,0) for b in (.1,.8,1.3,1.6)]); cT=2*tw.cost
            row=dict(tic=tic,MB=MB,fT=fT,need=need,dshape=(cB-cA)/scl,dcol=ch-cc,k=ob.x[0],b=ob.x[1],Rc_RJ=rc*9.731,twin=(cT-cA)/scl if tw is not None else np.nan); out.append(row)
            print(f"   B={MB:.1f} Msun (Teff {TB:.0f}) TESS share {fT:.3f}: dchi2 shape {row['dshape']:+.1f} colour {row['dcol']:+.1f} total {row['dshape']+row['dcol']:+.1f} | hider R={rc*9.731:.2f} RJ b={ob.x[1]:.2f} lna={ob.x[2]:+.2f} | twin pair at 2P: "+(f"dchi2 shape {row['twin']:+.1f} b={tw.x[1]:.2f} lna={tw.x[2]:+.2f}" if tw is not None else 'too faint')+f" | {tx}",flush=True)
        print(f"   grazing star on the target: dchi2 {(2*grz.cost-cA)/scl:+.1f} (k={grz.x[0]:.2f}, b={grz.x[1]:.2f}, R={grz.x[0]*R*9.731:.1f} RJ)",flush=True)
    pd.DataFrame(out).to_csv(O+'blend.csv',index=False)
