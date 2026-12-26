# finer scan of the hidden-star mass with dip shape + colour + main-sequence position of the remaining star, all relative to a planet on the seen star
import sys; sys.path.insert(0,'/home/claude/skeptic9/code'); from blend import *
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): import lumb
from lumb import ridge
def lumpen(tic,MB):
    g=GR.loc[tic]; E=EBV[tic]; mu=-5*np.log10(g.parallax/100)
    if MB is None: GA=g.phot_g_mean_mag; xA=g.bp_rp
    else:
        RB,TB,GB,xB=ms(MB); c=np.interp(xB,[.5,.8,1.,1.4,1.7,2.,2.4,2.8,3.3,3.9],[.21,.33,.44,.65,.80,1.05,1.40,1.85,2.45,3.1]); BPB=GB+c+mu+3.1*E; RPB=GB+c-xB+mu+1.85*E; G_=10**(-.4*g.phot_g_mean_mag)-10**(-.4*(GB+mu+2.45*E)); b_=10**(-.4*g.phot_bp_mean_mag)-10**(-.4*BPB); r_=10**(-.4*g.phot_rp_mean_mag)-10**(-.4*RPB)
        if min(G_,b_,r_)<=0: return np.nan,np.nan
        GA=-2.5*np.log10(G_); xA=-2.5*np.log10(b_/r_)
    if not np.isfinite(ridge(g.bp_rp-1.25*E)[0]): return 0.,0.   # star hotter than the comparison stars: brightness gives no vote
    cA=xA-1.25*E
    if cA<.45: return np.nan,np.nan
    m,p,k=ridge(cA)
    if not np.isfinite(m): return np.nan,np.nan
    d=GA-mu-2.45*E-m; s=max(p[3]/1.645 if d>0 else -p[0]/1.645,.15); return d,(d/s)**2
res=[]; BASEF=[]; TW=[]
for tic in ([int(a) for a in sys.argv[1:]] or EP):
    P,T0,D=EP[tic]; F=folded(tic); nd=sum(len(f[0]) for f in F); g=GR.loc[tic]; E=EBV[tic]; tot=bands(g.phot_g_mean_mag,g.bp_rp); M,R=NOM[tic]; arA=(74.6*M*P**2)**(1/3)/R; dT=pd.read_csv(O+'aper.csv').query('tic==@tic and r==1.0').cor.iloc[0]; k0=np.sqrt(dT/100)*.95
    o=fit(F,P,lambda k:arA,1.0,'pl',[(k0,b,0,0) for b in (.05,.5,.8)]); cA=2*o.cost; scl=max(1,cA/(nd-5)); gA=(o.x[0],o.x[1],arA*np.exp(o.x[2])); cc,n,tA=colchi(tic,{b:1. for b in AB},1.,dT,geo=gA,teff=TEFF[tic]); d0,l0=lumpen(tic,None); line=[]; best=None; BASEF.append((tic,o.x[0],o.x[1],o.x[2],cA,nd,cc,n,d0,l0,dT)); pd.DataFrame(BASEF,columns=['tic','k','b','lna','chi','nd','ccol','ncol','dMS','pMS','dT']).to_csv(O+'base.csv',index=False)
    for MB in np.arange(.35,min(M*1.0,1.30)+.001,.05):
        RB,TB,GB,xB=ms(MB); ap=bands(GB-5*np.log10(g.parallax/100),xB); fr={b:10**(-.4*(ap[b]+AB[b]*E-tot[b])) for b in AB}; fT=fr['T']; 
        if fT>.95 or dT/100/fT>1: continue
        dA,lA=lumpen(tic,MB)
        if not np.isfinite(lA): line.append(f"{MB:.2f}:A impossible"); continue
        kk=np.sqrt(dT/100/fT); arB=lambda k:(74.6*(MB+(0. if k*RB<.12 else np.interp(k*RB,MT[:,1],MT[:,0])))*P**2)**(1/3)/RB
        ob=fit(F,P,arB,fT,'pl',[(min(kk,1.2),b,0,0) for b in (.05,.5,.8)]+[(min(kk*1.3,1.25),1.,0,0)]); ch,_,tB=colchi(tic,fr,fT,dT,geo=(ob.x[0],ob.x[1],arB(ob.x[0])*np.exp(ob.x[2])),teff=TB); s=(2*ob.cost-cA)/scl; c=ch-cc; t=s+c+lA-l0; line.append(f"{MB:.2f}[f{fT:.2f} R{ob.x[0]*RB*9.731:.2f}]: {s:+.1f}{c:+.1f}{lA-l0:+.1f}={t:+.1f}"); res.append((tic,MB,fT,ob.x[0]*RB*9.731,s,c,lA-l0,t))
        if dT/100<=.5*min(2*fT,.98)*1.02:
            ar2=(74.6*2*MB*(2*P)**2)**(1/3)/RB; tw=fit(F,P,lambda k:ar2,min(2*fT,.98),'twin',[(1,b,0,0) for b in (.1,.8,1.3,1.6)]); TW.append((tic,MB,(2*tw.cost-cA)/scl)); pd.DataFrame(TW,columns=['tic','MB','twin']).to_csv(O+'twin.csv',index=False)
        if best is None or t<best[0]: best=(t,MB,fT,ob.x[0]*RB*9.731)
    if best is None: print(f'{NAME[tic]} TIC {tic}: no usable brightness reference (d0 {d0})',flush=True); continue
    ok=[r for r in res if r[0]==tic and r[-1]<9]
    print(f"{NAME[tic]} TIC {tic}: star itself {d0:+.2f} mag from main sequence (penalty {l0:.1f}) | best hidden star {best[1]:.2f} Msun, {100*best[2]:.0f}% of light, hider {best[3]:.2f} RJ, total dchi2 {best[0]:+.1f} | allowed (<9): "+(f"{min(r[1] for r in ok):.2f}-{max(r[1] for r in ok):.2f} Msun, hider {min(r[3] for r in ok):.2f}-{max(r[3] for r in ok):.2f} RJ" if ok else 'none')); print(f'    colours measured(error)/planet on the star, chi2 {cc:.1f}/{n}: {tA}'); print('    mass[share, hider radius]: shape+colour+brightness=total  '+'  '.join(line),flush=True)
    pd.DataFrame(res,columns=['tic','MB','fT','Rc','shape','col','lum','tot']).to_csv(O+'joint.csv',index=False)
