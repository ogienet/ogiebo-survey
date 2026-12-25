# twin pair (two equal stars B+B', period 2P) hidden in or making up the light: shape + colour + brightness of whatever is left
import sys, io, contextlib; sys.path.insert(0,'/home/claude/skeptic3/code16'); from blend import *
with contextlib.redirect_stdout(io.StringIO()): from lumb import ridge
B0=pd.read_csv(O+'base.csv').set_index('tic'); T=pd.read_csv(O+'twin.csv')
def lum2(tic,MB):
    g=GR.loc[tic]; E=EBV[tic]; mu=-5*np.log10(g.parallax/100); RB,TB,GB,xB=ms(MB); c=np.interp(xB,[.5,.8,1.,1.4,1.7,2.,2.4,2.8,3.3,3.9],[.21,.33,.44,.65,.80,1.05,1.40,1.85,2.45,3.1]); GB2=GB-2.5*np.log10(2)
    sh=10**(-.4*(GB2+mu+2.45*E-g.phot_g_mean_mag))
    if sh>.90:   # the pair IS the star: compare its own brightness and colour with what is seen
        d=GB2-(g.phot_g_mean_mag-mu-2.45*E); dc=xB-(g.bp_rp-1.25*E); return sh,'pair alone',(d/.2)**2+(dc/.06)**2
    G_=10**(-.4*g.phot_g_mean_mag)-10**(-.4*(GB2+mu+2.45*E)); BPB=GB2+c+mu+3.1*E; RPB=GB2+c-xB+mu+1.85*E; b_=10**(-.4*g.phot_bp_mean_mag)-10**(-.4*BPB); r_=10**(-.4*g.phot_rp_mean_mag)-10**(-.4*RPB)
    if min(G_,b_,r_)<=0: return sh,'impossible',np.nan
    GA=-2.5*np.log10(G_); cA=-2.5*np.log10(b_/r_)-1.25*E; m,p,k=ridge(cA)
    if not np.isfinite(m): return sh,'impossible',np.nan
    d=GA-mu-2.45*E-m; s=max(p[3]/1.645 if d>0 else -p[0]/1.645,.15); return sh,f'left-over star {d:+.2f} mag off sequence',(d/s)**2
rows=[]
for tic in ([int(a) for a in sys.argv[1:]] or EP):
    P,T0,D=EP[tic]; g=GR.loc[tic]; E=EBV[tic]; tot=bands(g.phot_g_mean_mag,g.bp_rp); b0=B0.loc[tic]; F=folded(tic); o=[]
    M,R=NOM[tic]; arA=(74.6*M*P**2)**(1/3)/R; k0=np.sqrt(b0.dT/100)*.95; pl=fit(F,P,lambda k:arA,1.0,'pl',[(k0,b,0,0) for b in (.05,.5,.8)]); cA=2*pl.cost; nd=sum(len(f[0]) for f in F); scl=max(1,cA/(nd-5)); cc=colchi(tic,{b:1. for b in AB},1.,b0.dT)[0]
    for MB in np.arange(.4,1.21,.05):
        RB,TB,GB,xB=ms(MB); ap=bands(GB-5*np.log10(g.parallax/100),xB); fr={b:10**(-.4*(ap[b]+AB[b]*E-tot[b])) for b in AB}; f2=2*fr['T']
        if b0.dT/100>.5*min(f2,1.)*1.02 or f2>1.35: continue
        ar2=(74.6*2*MB*(2*P)**2)**(1/3)/RB; tw=fit(F,P,lambda k:ar2,min(f2,1.),'twin',[(1,b,0,0) for b in (.1,.8,1.3,1.6,1.8)]); sh,txt,L=lum2(tic,MB); col=colchi(tic,fr,fr['T'],b0.dT)[0]-cc; s=(2*tw.cost-cA)/scl; t=s+col+(L-b0.pMS if np.isfinite(L) else 999); o.append((MB,f2,s,col,L-b0.pMS if np.isfinite(L) else np.nan,t,txt,tw.x[1])); rows.append((tic,MB,f2,s,col,L-b0.pMS if np.isfinite(L) else np.nan,t))
    if not o: print(NAME[tic],tic,'twin pair: none bright enough'); continue
    b=min(o,key=lambda x:x[5]); bs=min(o,key=lambda x:x[2]); print(f"{NAME[tic]} {tic}: twin pair, all tests: best {b[0]:.2f}+{b[0]:.2f} Msun, {100*min(b[1],1):.0f}% of light, shape {b[2]:+.1f} colour {b[3]:+.1f} brightness {b[4]:+.1f} = {b[5]:+.1f} ({b[6]}); shape alone best {bs[0]:.2f}: {bs[2]:+.1f}",flush=True)
pd.DataFrame(rows,columns=['tic','MB','share','shape','col','lum','tot']).to_csv(O+'twin3.csv',index=False)
