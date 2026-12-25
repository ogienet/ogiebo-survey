# is the seen star spinning at the rate a close stellar companion would force on it (locked: 2 pi R / P)? rotational broadening of the Gaia RVS lines, all epochs together; plus simulated spectra to see whether the data could tell
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from rv import *
VS=np.array([0,4,8,12,16,20,25,30,35,40,50.])
def broaden(w,f,vs):
    if vs<1: return f
    lw=np.linspace(np.log(w[0]),np.log(w[-1]),len(w)*3); g=np.interp(np.exp(lw),w,f); dv=(lw[1]-lw[0])*c0; n=int(np.ceil(vs/dv)); x=np.arange(-n,n+1)*dv/vs; e=.6; k=np.where(np.abs(x)<1,2*(1-e)*np.sqrt(np.clip(1-x*x,0,1))+.5*np.pi*e*np.clip(1-x*x,0,1),0); k/=k.sum(); h=np.convolve(np.r_[np.full(n,g[0]),g,np.full(n,g[-1])],k,'valid'); return np.interp(w,np.exp(lw),h)
def load_sp(tic):
    z=zipfile.ZipFile(f'{WK}rvs_{tic}.zip'); D=[]
    for n in z.namelist():
        d=pd.read_csv(io.BytesIO(z.read(n))); w,f,e=d.wavelength.values.astype(float),d.flux.values.astype(float),d.flux_error.values.astype(float); q=np.isfinite(f)&np.isfinite(e)&(w>846.6)&(w<869.4); w,f,e=w[q],f[q],e[q]
        if len(w)<300: continue
        q=np.abs(f-np.median(f))<6*1.4826*np.median(np.abs(f-np.median(f))); D.append((w[q],f[q],e[q]))
    return D
def grid(D,w0,f0,vv,VS=VS):
    L=np.zeros((len(VS),len(vv)))
    for i,vs in enumerate(VS):
        fb=broaden(w0,f0,vs)
        for w,f,e in D:
            xx=(w-858)/12; d=f/e; 
            for j,v in enumerate(vv):
                a=np.interp(w/(1+v/c0),w0,fb)/e; b=a*xx; aa,ab,bb,ad,bd=a@a,a@b,b@b,a@d,b@d; L[i,j]+=.5*(bb*ad*ad-2*ab*ad*bd+aa*bd*bd)/(aa*bb-ab*ab)
    return L
if __name__=='__main__':
    rows=[]
    for tic in ([int(a) for a in sys.argv[1:]] or EP):
        P,T0,_=EP[tic]; D=load_sp(tic); R=float(NOM[tic][1]); lock=50.6*R/P; v0=V[np.load(f'{O}rvL_{tic}.npz')['L'].sum(0).argmax()]; vv=np.arange(v0-30,v0+31,3.); out={}
        for key in sorted(TM,key=lambda a:abs(a-TE[tic]))[:2]:
            for s in TM[key]:
                x=np.load(f'{HW}tmpl_{s}.npz'); q=np.isfinite(x['f']); out[(key,s)]=(grid(D,x['w'][q],x['f'][q],vv),x['w'][q],x['f'][q])
        bk=max(out,key=lambda k:out[k][0].max()); L,w0,f0=out[bk]; tot=L.max(1)-L.max(); chi=1.; 
        # noise scale from the best model
        g=np.linspace(0,50,501); ii=np.interp(g,VS,tot); pr=np.exp(ii-ii.max()); c=np.cumsum(pr)/pr.sum(); alll=[float(np.interp(lock,VS,k[0].max(1)-k[0].max())) for k in out.values()]
        rng=np.random.default_rng(4); vb=vv[L.max(0).argmax()]; vn=np.arange(vb-6,vb+7,3.); sim={}
        for lab,vs in (('slow',3.),('locked',lock)):
            fb=broaden(w0,f0,vs); r=[]
            for _ in range(8):
                N=[]
                for w,f,e in D:
                    x=(w-858)/12; m=np.interp(w/(1+vb/c0),w0,fb); C=np.linalg.lstsq(np.c_[m/e,m*x/e],f/e,rcond=None)[0]; mod=m*(C[0]+C[1]*x); s=max(1.,np.std((f-mod)/e)); N.append((w,mod+rng.normal(0,1,len(w))*e*s,e*s))
                G=grid(N,w0,f0,vn,VS=np.array([0,4,8,lock])).max(1); r.append(G[3]-G[:3].max())
            sim[lab]=(np.mean(r),np.std(r))
        obs=float(np.interp(lock,VS,L.max(1))-L.max(1)[:3].max()); sep=(sim['locked'][0]-sim['slow'][0])/np.hypot(sim['locked'][1],sim['slow'][1]); rows.append((tic,lock,float(VS[tot.argmax()]),float(np.interp(.95,c,g)),obs,min(alll),max(alll),*sim['slow'],*sim['locked'],sep))
        print(f"{NAME[tic]} {tic}: R {R:.2f}, locked v = {lock:.0f} km/s | best template {bk[0]}: v sin i best {VS[tot.argmax()]:.0f}, 95% below {np.interp(.95,c,g):.0f}; lnL(locked) - lnL(slow, <=8) = {obs:+.1f} (other templates {min(alll):.1f} to {max(alll):.1f} below their best) | simulated: slow star {sim['slow'][0]:+.1f}+-{sim['slow'][1]:.1f}, locked star {sim['locked'][0]:+.1f}+-{sim['locked'][1]:.1f}, separation {sep:.1f} sig | curve "+' '.join(f"{a:.0f}:{b:.1f}" for a,b in zip(VS,tot)),flush=True)
    pd.DataFrame(rows,columns=['tic','vlock','vbest','v95','obs','amin','amax','slow','eslow','locked','elocked','sep']).to_csv(O+'vsini.csv',index=False)
