# is the star spinning at the tidally locked rate?  rotational broadening of the RVS lines, all epochs together, constant velocity (planet case) or free K
import sys; sys.path.insert(0,'/home/claude/skeptic3/code'); from rv import *
RS={113955503:.848,155011790:1.243,88776521:.684,171426934:.685,145752521:.919,149395591:.677,384880905:.960}
def broaden(w,f,vs):
    if vs<1: return f
    lw=np.linspace(np.log(w[0]),np.log(w[-1]),len(w)*3); g=np.interp(np.exp(lw),w,f); dv=(lw[1]-lw[0])*c0; n=int(np.ceil(vs/dv)); x=np.arange(-n,n+1)*dv/vs; e=.6; k=np.where(np.abs(x)<1,2*(1-e)*np.sqrt(np.clip(1-x*x,0,1))+.5*np.pi*e*np.clip(1-x*x,0,1),0); k/=k.sum(); h=np.convolve(np.r_[np.full(n,g[0]),g,np.full(n,g[-1])],k,'valid'); return np.interp(w,np.exp(lw),h)
VS=np.array([0,4,8,12,16,20,25,30,35,40,50.])
def load_sp(tic):
    z=zipfile.ZipFile(f'{WK}rvs_{tic}.zip'); D=[]
    for n in z.namelist():
        d=pd.read_csv(io.BytesIO(z.read(n))); w,f,e=d.wavelength.values.astype(float),d.flux.values.astype(float),d.flux_error.values.astype(float); q=np.isfinite(f)&np.isfinite(e)&(w>846.6)&(w<869.4); w,f,e=w[q],f[q],e[q]
        if len(w)<300: continue
        q=np.abs(f-np.median(f))<6*1.4826*np.median(np.abs(f-np.median(f))); D.append((w[q],f[q],e[q]))
    return D
if __name__=='__main__':
    print('star: lnL (relative to best) against v sin i; locked value = 2 pi R / P')
    for tic in EP:
        P,T0,_=EP[tic]; D=load_sp(tic); out={}
        for key in sorted(TM,key=lambda a:abs(a-TE[tic]))[:2]:
            for s in TM[key]:
                x=np.load(f'{HW}tmpl_{s}.npz'); q=np.isfinite(x['f']); w0,f0=x['w'][q],x['f'][q]; vv=np.arange(-160,161,3.) ; L=np.zeros((len(VS),len(vv)))
                for i,vs in enumerate(VS):
                    fb=broaden(w0,f0,vs)
                    for w,f,e in D:
                        xx=(w-858)/12
                        for j,v in enumerate(vv):
                            m=np.interp(w/(1+v/c0),w0,fb); a=m/e; b=m*xx/e; d=f/e; aa,ab,bb,ad,bd=a@a,a@b,b@b,a@d,b@d; det=aa*bb-ab*ab; L[i,j]+=.5*(bb*ad*ad-2*ab*ad*bd+aa*bd*bd)/det
                out[(key,s)]=L.max(1)
        lock=50.6*RS[tic]/P; best=max(out.items(),key=lambda k:k[1].max()); tot=best[1]-best[1].max(); g=np.linspace(0,50,501); ii=np.interp(g,VS,tot); pr=np.exp(ii); c=np.cumsum(pr)/pr.sum(); 
        allb=[(k[0],round(float(np.interp(lock,VS,v-v.max())),1),VS[v.argmax()]) for k,v in out.items()]
        print(f"TIC {tic}: locked v={lock:.0f} km/s | best template {best[0]} v sin i best {VS[tot.argmax()]:.0f}, 95% upper {np.interp(.95,c,g):.0f}, lnL at locked {np.interp(lock,VS,tot):.1f} | curve "+' '.join(f"{a:.0f}:{b:.1f}" for a,b in zip(VS,tot))+f" | other templates (T, lnL locked, best v): {allb}",flush=True)
