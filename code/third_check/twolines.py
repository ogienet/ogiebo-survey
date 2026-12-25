# search the RVS epochs for the lines of a hidden, moving star B: model = (1-f) A(vA) + f B(gB - KB sin phi). Compare with f=0, with B not moving, and with wrong orbital phases
import sys; sys.path.insert(0,'/home/claude/skeptic3/code'); from rv import *; from vsini import load_sp; import os
def tm(s):
    for p in (HW,WK):
        if os.path.exists(f'{p}tmpl_{s}.npz'): x=np.load(f'{p}tmpl_{s}.npz'); q=np.isfinite(x['f']); return x['w'][q],x['f'][q]
def eps(tic):
    z=zipfile.ZipFile(f'{WK}rvs_{tic}.zip'); r=pd.read_csv(f'{O}{tic}_EPOCH_PARAMETERS_RVS_SINGLE.dat'); tt=dict(zip(r.transit_id.astype('int64'),r.obs_time_rv.astype(float)+2455197.5-2457000)); D=[]
    for n in z.namelist():
        d=pd.read_csv(io.BytesIO(z.read(n))); tid=int(d.transit_id.iloc[0]); w,f,e=d.wavelength.values.astype(float),d.flux.values.astype(float),d.flux_error.values.astype(float); q=np.isfinite(f)&np.isfinite(e)&(w>846.6)&(w<869.4); w,f,e=w[q],f[q],e[q]
        if len(w)<300 or not np.isfinite(tt.get(tid,np.nan)): continue
        q=np.abs(f-np.median(f))<6*1.4826*np.median(np.abs(f-np.median(f))); D.append((tt[tid],w[q],f[q],e[q]))
    return D
def run(tic,A,Bs,KB,fs,gA,gBs,shift=0.0,inject=None):
    P,T0,_=EP[tic]; wA,fA=tm(A); wB,fB=tm(Bs); out=np.zeros((len(fs),len(gBs))); 
    for t,w,f,e in D_:
        x=(w-858)/12; a=np.interp(w/(1+gA/c0),wA,fA); s=np.sin(2*np.pi*((t-T0)/P+shift))
        if inject is not None: f=f*0+0; 
        for j,g in enumerate(gBs):
            b=np.interp(w/(1+(g-KB*s)/c0),wB,fB)
            for i,ff in enumerate(fs):
                m=((1-ff)*a+ff*b)/e; n=m*x; d=f/e; aa,ab,bb,ad,bd=m@m,m@n,n@n,m@d,n@d; det=aa*bb-ab*ab; out[i,j]+=.5*(bb*ad*ad-2*ab*ad*bd+aa*bd*bd)/det
    return out
tic=155011790; D_=eps(tic); fs=np.array([0,.05,.1,.15,.2,.25,.3,.4]); As=[int(x) for x in open(WK+'tmplset_6377.txt').read().split()[1:]]+TM[5861]; Bl=TM[4776]+TM[5240]
P,T0,_=EP[tic]; best=None
for A in As:
    for gA in np.arange(-44,-11,4.): 
        o=run(tic,A,Bl[0],0.,np.array([0.]),gA,np.array([0.]))[0,0]; best=(o,A,gA) if best is None or o>best[0] else best
L0,A,gA=best; print('best A template',A,'v',gA,'epochs',len(D_)); gB=np.arange(gA-16,gA+17,4.)
def lm(o): z=o-L0; m=z.max(); return np.log(np.exp(z-m).mean(1))+m
for B in Bl[:2]+Bl[3:5]:
    mv=lm(run(tic,A,B,27.6,fs,gA,gB)); st=lm(run(tic,A,B,0.,fs,gA,gB)); print(f"B {B}: lnL gain over no hidden star, by light share {[float(x) for x in fs]}: moving (K=28) {np.round(mv,1)} | static {np.round(st,1)}",flush=True)
B=Bl[1]; nul=np.array([lm(run(tic,A,B,27.6,np.array([.15,.25]),gA,gB,shift=s)) for s in np.arange(.08,.95,.09)]); real=lm(run(tic,A,B,27.6,np.array([.15,.25]),gA,gB)); print('real phase gain at share .15,.25:',np.round(real,1),' wrong phases mean',np.round(nul.mean(0),1),'sd',np.round(nul.std(0),1),'range',np.round(nul.min(0),1),np.round(nul.max(0),1))
# sensitivity: simulate spectra WITH a hidden star of share .2 and WITHOUT, same noise, and repeat
rng=np.random.default_rng(3); wA,fA=tm(A); wB,fB=tm(B); keep=D_
for lab,ff in (('simulated WITHOUT hidden star',0.),('simulated WITH share .20',.20)):
    G=[]
    for r in range(6):
        N=[]
        for t,w,f,e in keep:
            x=(w-858)/12; a=np.interp(w/(1+gA/c0),wA,fA); b=np.interp(w/(1+(gA+3-27.6*np.sin(2*np.pi*(t-T0)/P))/c0),wB,fB); m=(1-ff)*a+ff*b; c=np.linalg.lstsq(np.c_[m/e,m*x/e],f/e,rcond=None)[0]; mod=m*(c[0]+c[1]*x); s=np.std((f-mod)/e); N.append((t,w,mod+rng.normal(0,1,len(w))*e*s,e*s))
        D_=N; o=run(tic,A,B,27.6,np.array([0.,.2]),gA,gB); z=o-o[0,0]; G.append(float(np.log(np.exp(z[1]-z[1].max()).mean())+z[1].max()))
    print(lab,'gain at share .20:',np.round(G,1),flush=True)
