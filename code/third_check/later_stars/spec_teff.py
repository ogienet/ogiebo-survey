# temperature from the Gaia RVS spectra alone (no dust involved): how well does each of the 12 reference stars' spectra fit the summed spectra?
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from vsini16 import *
import glob; from cfg16 import EBV
TL={}
for f in glob.glob('/home/claude/work/tmpl_*.npz'): TL[int(f.split('_')[-1][:-4])]=f
K={s:t for t,v in TM.items() for s in v}
for tic in ([int(a) for a in sys.argv[1:]] or EP):
    D=load_sp(tic); v0=V[np.load(f'{O}rvL_{tic}.npz')['L'].sum(0).argmax()]; vv=np.arange(v0-15,v0+16,3.); r=[]
    for s,t in K.items():
        x=np.load(f'{HW}tmpl_{s}.npz'); q=np.isfinite(x['f']); L=grid(D,x['w'][q],x['f'][q],vv,VS=np.array([0.])); r.append((t,L.max()))
    r=pd.DataFrame(r,columns=['T','L']).groupby('T').L.max(); r-=r.max(); T=r.index.values.astype(float); 
    p=np.polyfit(T,r.values,2) if len(T)>2 else (0,0,0); tb=-p[1]/(2*p[0]) if p[0]<0 else np.nan; et=1/np.sqrt(-2*p[0]) if p[0]<0 else np.nan
    a=AP[TG[tic][2]]; print(f"{tic}: spectra prefer "+' '.join(f"{int(t)}K:{l:+.1f}" for t,l in r.items())+f" -> about {tb:.0f}+-{et:.0f} K (parabola); Gaia photometry says {a.teff_gspphot:.0f} K with E(BP-RP) {a.ebpminrp_gspphot:.2f}; map dust E(B-V) {EBV.get(tic)} -> E(BP-RP) {1.25*EBV.get(tic,np.nan):.2f}",flush=True)
