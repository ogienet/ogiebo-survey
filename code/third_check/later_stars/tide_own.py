# my own tidal (ellipsoidal) signal: per-segment spline and the orbital harmonics fitted together, dips and phase 0.5 masked; noise from the same fit at many wrong periods. Result as companion mass on the seen star, and what the best hidden pair would raise
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); import lc; from lc import *; import blend as BL; from blend import NOM,ms; from scipy.interpolate import BSpline
Mm=np.array([.075,.08,.085,.09,.10,.11,.13,.15,.17,.20,.25,.30,.40,.50,.60]); Rr=np.array([.097,.103,.108,.114,.126,.137,.159,.179,.198,.224,.267,.31,.385,.48,.58])
def prep(tic,ri,kn,inj=0.):
    P,T0,D=EP[tic]; S=np.load(f'{O}{tic}_ap.npy',allow_pickle=True); out=[]
    for s in S:
        if (tic,s['sec']) in BAD: continue
        g=s['gq']&(np.abs(s['bk'])<5*1.4826*np.median(np.abs(s['bk'][s['gq']])))&(np.abs(s['bk'])*s['npx'][ri]<2*s['ftcat']); t=s['t'][g]; y=s['L'][g,ri]; y=y+inj*1e-6*s['cfC'][ri]*np.median(y)*(-np.cos(4*np.pi*(t-T0)/P)); ph=phase(t,P,T0); o=(np.abs(ph)>.60*D/24)&(np.abs(np.abs(ph)-P/2)>.55*D/24); t,y=t[o],y[o]; y=1e6*(y/np.median(y)-1)/s['cfC'][ri]
        b=np.floor(t*36).astype(int); u,inv,c=np.unique(b,return_inverse=True,return_counts=True); m=np.bincount(inv,y)/c; r=np.abs(y-m[inv]); k=(r<4.5*1.4826*np.median(r)) if np.median(r)>0 else np.ones(len(r),bool); c=np.bincount(inv[k],minlength=len(u)); ok=c>=.4*np.median(c[c>0]); T=np.bincount(inv[k],t[k],len(u))[ok]/c[ok]; Y=np.bincount(inv[k],y[k],len(u))[ok]/c[ok]
        for seg in np.split(np.arange(len(T)),np.where(np.diff(T)>.6)[0]+1):
            if len(seg)<50 or T[seg[-1]]-T[seg[0]]<4: continue
            x,z=T[seg],Y[seg]; n=max(1,int(round((x[-1]-x[0])/kn))); q=np.linspace(x[0],x[-1],n+1); tk=np.r_[[q[0]]*3,q,[q[-1]]*3]; B=BSpline.design_matrix(np.clip(x,q[0],q[-1]-1e-9),tk,3).toarray(); w=np.ones(len(x))
            for _ in range(6): C=np.linalg.lstsq(B*w[:,None],z*w,rcond=None)[0]; r=z-B@C; sg=1.4826*np.median(np.abs(r)); w=np.sqrt(np.clip(1-(r/(5*sg))**2,0,None))
            k=np.abs(r)<4.5*sg; Q,_=np.linalg.qr(B[k]); out.append((s['sec'],x[k],z[k]-Q@(Q.T@z[k]),Q,sg))
    return out
def fit_(H,P,T0):
    N=np.zeros((4,4)); v=np.zeros(4); per=[]
    for sec,x,z,Q,sg in H:
        th=2*np.pi*(x-T0)/P; X=np.c_[np.cos(th),np.sin(th),np.cos(2*th),np.sin(2*th)]; X=X-Q@(Q.T@X); a=X.T@X/sg**2; b=X.T@z/sg**2; N+=a; v+=b; per.append((sec,a,b))
    return np.linalg.solve(N,v),np.linalg.inv(N),per
if __name__=='__main__':
    rows=[]
    for tic in ([int(a) for a in sys.argv[1:]] or EP):
        P,T0,D=EP[tic]; M,R=NOM[tic]; ar=(74.6*M*P**2)**(1/3)/R; k,b,arf=SH[tic]; inc=np.arccos(min(.99,b/ar)); al=1.35; per1=al*(1/(M*1047.6))*(1/ar)**3*np.sin(inc)**2*1e6; f=None
        try: f=pd.read_csv(O+'fine.csv').query('tic==@tic'); q=f.loc[f.tot2.idxmin()]; RB,TB,_,_=ms(q.MB); aB=(74.6*(q.MB+q.mc)*P**2)**(1/3)/RB; hid=al*(q.mc/q.MB)*(1/aB)**3*q.fT*1e6
        except Exception: hid=np.nan
        txt=[]
        for ri,kn in ((BL.RI(tic),1.5),(0,1.5),(1,1.5),(BL.RI(tic),1.0),(BL.RI(tic),2.2)):
            H=prep(tic,ri,kn); c,V,per=fit_(H,P,T0); nul=np.array([fit_(H,P*x,T0)[0] for x in np.r_[np.linspace(.80,.965,24),np.linspace(1.035,1.25,24)]]); nz=np.maximum(1.4826*np.median(np.abs(nul-np.median(nul,0)),0),np.sqrt(np.diag(V))); A=-c[2]; e=nz[2]; txt.append((ri,kn,A,e,A/per1,e/per1,c[0],nz[0],c[1],nz[1],c[3],nz[3]))
            if len(txt)==1: secs={}; [secs.setdefault(s,[]).append((a,b)) for s,a,b in per]; ps=' '.join(f"S{s}:{-np.linalg.solve(sum(a for a,_ in v)+1e-9*np.eye(4),sum(b for _,b in v))[2]:+.0f}" for s,v in secs.items())
        vs=np.array([-np.linalg.solve(sum(a for a,_ in v)+1e-9*np.eye(4),sum(b for _,b in v))[2] for v in secs.values()]); ws=np.array([1/np.linalg.inv(sum(a for a,_ in v)+1e-9*np.eye(4))[2,2] for v in secs.values()]); es=np.sqrt((ws*(vs-(ws*vs).sum()/ws.sum())**2).sum()/max(1,len(vs)-1)/ws.sum()) if len(vs)>2 else 0.
        I=hid if np.isfinite(hid) else 300.; gi=-fit_(prep(tic,BL.RI(tic),1.5,inj=I),P,T0)[0][2]-txt[0][2]; txt[0]=txt[0][:3]+(max(txt[0][3],es),txt[0][4],max(txt[0][3],es)/per1)+txt[0][6:]
        m=txt[0]; rows.append((tic,m[2],m[3],m[4],m[5],per1,hid,hid/per1)); print(f"\n{NAME[tic]} {tic}: 1 MJ on the seen star gives {per1:.2f} ppm; best hidden pair would give {hid:.0f} ppm = {hid/per1:.0f} MJ-equivalent\n   tidal term {m[2]:+.0f}+-{m[3]:.0f} ppm = {m[4]:+.1f}+-{m[5]:.1f} MJ ({m[2]/m[3]:+.1f} sig) | by sector {ps}\n   other set-ups: "+' ; '.join(f"{[1.0,1.5][x[0]]}px knots {x[1]}d {x[4]:+.1f}+-{x[5]:.1f}" for x in txt[1:])+f"\n   injected {I:.0f} ppm, recovered {gi:.0f} ({100*gi/I:.0f}%); sector-to-sector error {es:.0f} ppm; hidden pair against planet from the tide: dchi2 {((hid-m[2])/m[3])**2-((per1-m[2])/m[3])**2:+.1f}\n   other terms (ppm): cos(P) {m[6]:+.0f}+-{m[7]:.0f} sin(P) {m[8]:+.0f}+-{m[9]:.0f} sin(P/2) {m[10]:+.0f}+-{m[11]:.0f}",flush=True)
        pd.DataFrame(rows,columns=['tic','ppm','eppm','mj','emj','ppm_per_mj','hidden_ppm','hidden_mj']).to_csv(O+'tide_own.csv',index=False)
