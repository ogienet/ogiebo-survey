
"""Second set of odds for every new candidate: the size of the dip is taken from the ground telescopes and Gaia, its shape from TESS (a check on how much of each star's light TESS really collects)."""
import os, sys, pickle, subprocess, time, numpy as np, pandas as pd
sys.path.insert(0,os.getcwd()); import odds2, phot, odds, fakes
phot.C=odds2.C2; C2=odds2.C2; LC=pickle.load(open(C2+'lc.pkl','rb')); A=pd.read_csv(C2+'table.csv'); N=pd.read_csv(C2+'neighbours.csv',dtype={'source_id':'int64'}); f=C2+'odds_ground.csv'; out=pd.read_csv(f).to_dict('records') if os.path.exists(f) else []
want=[int(x) for x in sys.argv[1:]] or [int(t) for t in A.tic if int(t) not in {int(o['tic']) for o in out}]
def temp(): return int(subprocess.run(['/usr/lib/wsl/lib/nvidia-smi','--query-gpu=temperature.gpu','--format=csv,noheader,nounits'],capture_output=True,text=True,timeout=20).stdout)
for tic in want:
    try:
        r=A[A.tic==tic].iloc[0].copy(); v=np.array([[r[a],r[b]] for a,b in (('zg','ezg'),('zr','ezr'),('zi','ezi'),('G','eG')) if np.isfinite(r[a])]); w=1/v[:,1]**2; g=(w*v[:,0]).sum()/w.sum()*r.depth0; eg=1/np.sqrt(w.sum())*r.depth0; D=r.D/24; W=min(max(1.7*D,.16),.42*r.P); L=[dict(l) for l in LC if l['tic']==tic and 'err' not in l]; old=[]
        for l in L:
            F=phot.fold(l,r.P,r.Tc,D,W)
            if F is None: continue
            x,y,s,n=F; i=np.abs(x)<.4*D; raw=-np.average(y[i])*l['cf']; old.append(l['cf']); l['cf']=float(np.clip(raw/g,.06,1.35))
        while temp()>88: time.sleep(4)
        d=odds.load(r,L); q=r.copy(); fac=r.depth0*100/d['depth']
        for c in ('zg','ezg','zr','ezr','zi','ezi','G','eG'): q[c]=q[c]*fac
        o=[]
        for cfg in ({},odds.CAUTIOUS):
            odds.CFG.update(odds.BASE); odds.CFG.update(cfg); z=odds.side(q,N); R=odds.run(q,d,z,nb=6,seed=11,keep=[0]); o.append((odds.groups(R['W']),R['scale'],R)); odds.CFG.update(odds.BASE)
        K=[a for j,w_,a in o[0][2]['keep'] if j==0]; Rp=np.concatenate([a['Rp'] for a in K]) if K else np.array([np.nan])
        row=dict(tic=tic,ground=g*100,eground=eg*100,depth=d['depth'],share=d['cf'],share_image=float(np.median(old)),planet=o[0][0]['planet'],cautious=o[1][0]['planet'],Rp=float(np.median(Rp)),eRp=float(np.std(Rp)),sec=d['sec'],esec=d['esec'],noise=o[0][1],**{'b_'+k:v for k,v in o[0][0].items()},**{'c_'+k:v for k,v in o[1][0].items()})
        out=[a for a in out if int(a['tic'])!=tic]+[row]; pd.DataFrame(out).to_csv(f,index=False)
        print(f"{tic} ground {g*100:.2f}+-{eg*100:.2f}% share {row['share_image']:.2f}->{row['share']:.2f} | planet {row['planet']:.3f} cautious {row['cautious']:.3f} | "+' '.join(f'{k} {v:.0e}' for k,v in o[0][0].items() if k!='planet' and v>1e-3)+f" | Rp {row['Rp']:.2f}+-{row['eRp']:.2f}",flush=True)
    except Exception as e: print(tic,'FAILED',repr(e)[:200],flush=True)
print('GROUND DONE',time.strftime('%H:%M:%S'),flush=True)
