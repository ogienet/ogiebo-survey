# second check against our own fits, for the text: positions, periods, sizes
import pandas as pd,numpy as np,re,glob,sys; sys.path.insert(0,'/home/claude/v5'); from bases import B
W=[]
for b,(s,_) in B.items():
    F=pd.read_csv(f'/home/claude/{b}/work/final3.csv').set_index('tic'); S=pd.read_csv(f'/home/claude/{s}/out/summary.csv').set_index('tic'); PH=pd.read_csv(f'/home/claude/{s}/out/phys.csv').drop_duplicates('tic',keep='last').set_index('tic')
    txt=''.join(open(f).read() for f in glob.glob(f'/home/claude/{s}/out/step2a*.txt')+glob.glob(f'/home/claude/{s}/out/phys_*.txt'))
    R={int(m[1]):(float(m[2]),float(m[3])) for m in re.finditer(r'TIC (\d+) given P=[\d.]+ -> mine ([\d.]+)\+-([\d.]+)',txt)}
    C={int(m[1]):float(m[2]) for m in re.finditer(r'TIC (\d+) given P=.*?O-C chi2r [\d.]+->([\d.]+)',txt)}
    for t in F.index:
        if t not in S.index: continue
        r=F.loc[t]; q=S.loc[t]; p=PH.loc[t] if t in PH.index else None; mp,me=R.get(t,(np.nan,np.nan)); c=C.get(t,np.nan); me2=me*np.sqrt(max(1,c)) if np.isfinite(c) else me; off=np.hypot(q.offE,q.offN)
        W.append(dict(tic=t,base=b,P=r.P,dP=mp-r.P,dP_sig=(mp-r.P)/np.hypot(me,r.eP),dP_sig_scaled=(mp-r.P)/np.hypot(me2,r.eP),chi2r=c,off=off,off_sig=np.hypot(q.offE/q.eE,q.offN/q.eN),k=r.k,k2=p.k if p is not None else np.nan,ratio=(p.k/r.k if p is not None else np.nan),oe=q.oesig,sec=q.sec,esec=q.esec,Rp=r.Rp))
D=pd.DataFrame(W); D.to_csv('/home/claude/v5/second.csv',index=False); print(D.round(3).to_string())
