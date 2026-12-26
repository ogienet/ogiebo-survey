import pandas as pd,numpy as np,re,glob
W=[]
for b,s in (('np','skeptic6'),('np2','skeptic8')):
    F=pd.read_csv(f'/home/claude/{b}/work/final3.csv').set_index('tic'); S=pd.read_csv(f'/home/claude/{s}/out/summary.csv').set_index('tic'); PH=pd.read_csv(f'/home/claude/{s}/out/phys.csv').drop_duplicates('tic',keep='last').set_index('tic'); N=pd.read_csv(f'/home/claude/{b}/work/finalists.csv').drop_duplicates('tic').set_index('tic')
    txt=''.join(open(f).read() for f in glob.glob(f'/home/claude/{s}/out/step2a*.txt')+glob.glob(f'/home/claude/{s}/out/phys_*.txt'))
    R={int(m[1]):(float(m[2]),float(m[3])) for m in re.finditer(r'TIC (\d+) given P=[\d.]+ -> mine ([\d.]+)\+-([\d.]+)',txt)}
    for t in F.index:
        if t not in S.index: continue
        r=F.loc[t]; q=S.loc[t]; p=PH.loc[t] if t in PH.index else None; mp,me=R.get(t,(np.nan,np.nan)); off=np.hypot(q.offE,q.offN)
        W.append(dict(tic=t,P=r.P,dP_sig=(mp-r.P)/np.hypot(me,r.eP),off=off,off_sig=np.hypot(q.offE/q.eE,q.offN/q.eN),k=r.k,k2=p.k if p is not None else np.nan,ratio=(p.k/r.k if p is not None else np.nan),oe=q.oesig,sec=q.sec,esec=q.esec,Rp=r.Rp))
D=pd.DataFrame(W); D.to_csv('/home/claude/s4/second.csv',index=False); print(D.round(3).to_string())
