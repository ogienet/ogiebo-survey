# planet against a small star of the companion's size: the masses of Table 5 (tides and Gaia spectra, combined) plus the missing second eclipse measured in the third check
import sys; sys.path.insert(0,'/home/claude/v2'); import numpy as np, pandas as pd, glob, os
from names2 import NAME,ORDER,T
Mm=np.array([.075,.08,.085,.09,.10,.11,.13,.15,.17,.20,.25,.30,.40,.50,.60]); Rr=np.array([.097,.103,.108,.114,.126,.137,.159,.179,.198,.224,.267,.31,.385,.48,.58]); MTm=np.array([15.9,14.9,14.3,13.75,13.05,12.75,12.25,11.85,11.5,11.05,10.45,9.95,9.05,8.25,7.3])
fs=sorted([f for f in glob.glob('/home/claude/skeptic3/data*/small.csv')],key=os.path.getmtime); Q=pd.concat([pd.read_csv(f) for f in fs]).drop_duplicates('tic',keep='last').set_index('tic')
S2={}; R=[]
for t in ORDER:
    d=T.loc[t]; ms=float(np.interp(d.Rp/9.731,Rr,Mm)); MJ=ms*1047.6; mass=((MJ-d.M)**2-(1-d.M)**2)/d.eM**2
    if t in Q.index:
        q=Q.loc[t]; x=q.pred/100; x=x/(1-x); MT0=float(np.interp(q.m,Mm,MTm))+2.5*np.log10(x); y=10**(-.4*(np.interp(ms,Mm,MTm)-MT0)); p=100*y/(1+y); sec=((p-q.s)**2-q.s**2)/q.es**2
    else: p=np.nan; sec=np.nan
    c=mass+(sec if np.isfinite(sec) else 0); S2[t]=float(np.sign(c)*np.sqrt(abs(c))); R.append((NAME[t],round(d.Rp,2),round(MJ),round(d.M),round(d.eM),round(np.sign(mass)*np.sqrt(abs(mass)),1),None if not np.isfinite(sec) else round(p,3),None if t not in Q.index else (round(Q.loc[t].s,3),round(Q.loc[t].es,3)),None if not np.isfinite(sec) else round(sec,1),round(S2[t],1)))
if __name__=='__main__':
    from small import S
    print(pd.DataFrame(R,columns=['name','Rp','Mstar','M','eM','S_mass','sec_expected%','sec_seen','dchi2_sec','S_new']).assign(S_old=[S[t] for t in ORDER]).to_string())
