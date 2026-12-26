import pandas as pd,numpy as np
from scipy.stats import chi2
pd.set_option('display.width',260,'display.max_columns',60)
O=[]
for b in ('np','np2'):
    F=pd.read_csv(f'/home/claude/{b}/work/final3.csv').set_index('tic'); T=pd.read_csv(f'/home/claude/{b}/work/finaltests.csv').drop_duplicates('tic',keep='last').set_index('tic'); S=pd.read_csv(f'/home/claude/{b}/work/shapetest.csv').drop_duplicates('tic',keep='last').set_index('tic'); W=pd.read_csv(f'/home/claude/{b}/work/twin2.csv').drop_duplicates('tic',keep='last').set_index('tic'); D=pd.read_csv(f'/home/claude/{b}/work/rvs_results.csv').drop_duplicates('tic',keep='last').set_index('tic')
    for t,r in F.iterrows():
        a=[];e=[]
        for k in ('A_g','A_r','A_i','A_G'):
            if np.isfinite(r[k]) and np.isfinite(r['e'+k]) and r['e'+k]>0: a.append(r[k]);e.append(r['e'+k])
        a=np.array(a);e=np.array(e); m=(a/e**2).sum()/(1/e**2).sum(); c=((a-m)**2/e**2).sum(); p=chi2.sf(c,len(a)-1) if len(a)>1 else np.nan
        # blue: g and BP; red: r, i, RP and TESS
        bl=[(r[k],r['e'+k]) for k in ('A_g','A_BP') if np.isfinite(r[k]) and np.isfinite(r['e'+k])]; rd=[(r[k],r['e'+k]) for k in ('A_r','A_i','A_RP') if np.isfinite(r[k]) and np.isfinite(r['e'+k])]
        f=lambda L:(sum(x/s**2 for x,s in L)/sum(1/s**2 for x,s in L),1/np.sqrt(sum(1/s**2 for x,s in L))) if L else (np.nan,np.nan)
        B,eB=f(bl);R,eR=f(rd); z=(B-R)/np.hypot(eB,eR); w=T.loc[t]
        O.append(dict(tic=t,b=b,onstar=r.onstar,relk=r.e_k/r.k,Rp=r.Rp,dshape=S.loc[t].dshape if t in S.index else np.nan,pcol=p,blue=B,eblue=eB,red=R,ered=eR,zBR=z,oe=w.oe_sig,sec=w.sec_sig,maxnull=w.maxnull,twin=W.loc[t].twin_best if t in W.index else np.nan,chi=r.chiT/r.nT,nt=r.nt,chi2t=r.chi2t))
X=pd.DataFrame(O); X.to_csv('tests.csv',index=False); print(X.round(3).to_string())
