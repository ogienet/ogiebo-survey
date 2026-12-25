# every single clean dip: how many fall below 2 sigma, and how many noise alone predicts
import pandas as pd, numpy as np, glob, sys; from scipy.stats import norm; sys.path.insert(0,'/home/claude/v2')
from names2 import ORDER
D=pd.concat([pd.read_csv(f) for f in sorted(glob.glob('/home/claude/skeptic3/dips_*.csv'))]).drop_duplicates(['tic','sector','epoch_n'],keep='last'); D=D[D.enough_clean_data.astype(str).str.lower().eq('true')&(D.depth_err_pct>0)]
def st(d):
    w=1/d.depth_err_pct**2; m=(w*d.depth_pct).sum()/w.sum(); return len(d),int((d.depth_pct/d.depth_err_pct<2).sum()),norm.cdf(2-m/d.depth_err_pct).sum()
A={t:st(g) for t,g in D.groupby('tic')}; use=[t for t in ORDER if t in A]; n=sum(A[t][0] for t in use); low=sum(A[t][1] for t in use); exp=int(round(sum(A[t][2] for t in use)))
if __name__=='__main__':
    print('stars',len(use),'dips',n,'low',low,'expected',exp); f=[t for t in A]; 
    for t in f: 
        if A[t][1]-A[t][2]>3*np.sqrt(A[t][2]+0.5): print('more low dips than expected:',t,A[t])
    a=pd.read_csv('/home/claude/skeptic3/dips_all23.csv'); print('all 23 incl. retired:',sum(A[t][0] for t in a.tic.unique()),sum(A[t][1] for t in a.tic.unique()),round(sum(A[t][2] for t in a.tic.unique()),1))
