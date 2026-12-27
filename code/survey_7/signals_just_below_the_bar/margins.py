"""third check in one line per star: hidden-pair margin (half and two thirds), small star, two similar stars, single dips, second dip, light share"""
import pandas as pd,re,os,sys,numpy as np
for n in map(int,sys.argv[1:]):
    s=f'/home/claude/skeptic{2*n+3}/data/'
    if not os.path.exists(s+'fine.csv'): print('np',n,'not done'); continue
    f=pd.read_csv(s+'fine.csv'); rd=lambda x:pd.read_csv(s+x).drop_duplicates('tic',keep='last').set_index('tic') if os.path.exists(s+x) else pd.DataFrame()
    sm,sh,si,tw=rd('small.csv'),rd('share.csv'),rd('single2.csv'),(pd.read_csv(s+'twin3.csv').groupby('tic').tot.min() if os.path.exists(s+'twin3.csv') else {})
    f6=pd.read_csv(s+'fine67.csv').groupby('tic').tot2.min() if os.path.exists(s+'fine67.csv') else {}
    for t,g in f.groupby('tic'):
        b=g.loc[g.tot2.idxmin()]; q=sm.loc[t] if t in sm.index else None; z=si.loc[t] if t in si.index else None
        print(f"np{n} {t} hidden {b.tot2:.1f} (share {b.fT:.2f} body {b.Rc:.2f} RJ mass {b.MB:.2f}) 2/3 {f6[t] if t in f6 else np.nan:.1f} | small star {np.sign(q.tot)*abs(q.tot)**.5 if q is not None else np.nan:.1f}s Rp {q.Rp if q is not None else np.nan:.2f} second {q.s if q is not None else np.nan:.4f}+-{q.es if q is not None else np.nan:.4f} | twin {tw[t] if t in tw else np.nan:.1f} | dips {int(z.n) if z is not None else 0} low {int(z.n2) if z is not None else 0} exp {z.exp2 if z is not None else np.nan:.1f} | share {sh.c15[t] if t in sh.index else np.nan:.2f}")
