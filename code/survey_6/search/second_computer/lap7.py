"""signals of the ten laptop patches that pass every rule: one short line each. usage: lap6.py [new]"""
import os,sys,glob,pandas as pd,numpy as np
CC=os.path.dirname(os.path.abspath(__file__)); F=os.environ.get('LAPDIR',CC+'/north3_fix/')
def load():
    L=[pd.read_csv(f,dtype={'dr4':'int64','gaia':'int64'}).assign(field=os.path.basename(f)[2:-4]) for f in sorted(glob.glob(F+'C_s*.csv')) if os.path.getsize(f)>50]
    r=pd.concat(L,ignore_index=True); return r[(r.bad.fillna('')=='')].drop_duplicates('tic')
if __name__=='__main__':
    r=load(); s=F+'sent6.txt'; old=set(open(s).read().split()) if os.path.exists(s) else set()
    n=r[~r.tic.astype(str).isin(old)] if 'new' in sys.argv else r
    for q in n.itertuples(): print(int(q.tic),int(q.dr4),'%.6f %.6f %.3f %.6f %.6f %.3f %.6f'%(q.ra,q.dec,q.T,q.P,q.t0,q.dur*24,q.depth),q.field[1:5].lstrip('0')+'-'+q.field[-1],'%.2f %.1f'%(q.Rpj,q.onstar))
    if 'new' in sys.argv: open(s,'w').write(' '.join(sorted(old|set(n.tic.astype(str)))))
