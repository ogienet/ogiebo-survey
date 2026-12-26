# tables of all new passing stars (cloud's second look, and the laptop's numbers as typed) for the spectra and measuring steps; exact DR4 numbers by position
import sys,os,pandas as pd,numpy as np,glob,concurrent.futures as cf; sys.path.insert(0,'/home/claude/gbulk'); from near import near
own=set(pd.read_csv('/home/claude/merge/pkg_v2/data/candidates.csv').tic); C=[]
for f in sorted(glob.glob('/home/claude/deep/C_*.csv')):
    try: c=pd.read_csv(f)
    except Exception: continue
    if len(c)==0 or 'bad' not in c: continue
    c=c[c.bad.isna()|(c.bad=='')].copy(); c['field']=f.split('/')[-1][2:-4]; c['set']='cloud'; C.append(c)
C=pd.concat(C,ignore_index=True).drop_duplicates('tic')
L=pd.read_csv('/home/claude/newpass/laptop1.txt',sep=r'\s+',header=None,names='tic P t0 T ra dec depth Rpj onstar set'.split()).drop_duplicates('tic',keep='last'); G=pd.read_csv('laptop_gaia.txt',sep=r'\s+',header=None,names='tic dr4 dur mfl rfl teff logg rv erv'.split(),dtype={'dr4':'int64'}).drop_duplicates('tic',keep='last')
L=G.merge(L,on='tic',how='left'); assert L.P.notna().all(),L[L.P.isna()].tic.tolist()
A=pd.concat([C[~C.tic.isin(L.tic)],L],ignore_index=True); A=A[~A.tic.isin(own)].reset_index(drop=True); fn='work/ids2.csv'; K=dict(pd.read_csv(fn,dtype='int64').values.tolist()) if os.path.exists(fn) else {}
def one(r):
    q=near(r.ra,r.dec,6.,['source_id','ra','dec']); q=q.sort_values('sep'); s=int(q.source_id.iloc[0]); assert q.sep.iloc[0]<1.5 and abs(s-int(r.dr4))<2000,(r.tic,q.head(3).values.tolist()); return int(r.tic),s
with cf.ThreadPoolExecutor(6) as ex: K.update(dict(ex.map(one,[r for r in A.itertuples() if int(r.tic) not in K])))
pd.DataFrame(list(K.items()),columns=['tic','dr4']).to_csv(fn,index=False); A['dr4']=[K[int(t)] for t in A.tic]; A['period']=A.P; A['durh']=A.dur*24
A.to_csv('work/finalists.csv',index=False); A[['tic','P','t0','dur']].to_csv('work/gauntlet.csv',index=False); A[['tic','dr4']].to_csv('work/dr4.csv',index=False); print(len(A),'stars'); print(' '.join(str(t) for t in A.tic))
