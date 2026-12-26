# neighbours within 3 arcmin and the full parameter rows of the targets, from ESA's bulk files (the archive's query service is down); same columns as step1.sh asked for
import sys,re,os,time,concurrent.futures as cf,pandas as pd; sys.path.insert(0,'/home/claude/gbulk'); import cat; from near import *
S='/home/claude/skeptic8/'; T_=pd.read_csv(S+'targets_all.csv',dtype={'gaia_dr4':'int64'}); cols=re.search(r'cols="([^"]+)"',open(S+'code/gaia_q.py').read())[1].split(',')
f=S+'gaia/neighbours.csv'; H=pd.read_csv(f,dtype={'source_id':'int64'}) if os.path.exists(f) else None; new=T_ if H is None else T_[~T_.tic.isin(H.tic)]
def one(r): q=near(r.ra,r.dec,180.,cols); q['tic']=int(r.tic); return q
with cf.ThreadPoolExecutor(4) as ex: Q=list(ex.map(one,new.itertuples()))
if Q: H=pd.concat(([H] if H is not None else [])+Q,ignore_index=True); H.to_csv(f,index=False)
print('neighbours',H.groupby('tic').size().to_dict(),flush=True)
cat.T['rvs']='All-source/AllSourceRvs/'; cat.F['rvs']=cat.files('rvs')
for t,name in (('xp','ap_xp'),('rvs','all_source_rvs')):
    fn=S+f'gaia/tab_{name}.csv'; old=pd.read_csv(fn,dtype={'source_id':'int64'}) if os.path.exists(fn) else None; ids=[int(x) for x in T_.gaia_dr4 if old is None or int(x) not in set(old.source_id)]
    if not ids: continue
    c=pq.ParquetFile(RF(B+cat.T[t]+cat.find(t,ids[0])[0])).schema_arrow.names
    with cf.ThreadPoolExecutor(4) as ex: R=list(ex.map(lambda s: rows(t,s,c),ids))
    d=pd.concat(([old] if old is not None else [])+[x for x in R if len(x)],ignore_index=True); d.to_csv(fn,index=False); print(name,d.shape,flush=True)
print('PREP DONE')
