import sys,time,os,pandas as pd; sys.path.insert(0,'/home/claude/night/chk/hub3/kit')
from cosmic import net
c=pd.read_csv('/home/claude/night/repo/candidates.csv'); O='/home/claude/lam/lamost_rows.csv'; D='/home/claude/lam/done.txt'; done=set(open(D).read().split()) if os.path.exists(D) else set(); t0=time.time()
for r in c.itertuples():
    if str(r.tic) in done: continue
    for a in range(3):
        try: x=net.vizier('V/156',r.ra_deg,r.dec_deg,3); break
        except Exception as e: x=None; err=repr(e)[:120]; time.sleep(4)
    if x is None: print(r.name,r.tic,'NOT READ',err,flush=True); continue
    for k,y in x.items():
        y=y.copy(); y.insert(0,'table',k); y.insert(0,'tic',r.tic); y.insert(0,'name',r.name); y.to_csv(O+'.'+k.split('/')[-1],mode='a',index=False,header=not os.path.exists(O+'.'+k.split('/')[-1]))
    open(D,'a').write(f'{r.tic}\n')
print('done',len(open(D).read().split()),'of',len(c),'%.0f s'%(time.time()-t0),flush=True)
