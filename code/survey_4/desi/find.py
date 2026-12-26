import sys,urllib.request,urllib.parse,time,concurrent.futures as cf; sys.path.insert(0,'/home/claude/s4'); import pandas as pd, mk4 as M
o=pd.read_csv('/home/claude/merge/pkg_v2/data/candidates.csv'); S=[(r['name'],int(r.tic),r.ra_deg,r.dec_deg) for _,r in o.iterrows()]+[(M.NAME[t],t,M.T.ra[t],M.T.dec[t]) for t in M.ORDER]
q=pd.read_csv('/home/claude/skychk/stars.csv'); S+=[('open',int(r.tic),r.ra,r.dec) for r in q.itertuples() if int(r.tic) not in M.NUM]
def one(s):
    n,t,ra,de=s; u='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=V/161/zcatdr1&-c='+urllib.parse.quote(f'{ra:.6f} {de:+.6f}')+'&-c.rs=2.5&-out.max=20&-out=TargetID,Survey,Prog,Healpix,z,e_z,Obs,b_MJD,B_MJD,COADD_EXP,SubType'
    for k in range(4):
        try: b=urllib.request.urlopen(u,timeout=90).read().decode(); return n,t,[l.split('\t') for l in b.split('\n') if l and l[0].isdigit()]
        except Exception as e: err=repr(e)[:80]; time.sleep(3)
    return n,t,err
with cf.ThreadPoolExecutor(5) as ex:
    for n,t,r in ex.map(one,S):
        if r: print(n,t,r if isinstance(r,str) else [[x.strip() for x in y] for y in r],flush=True)
print('asked',len(S))
