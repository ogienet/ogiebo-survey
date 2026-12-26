# the Gaia step for all remaining patches from ESA's bulk files (the archive's query service is down); same columns, same cuts
import sys; sys.path.insert(0,'/home/claude/deep'); from deepB import *
sys.path.insert(0,'/home/claude/gbulk'); import catg
order=[x.split('/')[-1] for l in open(D+'all.sh') if l.startswith('for f in') for x in l.split(' in ')[1].split(';')[0].split()]; DEAD=dead(); seen=set(); todo={}
for w in order:
    if os.path.exists(D+f'G_{w}.csv'): seen|=set(pd.read_csv(D+f'G_{w}.csv').tic); continue
    a=pd.read_csv(D+f'A_{w}.csv'); a=a[a.ok].drop_duplicates('gaia'); a['listed']=listed(a); a=a[a.listed=='']; a=a[~a.tic.isin(DEAD)&~a.tic.isin(seen)].copy(); seen|=set(a.tic); todo[w]=a
ids=sorted(set(int(x) for a in todo.values() for x in a.gaia)); print(len(todo),'patches',len(ids),'stars',flush=True); t=time.time()
g=catg.gaia(ids,nw=6,say=100); print(len(g),'answers %.0f s'%(time.time()-t),'without a DR4 match',int(g.dr4.isna().sum()),flush=True)
for w,a in todo.items():
    if os.path.exists(D+f'G_{w}.csv'): continue
    f=a.merge(g,on='gaia',how='left'); f['why']=[cheap(r) for r in f.itertuples()]; f.to_csv(D+f'G_{w}.csv.t',index=False); os.replace(D+f'G_{w}.csv.t',D+f'G_{w}.csv'); print(w,len(f),f.why.value_counts().to_dict(),flush=True)
