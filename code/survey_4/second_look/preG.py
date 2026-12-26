# ask Gaia for all remaining patches in one go, so that the image checks don't wait for the archive patch by patch
import sys; sys.path.insert(0,'/home/claude/deep'); from deepB import *
order=[x.split('/')[-1] for l in open(D+'all.sh') if l.startswith('for f in') for x in l.split(' in ')[1].split(';')[0].split()]; DEAD=dead(); seen=set(); todo={}
for w in order:
    if os.path.exists(D+f'G_{w}.csv'): seen|=set(pd.read_csv(D+f'G_{w}.csv').tic); continue
    a=pd.read_csv(D+f'A_{w}.csv'); a=a[a.ok].drop_duplicates('gaia'); a['listed']=listed(a); a=a[a.listed=='']; a=a[~a.tic.isin(DEAD)&~a.tic.isin(seen)].copy(); seen|=set(a.tic); todo[w]=a
ids=sorted(set(int(x) for a in todo.values() for x in a.gaia)); print(len(todo),'patches',len(ids),'stars',flush=True); C=[ids[i:i+120] for i in range(0,len(ids),120)]; t=time.time()
with cf.ThreadPoolExecutor(4) as ex: g=pd.concat(list(ex.map(gaia,C)),ignore_index=True).drop_duplicates('gaia')
print(len(g),'answers %.0f s'%(time.time()-t),flush=True)
for w,a in todo.items():
    if os.path.exists(D+f'G_{w}.csv'): continue
    f=a.merge(g,on='gaia',how='left'); f['why']=[cheap(r) for r in f.itertuples()]; f.to_csv(D+f'G_{w}.csv.t',index=False); os.replace(D+f'G_{w}.csv.t',D+f'G_{w}.csv')
n=sum((pd.read_csv(D+f'G_{w}.csv').why.isna()).sum() for w in todo); print('small enough and single:',n)
