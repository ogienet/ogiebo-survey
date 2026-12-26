# tables of one batch for the full checks. usage: mk6.py folder tic tic ...   (rows come from the cloud search, or from laptop6.csv for finds of the laptop)
import sys,os,pandas as pd
N='/home/claude/'+sys.argv[1]+'/work/'; ids=[int(x) for x in sys.argv[2:]]; f=pd.read_csv('/home/claude/np5/work/finalists.csv',dtype={'gaia':'int64','dr4':'int64'})
p='/home/claude/laptop6.csv'
if os.path.exists(p): f=pd.concat([f,pd.read_csv(p,dtype={'gaia':'int64','dr4':'int64'})],ignore_index=True)
f=f[f.tic.isin(ids)].drop_duplicates('tic',keep='last'); assert len(f)==len(ids),set(ids)-set(f.tic)
f['field']=f.field.fillna(f.src); f['durh']=f.dur*24; f.to_csv(N+'finalists.csv',index=False); f[['tic','P','t0','dur']].to_csv(N+'gauntlet.csv',index=False)
for n in ('dr4.csv','ids2.csv'): f[['tic','dr4']].to_csv(N+n,index=False)
f[['tic','dr4','ra','dec','T','field','dur','P','t0','depth','gaia','known','src','durh']].to_csv(N+'stageA_flag.csv',index=False); print(f[['tic','dr4','ra','dec','T','field','P','t0','durh','depth']].to_string())
for t in ids:
    z=f'/home/claude/np5/work/rvs_{t}.zip'
    if os.path.exists(z) and not os.path.exists(N+f'rvs_{t}.zip'): os.symlink(z,N+f'rvs_{t}.zip')
for n in ('rvs_results.csv','twin2.csv'):
    d=pd.read_csv('/home/claude/np5/work/'+n); d=d[d.tic.isin(ids)]
    if len(d): d.to_csv(N+n,index=False)
