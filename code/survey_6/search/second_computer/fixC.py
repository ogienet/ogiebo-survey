"""stage C again for a patch whose Gaia DR4 numbers had been rounded (one star without a DR4 match had turned the column into decimals): right numbers from the DR3 numbers, new folder, same programs. usage: fixC.py source_folder field new_folder"""
import os,sys,shutil,subprocess,time,glob,pandas as pd,numpy as np
CC=os.path.dirname(os.path.abspath(__file__)); src,w,new=sys.argv[1:4]; S=CC+'/'+src+'/'; N2=CC+'/'+new+'/'; os.makedirs(N2,exist_ok=True); sys.path.insert(0,S); os.environ['OMP_NUM_THREADS']='1'
from vet2 import tap
b=pd.read_csv(S+f'B_{w}.csv',dtype={'gaia':'int64','tic':'int64'}); old=b.dr4.copy(); M=[]; ids=[int(x) for x in b.gaia.unique()]
for i in range(0,len(ids),150): M.append(tap(f"SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({','.join(map(str,ids[i:i+150]))})"))
m=pd.concat(M,ignore_index=True); m['ok']=m.probable_match.astype(str).str.lower().isin(['true','t','1']); m=m.sort_values(['dr3_source_id','ok','angular_distance'],ascending=[True,False,True]).drop_duplicates('dr3_source_id'); d=dict(zip(m.dr3_source_id.astype('int64'),m.source_id.astype('int64')))
b=b[b.gaia.isin(d)].copy(); b['dr4']=[d[int(x)] for x in b.gaia]; o=[int(x) for x in old[b.index]]; print(len(b),'stars; numbers that had been wrong:',sum(int(x)!=y for x,y in zip(b.dr4,o)),'| of those that go on:',sum((int(x)!=y) and bool(k) for x,y,k in zip(b.dr4,o,b.okB)),flush=True)
b.to_csv(N2+f'B_{w}.csv',index=False)
for f in glob.glob(S+'*.py')+glob.glob(CC+'/north5/*.py'):
    if not os.path.exists(N2+os.path.basename(f)): shutil.copy(f,N2)
for f in ('judged_before.txt','known_periods.csv','gunz','gaia_files.json','known_tics.txt'):
    for q in (S+f,CC+'/north5/'+f,CC+'/north/'+f):
        if os.path.exists(q) and not os.path.lexists(N2+f): shutil.copy2(q,N2+f)
for x in ('gaia','ztf','cut','distutils'):
    if not os.path.lexists(N2+x): os.symlink(CC+'/north/'+x,N2+x)
f=f"{int(w[1:5])}-{w[-1]}"; py=sys.executable
P=[subprocess.Popen([py,'-u',N2+'runC5.py','4',f],stdout=open(N2+'log_C.txt','a'),stderr=subprocess.STDOUT,cwd=CC),subprocess.Popen([py,'-u',CC+'/runZ2.py',N2,'8',f],stdout=open(N2+'log_Z.txt','a'),stderr=subprocess.STDOUT,cwd=CC)]
while any(p.poll() is None for p in P): time.sleep(5)
print(open(N2+'log_C.txt').read()[-700:]); print(open(N2+'log_Z.txt').read()[-1500:]); print('FIXED',src,w)
