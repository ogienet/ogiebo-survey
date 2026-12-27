import sys, urllib.request, time, os, concurrent.futures as cf
sys.path.insert(0,'/home/claude/skeptic34/code')
from gaia_nb import T,B
typ=sys.argv[1]
def get(t):
    f=f"{B}gaia/{t['tic']}_{typ}.dat"
    if os.path.exists(f): return t['tic'],'have'
    u=f"https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE={typ}&ID=Gaia+DR4+{t['gaia_dr4']}&RELEASE=Gaia+DR4&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_STANDARD"
    t0=time.time(); err=''
    for k in range(2):
        try:
            r=urllib.request.urlopen(u,timeout=200); b=r.read()
            open(f,'wb').write(b); return t['tic'],len(b),r.headers.get('Content-Type'),b[:60],round(time.time()-t0,1)
        except Exception as e:
            err=str(e)
            try: err+=' '+e.read().decode()[:300]
            except Exception: pass
            time.sleep(4)
    if typ=='EPOCH_PHOTOMETRY':
        import subprocess
        r=subprocess.run([sys.executable,'-c',"import sys; a=sys.argv; sys.argv=['x']; sys.path.insert(0,'/home/claude/gbulk'); import os; os.chdir('/home/claude/gbulk'); from fetch import grab; d=grab(int(a[1])); d.sort_values('g_obs_time').to_csv(a[2],index=False)",str(t['gaia_dr4']),f],capture_output=True,text=True)
        if os.path.exists(f): return t['tic'],os.path.getsize(f),'from the bulk files'
    return t['tic'],'ERR',err
with cf.ThreadPoolExecutor(3) as ex:
    for r in ex.map(get,T): print(r,flush=True)
