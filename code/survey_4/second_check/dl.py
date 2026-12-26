# usage: dl.py tic:sec,sec,... tic:sec...   downloads 13x13 cutouts
import csv, json, urllib.request, time, sys, os, io, zipfile, concurrent.futures as cf
B='/home/claude/skeptic8/'
T={t['tic']:t for t in csv.DictReader(open(B+'targets_all.csv'))}
N=13
def get(a):
    tic,sec=a; t=T[tic]
    f=f"{B}cut/{tic}_s{sec:04d}.fits"
    if os.path.exists(f): return a,'have',0,0
    u=f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={t['ra']}&dec={t['dec']}&y={N}&x={N}&units=px&sector={sec}"
    t0=time.time(); err=''
    for k in range(3):
        try:
            b=urllib.request.urlopen(u,timeout=240).read()
            z=zipfile.ZipFile(io.BytesIO(b))
            n=[x for x in z.namelist() if x.endswith('.fits')]
            data=z.read(n[0])
            open(f+'.tmp','wb').write(data); os.replace(f+'.tmp',f)
            return a,n[0],len(data)/1e6,time.time()-t0
        except Exception as e:
            err=str(e)[:100]; time.sleep(2)
    return a,'ERR '+err,0,time.time()-t0
if __name__=='__main__':
    L=[]
    for s in sys.argv[2:]:
        tic,ss=s.split(':'); L+=[(tic,int(x)) for x in ss.split(',')]
    t0=time.time()
    with cf.ThreadPoolExecutor(int(sys.argv[1])) as ex:
        for r in ex.map(get,L): print(r,flush=True)
    print('total',time.time()-t0)
