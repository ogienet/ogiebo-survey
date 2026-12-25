import sys; from vetlib import *; import zipfile, concurrent.futures as cf
def cut(a):
    tic,ra,dec,s=a; fn=f'tpf/{tic}_s{s:04d}.fits'
    if os.path.exists(fn): return tic,s,'have'
    err=''
    for k in range(3):
        try:
            b=urllib.request.urlopen(f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={dec}&y=15&x=15&units=px&sector={s}',timeout=250).read(); z=zipfile.ZipFile(io.BytesIO(b)); n=[x for x in z.namelist() if x.endswith('.fits')][0]; open(fn,'wb').write(z.read(n)); return tic,s,'ok'
        except Exception as e: err=repr(e)[:120]; time.sleep(3)
    return tic,s,err
def secs(ra,dec):
    for k in range(4):
        try: j=json.loads(urllib.request.urlopen(f'https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={ra}&dec={dec}&radius=0',timeout=90).read()); return sorted(set(int(x['sector']) for x in j['results']))
        except Exception as e: time.sleep(3)
    return []
if __name__=='__main__':
    a=pd.read_csv('work/stageA_flag.csv').set_index('tic'); jobs=[]
    for t in map(int,sys.argv[1:]):
        r=a.loc[t]; S=secs(r.ra,r.dec); print(t,S,flush=True); jobs+=[(t,r.ra,r.dec,s) for s in S]
    with cf.ThreadPoolExecutor(5) as ex: R=list(ex.map(cut,jobs))
    print([x for x in R if x[2] not in('ok','have')], len(R))
