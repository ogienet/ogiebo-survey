# fetch Gaia's epoch spectra from ESA's data server, three at a time and patiently; one zip per star
import sys,os,time,urllib.request,urllib.parse,concurrent.futures as cf,pandas as pd
F=pd.read_csv('work/dr4.csv',dtype={'dr4':'int64'}).set_index('tic').dr4
def one(a):
    t,typ=a; fn=f'work/rvs_{t}.zip' if typ=='EPOCH_SPECTRUM_RVS' else f'work/par_{t}.csv'
    if os.path.exists(fn): return t,typ,'have'
    u='https://gea.esac.esa.int/data-server/data?'+urllib.parse.urlencode({'RETRIEVAL_TYPE':typ,'ID':f'Gaia DR4 {int(F.loc[t])}','RELEASE':'Gaia DR4','FORMAT':'csv','DATA_STRUCTURE':'DATAMODEL_STANDARD'}); err=''
    for k in range(6):
        t0=time.time()
        try:
            b=urllib.request.urlopen(u,timeout=300).read()
            if typ=='EPOCH_SPECTRUM_RVS' and b[:2]!=b'PK':
                err='empty or odd answer: '+str(b[:80]); time.sleep(8+8*k); continue
            open(fn+'.t','wb').write(b); os.replace(fn+'.t',fn); return t,typ,len(b),round(time.time()-t0)
        except Exception as e: err=repr(e)[:100]; time.sleep(5+5*k)
    return t,typ,'ERR',err
ids=[int(x) for x in sys.argv[1:]]; J=[(t,'EPOCH_SPECTRUM_RVS') for t in ids]
with cf.ThreadPoolExecutor(3) as ex:
    for r in ex.map(one,J): print(time.strftime('%H:%M:%S'),*r,flush=True)
