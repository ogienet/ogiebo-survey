
"""Gaia DR4 brightness histories read straight from ESA's bulk files (the archive itself answers slowly when busy)"""
import os, sys, io, re, time, json, urllib.request, threading, concurrent.futures as cf, numpy as np, pandas as pd, pyarrow.parquet as pq
N=os.path.dirname(os.path.abspath(__file__))+'/'; B='https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/'
COL=['source_id','transit_id','g_obs_time','g_flux','g_flux_error','bp_obs_time','bp_flux','bp_flux_error','rp_obs_time','rp_flux','rp_flux_error']
def rget(u,rg,t=120):
    for k in range(6):
        try: r=urllib.request.urlopen(urllib.request.Request(u,headers={'Range':'bytes='+rg}),timeout=t); return r.read(), r.headers.get('Content-Range')
        except Exception as e: err=e; time.sleep(1+2*k)
    raise err
def files():
    fn=N+'gaia_files.json'
    if not os.path.exists(fn):
        x=urllib.request.urlopen(B+'_MD5SUM.txt',timeout=300).read().decode(); D={}
        for m in re.findall(r'(data/region=(\w+)/\S+\.parquet)',x): D.setdefault(m[1],[]).append(m[0])
        json.dump({k:sorted(v) for k,v in D.items()},open(fn,'w'))
    return json.load(open(fn))
D=files(); FOOT={}; LK=threading.Lock()
class RF(io.RawIOBase):
    def __init__(s,u):
        s.u=u; s.t,cr=rget(u,'-60000'); s.size=int(cr.split('/')[1]); s.t0=s.size-len(s.t); s.p=0
    def seekable(s): return True
    def readable(s): return True
    def seek(s,o,w=0): s.p=o if w==0 else (s.p+o if w==1 else s.size+o); return s.p
    def tell(s): return s.p
    def read(s,n=-1):
        if n<0: n=s.size-s.p
        a,b=s.p,min(s.size,s.p+n); s.p=b
        if a>=b: return b''
        if a>=s.t0: return s.t[a-s.t0:b-s.t0]
        return rget(s.u,f'{a}-{b-1}')[0]
def foot(f):
    with LK:
        if f in FOOT: return FOOT[f]
    r=RF(B+f); m=pq.ParquetFile(r).metadata; j=[k for k in range(m.num_columns) if m.schema.column(k).name=='source_id'][0]; v=[(m.row_group(i).column(j).statistics.min,m.row_group(i).column(j).statistics.max) for i in range(m.num_row_groups)]
    with LK: FOOT[f]=v
    return v
def region(s):
    p=int(s)>>35; b=p>>24; d=[(p>>(2*(11-k)))&3 for k in range(12)]; base='0123456789AB'[b]; code=base+''.join(map(str,d))
    for n in range(len(code),0,-1):
        if code[:n] in D: return code[:n]
def grab(s):
    r=region(s)
    if r is None: return None
    v=D[r]; a,b=0,len(v)-1
    while a<b:
        m=(a+b)//2
        if foot(v[m])[-1][1]<s: a=m+1
        else: b=m
    g=[i for i,(x,y) in enumerate(foot(v[a])) if x<=s<=y]
    if not g: return None
    t=pq.ParquetFile(RF(B+v[a])).read_row_groups(g,columns=COL).to_pandas(); return t[t.source_id==s]
def one(s):
    s=int(s); fn=N+f'gaia/{s}.csv'
    if os.path.exists(fn) and os.path.getsize(fn)>200: return 1
    for k in range(3):
        try:
            d=grab(s); open(fn+'.t','w').write('' if d is None or not len(d) else d.to_csv(index=False)); os.replace(fn+'.t',fn); return int(d is not None and len(d)>0)
        except Exception as e: err=repr(e)[:120]; time.sleep(1+2*k)
    print(s,err,flush=True); return 0
def many(ids,n=10):
    os.makedirs(N+'gaia',exist_ok=True); ids=[int(x) for x in pd.Series(ids).dropna().astype('int64').unique()]
    with cf.ThreadPoolExecutor(n) as ex: return len(ids),sum(ex.map(one,ids))
if __name__=='__main__':
    for f in sys.argv[1:]: t=time.time(); b=pd.read_csv(N+f'B_{f}.csv'); print(f,many(b[b.okB==True].dr4),'%.0f s'%(time.time()-t),flush=True)
