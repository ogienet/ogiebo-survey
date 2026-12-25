# fetch ZTF DR23 light curves for targets and neighbours within 45" by HTTP range requests
import sys, io, time, urllib.request, os, concurrent.futures as cf
import numpy as np, pandas as pd, pyarrow.parquet as pq, pyarrow as pa
from astropy_healpix import HEALPix
import astropy.units as u
sys.path.insert(0,'/home/claude/skeptic4/code')
from gaia_nb import T,B
BASE='https://ipac-irsa-ztf.s3.amazonaws.com/contributed/dr23/lc/hats/ztf_dr23_lc-hats/dataset/'
class R(io.RawIOBase):
    def __init__(s,url):
        s.url=url; s.pos=0; s.nb=0
        rq=urllib.request.Request(url,method='HEAD'); s.size=int(urllib.request.urlopen(rq,timeout=60).headers['Content-Length'])
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.pos
    def seek(s,o,w=0):
        s.pos={0:o,1:s.pos+o,2:s.size+o}[w]; return s.pos
    def read(s,n=-1):
        if n is None or n<0: n=s.size-s.pos
        if n<=0: return b''
        a=s.pos; b=min(s.size,a+n)-1
        for k in range(5):
            try:
                rq=urllib.request.Request(s.url,headers={'Range':f'bytes={a}-{b}'})
                d=urllib.request.urlopen(rq,timeout=120).read(); break
            except Exception as e: time.sleep(1.5); d=None
        if d is None: raise IOError('range')
        s.pos+=len(d); s.nb+=len(d); return d
    def readinto(s,bb):
        d=s.read(len(bb)); bb[:len(d)]=d; return len(d)
P=pd.read_csv(B+'ztf/partition_info.csv')
def npix(ra,dec):
    for o in sorted(P.Norder.unique()):
        h=HEALPix(nside=2**int(o),order='nested'); ip=int(h.lonlat_to_healpix(ra*u.deg,dec*u.deg))
        q=P[(P.Norder==o)&(P.Npix==ip)]
        if len(q): return int(o),int(q.Dir.iloc[0]),ip,int(q.num_rows.iloc[0])
def get(t):
    f=f"{B}ztf/{t['tic']}.pkl"
    if os.path.exists(f): return t['tic'],'have'
    t0=time.time(); ra=float(t['ra']); dec=float(t['dec'])
    try:
        n=npix(ra,dec)
        if n is None: return t['tic'],'no partition'
        o,D,ip,nr=n
        url=f"{BASE}Norder={o}/Dir={D}/Npix={ip}/part0.snappy.parquet"
        rf=R(url); F=pq.ParquetFile(pa.PythonFile(rf,mode='r'),pre_buffer=False)
        md=F.metadata; names=F.schema_arrow.names
        out=[]
        cd=np.cos(np.radians(dec)); rad=45/3600.
        ira=[i for i in range(md.num_columns) if md.schema.column(i).name=='objra'][0]
        ide=[i for i in range(md.num_columns) if md.schema.column(i).name=='objdec'][0]
        used=0
        for g in range(md.num_row_groups):
            rg=md.row_group(g); s1=rg.column(ira).statistics; s2=rg.column(ide).statistics
            if s1 is not None and s1.has_min_max and (s1.min>ra+rad/cd or s1.max<ra-rad/cd): continue
            if s2 is not None and s2.has_min_max and (s2.min>dec+rad or s2.max<dec-rad): continue
            c=F.read_row_group(g,columns=['objra','objdec']).to_pandas()
            sep=np.hypot((c.objra-ra)*cd,c.objdec-dec)
            k=np.where(sep<rad)[0]
            if not len(k): continue
            used+=1
            ks=set(k.tolist()); off=0
            for bt in F.iter_batches(batch_size=1024,row_groups=[g],use_threads=False):
                w=[i for i in range(bt.num_rows) if off+i in ks]
                if w: out.append(bt.take(pa.array(w)).to_pandas())
                off+=bt.num_rows
                if off>max(ks): break
        if not out: return t['tic'],'no objects',n,md.num_row_groups
        d=pd.concat(out); d['sep']=np.hypot((d.objra-ra)*cd,d.objdec-dec)*3600
        d.to_pickle(f)
        return t['tic'],n,'rg',md.num_row_groups,'used',used,'objs',len(d),'MB',round(rf.nb/1e6,1),round(time.time()-t0,1)
    except Exception as e:
        return t['tic'],'ERR',repr(e)[:200],round(time.time()-t0,1)
if __name__=='__main__':
    L=[t for t in T if len(sys.argv)<2 or t['tic'] in sys.argv[1:]]
    with cf.ThreadPoolExecutor(1) as ex:
        for r in ex.map(get,L): print(r,flush=True)
