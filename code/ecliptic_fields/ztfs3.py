import numpy as np, pandas as pd, urllib.request, io, os, time
import pyarrow.parquet as pq, pyarrow as pa
from astropy_healpix import HEALPix; import astropy.units as u
B='https://ipac-irsa-ztf.s3.amazonaws.com/contributed/dr23/lc/hats/ztf_dr23_lc-hats/'
class RF(io.RawIOBase):
    def __init__(s,url):
        s.url=url; s.pos=0; s.size=int(urllib.request.urlopen(urllib.request.Request(url,method='HEAD'),timeout=60).headers['Content-Length']); s.n=0
    def readable(s): return True
    def seekable(s): return True
    def seek(s,o,w=0): s.pos=o if w==0 else (s.pos+o if w==1 else s.size+o); return s.pos
    def tell(s): return s.pos
    def read(s,n=-1):
        if n<0: n=s.size-s.pos
        if n==0: return b''
        for k in range(5):
            try: b=urllib.request.urlopen(urllib.request.Request(s.url,headers={'Range':f'bytes={s.pos}-{s.pos+n-1}'}),timeout=90).read(); break
            except Exception as e: time.sleep(1+k)
        s.pos+=len(b); s.n+=len(b); return b
    def readinto(s,b): d=s.read(len(b)); b[:len(d)]=d; return len(d)
_part=None
def parts():
    global _part
    if _part is None: _part=pd.read_csv(io.BytesIO(urllib.request.urlopen(B+'partition_info.csv').read()))
    return _part
def find(ra,dec):
    p=parts()
    for o in sorted(p.Norder.unique(),reverse=True):
        h=HEALPix(nside=2**int(o),order='nested').lonlat_to_healpix(ra*u.deg,dec*u.deg)
        if ((p.Norder==o)&(p.Npix==h)).any(): return int(o),int(h)
def lc(ra,dec,rad=1.5,verbose=False):
    import re, urllib.parse
    o,h=find(ra,dec); pre=f'contributed/dr23/lc/hats/ztf_dr23_lc-hats/dataset/Norder={o}/Dir={h//10000*10000}/Npix={h}/'
    x=urllib.request.urlopen('https://ipac-irsa-ztf.s3.amazonaws.com/?'+urllib.parse.urlencode({'list-type':'2','prefix':pre}),timeout=60).read().decode(); ks=re.findall(r'<Key>(.*?)</Key>',x)
    out=[]
    for key in ks:
        if not key.endswith('.parquet'): continue
        f=RF('https://ipac-irsa-ztf.s3.amazonaws.com/'+urllib.parse.quote(key,safe='/=')); pf=pq.ParquetFile(f); names=pf.schema_arrow.names
        if verbose: print(key.split('/')[-1],f.size/1e6,'MB rowgroups',pf.num_row_groups,'rows',pf.metadata.num_rows,names)
        for g in range(pf.num_row_groups):
            rg=pf.metadata.row_group(g); st={rg.column(k).path_in_schema:rg.column(k).statistics for k in range(rg.num_columns)}
            if st.get('objra') is not None and st['objra'].has_min_max and not (st['objra'].min-0.01<=ra<=st['objra'].max+0.01): continue
            if st.get('objdec') is not None and st['objdec'].has_min_max and not (st['objdec'].min-0.01<=dec<=st['objdec'].max+0.01): continue
            t=pf.read_row_group(g,columns=['objra','objdec']).to_pandas(); d=np.hypot((t.objra-ra)*np.cos(np.radians(dec)),t.objdec-dec)*3600; k=np.where(d<rad)[0]
            if len(k)==0: continue
            ks_=set(k.tolist()); off=0; got=[]          # decode in small batches: whole row groups of the crowded-cadence northern fields do not fit in memory
            for bt in pf.iter_batches(batch_size=1024,row_groups=[g],use_threads=False):
                w=[i for i in range(bt.num_rows) if off+i in ks_]
                if w: got.append(bt.take(pa.array(w)).to_pandas())
                off+=bt.num_rows
                if off>max(ks_): break
            full=pd.concat(got,ignore_index=True); full['sep']=d.values[k]; out.append(full)
        if verbose: print('read',f.n/1e6,'MB of',f.size/1e6)
    return pd.concat(out,ignore_index=True) if out else None
