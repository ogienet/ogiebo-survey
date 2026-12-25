import io, urllib.request, struct, sys, time
import pyarrow.parquet as pq
B='https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/'
def rget(u,a,b,tries=4):
    for k in range(tries):
        try:
            r=urllib.request.Request(u,headers={'Range':f'bytes={a}-{b}'}); return urllib.request.urlopen(r,timeout=90).read()
        except Exception as e:
            if k==tries-1: raise
            time.sleep(1+2*k)
class RF(io.RawIOBase):
    def __init__(s,u,size,tail=262144): s.u=u;s.size=size;s.p=0;s.n=0; s.t0=max(0,size-tail); s.t=rget(u,s.t0,size-1); s.n+=len(s.t)
    def seekable(s): return True
    def readable(s): return True
    def seek(s,o,w=0): s.p=o if w==0 else (s.p+o if w==1 else s.size+o); return s.p
    def tell(s): return s.p
    def read(s,n=-1):
        if n<0: n=s.size-s.p
        a,b=s.p,min(s.size,s.p+n); s.p=b
        if a>=b: return b''
        if a>=s.t0: return s.t[a-s.t0:b-s.t0]
        d=rget(s.u,a,b-1); s.n+=len(d); return d
if __name__=='__main__':
    f='data/region=000/sector_001/EpochPhotometry_000_001_001.parquet'; r=RF(B+f,225906003); t=time.time(); p=pq.ParquetFile(r); m=p.metadata; print(m); print(p.schema_arrow); print('footer read',r.n,time.time()-t)
    for g in list(range(min(3,m.num_row_groups))): 
        rg=m.row_group(g); print(g,rg.num_rows,rg.total_byte_size,[ (rg.column(i).path_in_schema,rg.column(i).statistics.min,rg.column(i).statistics.max) for i in range(rg.num_columns) if rg.column(i).path_in_schema=='source_id' and rg.column(i).statistics])
