# one star's Gaia DR4 epoch photometry straight from the bulk files (page index -> only the pages needed); writes the same CSV the archive would send, under the cache name the pipeline expects
from idx import *; import numpy as np, hashlib, urllib.parse, os, sys, pickle, datafusion as df_, warnings; from datafusion.object_store import Http
REG=pd.read_csv('/home/claude/gbulk/regions.csv').sort_values('lo'); FC='/home/claude/gbulk/foot.pkl'; FT=pickle.load(open(FC,'rb')) if os.path.exists(FC) else {}
ctx=df_.SessionContext(df_.SessionConfig().with_target_partitions(1).set('datafusion.execution.parquet.pushdown_filters','true').set('datafusion.execution.parquet.enable_page_index','true').set('datafusion.execution.parquet.metadata_size_hint','65536')); ctx.register_object_store('https://',Http('https://cdn.gea.esac.esa.int'),'cdn.gea.esac.esa.int')
def rng_of(fs):
    if fs[0] not in FT: FT[fs[0]]=first(fs)
    return FT[fs[0]]
def where(sid):
    i=np.searchsorted(REG.lo.values,sid,side='right')-1
    if i<0 or sid>REG.hi.values[i]: return None
    v=sorted(D[REG.region.values[i]]); a,b=0,len(v)-1
    while a<b:
        m=(a+b)//2
        if rng_of(v[m])[1]<sid: a=m+1
        else: b=m
    r=rng_of(v[a]); return v[a][0] if r[0]<=sid<=r[1] else None
def grab(sid):
    f=where(sid)
    if f is None: return None
    d=ctx.read_parquet(B+f).filter(df_.col('source_id')==df_.lit(int(sid))).to_pandas(); return d
def cachename(sid,CD):
    u='https://gea.esac.esa.int/data-server/data?'+urllib.parse.urlencode({'RETRIEVAL_TYPE':'EPOCH_PHOTOMETRY','ID':f'Gaia DR4 {int(sid)}','RELEASE':'Gaia DR4','FORMAT':'csv','DATA_STRUCTURE':'DATAMODEL_STANDARD'}); return f'{CD}/{hashlib.md5(u.encode()).hexdigest()}'
