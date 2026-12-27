# are the DR4 numbers right in all rows that went from the cloud's first survey to the odds program?
import sys; sys.path.insert(0,'/home/claude/gbulk'); sys.path.insert(0,'/home/claude/night/chk/hub3/kit')
from catg import *; from cosmic import net
import warnings,json,concurrent.futures as cf; warnings.filterwarnings('ignore')
C={}
for f in ('cu_rows.txt','cu7_rows.txt','cu9_rows.txt'):
    for l in open('/home/claude/s6/'+f):
        v=l.split()
        if v and v[0].isdigit(): C[int(v[0])]=v
def one(t):
    v=C[t]; T0=float(v[4]); tf=float(v[10]) if v[10]!='.' else float('nan')
    try:
        g=rows('src',int(v[1]),['source_id','teff','phot_g_mean_mag'])
        if len(g) and pd.notna(g.teff.iloc[0]) and abs(g.teff.iloc[0]-tf)<3: return t,'ok',v[1],None
        x=net.vizier('I/355/gaiadr3',float(v[2]),float(v[3]),4,cols=['Source','Gmag'],tries=2,timeout=60); q=list(x.values())[0]; q=q[(q.Gmag-T0-.6).abs()<1.2]; s=int(q.Source.iloc[0]) if len(q) else 0
        n=rows('nb',s,['source_id','dr3_source_id','angular_distance'],col='dr3_source_id').sort_values('angular_distance') if s else []; d=int(n.source_id.iloc[0]) if len(n) else 0; h=rows('src',d,['source_id','teff']) if d else []
        return t,'WRONG',v[1],d,'row teff',tf,'found teff',round(float(h.teff.iloc[0]),1) if len(h) else None,'row id gives',None if not len(g) else (round(float(g.teff.iloc[0]),0) if pd.notna(g.teff.iloc[0]) else 'no teff',round(float(g.phot_g_mean_mag.iloc[0]),2))
    except Exception as e: return t,'ERR',repr(e)[:120]
print(len(C))
with cf.ThreadPoolExecutor(3) as ex: R=list(ex.map(one,sorted(C)))
print('ok',sum(r[1]=='ok' for r in R)); print('\n'.join(str(r) for r in R if r[1]!='ok'))
