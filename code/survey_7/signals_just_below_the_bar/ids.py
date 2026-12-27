import sys; sys.path.insert(0,'/home/claude/gbulk'); sys.path.insert(0,'/home/claude/night/chk/hub3/kit')
from catg import *; from cosmic import net
import warnings,json; warnings.filterwarnings('ignore')
R=json.load(open('/home/claude/nb/rows.json')); fix={}
for t in [t for t in R if R[t][1]=='cu']:
    v=R[t][0]; x=net.vizier('I/355/gaiadr3',float(v[2]),float(v[3]),4,cols=['Source','Gmag','RUWE'],tries=2,timeout=60); q=list(x.values())[0]; s=int(q.Source.iloc[0]); n=rows('nb',s,['source_id','dr3_source_id','angular_distance','magnitude_difference'],col='dr3_source_id').sort_values('angular_distance'); d=int(n.source_id.iloc[0]); g=rows('src',d,['source_id','teff','phot_g_mean_mag','ruwe'])
    print(t,'row',v[1],'DR3',s,'DR4',d,'same' if d==int(v[1]) else 'DIFFERENT',g.iloc[0].to_dict() if len(g) else 'none',flush=True); fix[t]=d
json.dump(fix,open('/home/claude/nb/fix.json','w'))
