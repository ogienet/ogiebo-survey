import sys; sys.path.insert(0,'/home/claude/gbulk'); sys.path.insert(0,'/home/claude/night/chk/hub3/kit')
from catg import *; from cosmic import net
import warnings,json; warnings.filterwarnings('ignore')
L={int(l.split()[0]):l.split() for l in open('/home/claude/s5/lap/m.txt') if l.strip()}
o=pd.read_csv('/home/claude/laptop6.csv',dtype={'gaia':'int64','dr4':'int64'}).drop_duplicates('tic',keep='last').set_index('tic'); near=json.load(open('order.json'))
W=[(t,L[t][2],L[t][3],int(L[t][1])) for t in L]+[(t,o.ra[t],o.dec[t],int(o.dr4[t])) for t in near if t in o.index and t not in L and not o.ruwe[t]==o.ruwe[t]]
f=pd.read_csv('/home/claude/np5/work/finalists.csv').set_index('tic'); W+=[(t,f.ra[t],f.dec[t],int(f.dr4[t])) for t in near if t in f.index and not f.ruwe[t]==f.ruwe[t]]
for t,ra,dec,old in W:
    x=net.vizier('I/355/gaiadr3',float(ra),float(dec),4,cols=['Source','Plx','Gmag','RUWE','IPDfmp'],tries=2,timeout=60); q=list(x.values())[0]; s=int(q.Source.iloc[0]); n=rows('nb',s,['source_id','dr3_source_id','angular_distance','magnitude_difference'],col='dr3_source_id').sort_values('angular_distance'); d=int(n.source_id.iloc[0]); g=rows('src',d,['source_id','teff','phot_g_mean_mag','ruwe'])
    print(t,'row',old,'DR4',d,'same' if d==old else 'DIFFERENT','| DR3 G',q.Gmag.iloc[0],'RUWE',q.RUWE.iloc[0],'IPD',q.IPDfmp.iloc[0],'| DR4',{k:round(float(v),2) for k,v in g.iloc[0].to_dict().items() if k!='source_id'} if len(g) else 'none',flush=True)
