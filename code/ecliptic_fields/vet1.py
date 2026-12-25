# first-pass automatic cuts on the search output
import pandas as pd, numpy as np, glob, sys
from collections import Counter
fs=sorted(glob.glob('/home/claude/belt/work/s00*-cam*.csv'))
L=[]
for f in fs:
    try: d=pd.read_csv(f,on_bad_lines='skip')
    except Exception as e: continue
    d['src']=f.split('/')[-1][:-4]; L.append(d)
d=pd.concat(L,ignore_index=True)
for c in d.columns:
    if c!='src': d[c]=pd.to_numeric(d[c],errors='coerce')
d=d.dropna(subset=['P','snr','depth'])
print('rows with snr>6:',len(d))
# periods shared by many stars on one CCD = contamination from a bright variable or an instrument effect
d['ccdkey']=d.src+'-'+d.ccd.astype(int).astype(str)
g=d[(d.snr>8)].copy()
bad=np.zeros(len(g),bool)
for k,idx in g.groupby('ccdkey').indices.items():
    P=g.P.values[idx]; o=np.argsort(P); Ps=P[o]
    n=np.searchsorted(Ps,Ps*1.0012)-np.searchsorted(Ps,Ps*0.9988)
    lim=max(6,4*len(Ps)*0.0024/np.log(2.2/0.45))
    b=np.zeros(len(P),bool); b[o]=n>lim; bad[idx]=b
g['crowdP']=bad
edepth=g.edepth
odd=np.abs(g.dodd-g.deven); eodd=np.hypot(g.eodd,g.eeven)
rat=g.dalt/g.depth
cut={
 'depth':(g.depth>0.0025)&(g.depth<0.045),
 'snr':(g.snr>8.5)&(g.sde>6.0),
 'crowdP':~g.crowdP,
 'twophot':(rat.isna())|((rat>0.5)&(rat<1.7)),
 'oddeven':(odd<3.2*eodd)|(odd<0.12*g.depth),
 'second':(g.dsec<4*g.esec)|(g.dsec<0.1*g.depth),
 'dur':(g.durh>0.7)&(g.durh<4.2),
 'ntr':(g.ntr>=6)&(g.maxfrac<0.4),
 'ell':(np.abs(g.c2)<0.12*g.depth)|(np.abs(g.c2)<3*g.edepth*0.5),
 'sin':(np.hypot(g.c1,g.s1)<0.35*g.depth)|(np.hypot(g.c1,g.s1)<3*g.edepth*0.6),
}
ok=np.ones(len(g),bool)
for k,v in cut.items():
    ok&=v.values; print(f'{k:8s} pass alone {v.mean():.3f}  cumulative {ok.sum()}')
c=g[ok].sort_values('snr',ascending=False)
c.to_csv('/home/claude/belt/work/pass1.csv',index=False)
pd.set_option('display.width',260); pd.set_option('display.max_columns',50)
print(c[['src','ccd','tic','T','BP','RP','known','P','snr','sde','depth','dalt','durh','dodd','deven','dsec','esec','c1','c2','ntr','maxfrac']].head(int(sys.argv[1]) if len(sys.argv)>1 else 60).to_string())
