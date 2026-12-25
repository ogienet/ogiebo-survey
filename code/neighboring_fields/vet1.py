# first-pass automatic cuts on the search output
# east copy: same cuts as the original (cmp/vet1.py.orig), but one field at a time, so memory stays at the size of the largest field.
# This is exact, because the crowded-period test only compares stars on the same CCD of the same field.
import pandas as pd, numpy as np, glob, sys
from collections import OrderedDict
fs=sorted(glob.glob('/home/claude/east/work/s00*-cam*.csv'))
def cuts(d):
    # periods shared by many stars on one CCD = contamination from a bright variable or an instrument effect
    d['ccdkey']=d.src+'-'+d.ccd.astype(int).astype(str)
    g=d
    bad=np.zeros(len(g),bool)
    for k,idx in g.groupby('ccdkey').indices.items():
        P=g.P.values[idx]; o=np.argsort(P); Ps=P[o]
        n=np.searchsorted(Ps,Ps*1.0012)-np.searchsorted(Ps,Ps*0.9988)
        lim=max(6,4*len(Ps)*0.0024/np.log(2.2/0.45))
        b=np.zeros(len(P),bool); b[o]=n>lim; bad[idx]=b
    g['crowdP']=bad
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
    ok=np.ones(len(g),bool); st=OrderedDict()
    for k,v in cut.items(): ok&=v.values; st[k]=(int(v.sum()),int(ok.sum()))
    return g[ok].copy(),len(g),st
L=[]; NR=NG=0; S=OrderedDict()
for f in fs:
    try: d=pd.read_csv(f,on_bad_lines='skip')
    except Exception as e: continue
    if not len(d): continue   # a file with only its header would turn the integer columns (Gaia numbers) into floats when joined
    for c in d.columns: d[c]=pd.to_numeric(d[c],errors='coerce')
    d=d.dropna(subset=['P','snr','depth']); NR+=len(d); d=d[d.snr>8].copy()
    if not len(d): continue
    d['src']=f.split('/')[-1][:-4]; c,n,st=cuts(d); NG+=n; del d
    for k,(a,b) in st.items(): x=S.get(k,(0,0)); S[k]=(x[0]+a,x[1]+b)
    if len(c): L.append(c)
print('rows with snr>6:',NR)
for k,(a,b) in S.items(): print(f'{k:8s} pass alone {a/NG:.3f}  cumulative {b}')
c=pd.concat(L,ignore_index=True); assert c.gaia.dtype==np.int64, 'Gaia numbers are not integers'
c=c.sort_values('snr',ascending=False)
c.to_csv('/home/claude/east/work/pass1.csv',index=False)
pd.set_option('display.width',260); pd.set_option('display.max_columns',50)
print(c[['src','ccd','tic','T','BP','RP','known','P','snr','sde','depth','dalt','durh','dodd','deven','dsec','esec','c1','c2','ntr','maxfrac']].head(int(sys.argv[1]) if len(sys.argv)>1 else 60).to_string())
