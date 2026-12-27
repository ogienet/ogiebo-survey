"""who else has the star? asks the memory of the Survey checker (all tables on Zenodo since December 1, 2026 that were read, papers read whole, volunteers' forums, Knowles's list): seen9.py lines.txt (tic dr4 ra dec ...)"""
import sys,gzip,json,warnings; warnings.filterwarnings('ignore'); H='/home/claude/night/chk/hub3/'; sys.path.insert(0,H+'kit')
import pandas as pd,numpy as np; from cosmic import deposits
L=[l.split() for l in open(sys.argv[1]) if l.strip()]; q=pd.DataFrame([dict(name=v[0],ids=f'TIC {v[0]} Gaia {v[1]}',ra=float(v[2]),dec=float(v[3])) for v in L]).drop_duplicates('name')
X=deposits.Index(H+'data/deposits.npz'); m=X.match(q); day=[v[0] for v in X.rec.values()]; print('deposits read',len(X.rec),'from',min(day),'to',max(day),'| files',len(X.files),'| numbers',sum(len(a[0]) for a in X.N))
W=json.loads(gzip.open(H+'data/works.json.gz').read().decode()); F=json.loads(gzip.open(H+'data/forum.json.gz').read().decode())
def walk(o,want,path='',out=None):
    out=[] if out is None else out
    if isinstance(o,dict):
        for k,v in o.items():
            if str(k) in want: out.append((str(k),path))
            walk(v,want,path+'/'+str(k)[:60],out)
    elif isinstance(o,list):
        for i,v in enumerate(o): walk(v,want,path+f'[{i}]',out)
    else:
        s=str(o)
        if s in want: out.append((s,path))
    return out
want={v[0] for v in L}|{v[1] for v in L}; w=walk(W,want); f=walk(F,want)
c=pd.read_csv(H+'board/claimed.csv',dtype={'tic':str}); from collections import defaultdict; O=defaultdict(list)
for r in m.itertuples(): O[r.ours].append(f'{r.day[:10]} {r.who[:40]} | {r.title[:70]} | {r.how} | {r.where} | {r.url}')
for v in L:
    k=c[(c.tic==v[0])|((np.hypot((c.ra-float(v[2]))*np.cos(np.radians(float(v[3]))),c.dec-float(v[3]))*3600)<8)]
    e=O.get(v[0],[])+[f'papers: {p}' for s,p in w if s in v[:2]]+[f'forum: {p}' for s,p in f if s in v[:2]]+[f'Knowles list: TIC {r.tic} | {r.ours}' for r in k.itertuples()]
    print(v[0],'P',v[5] if len(v)>5 else '','|',('\n    '+'\n    '.join(e)) if e else 'nothing')
