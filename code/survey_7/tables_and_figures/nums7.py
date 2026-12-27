"""numbers of Survey VII that come from the search logs on the laptop (second search) and from the star check"""
import json,os,pandas as pd,numpy as np
PASS2=json.load(open('/home/claude/p7/pass2.json')) if os.path.exists('/home/claude/p7/pass2.json') else None   # one row per camera field, made on the laptop
KN='https://doi.org/10.5281/zenodo.25672450'; ROTH='https://arxiv.org/abs/2604.18579'; SDAI='https://doi.org/10.5281/zenodo.25315937'
def starcheck(new=None):
    d=pd.read_csv('/home/claude/lam/star120.csv'); n=d['name'].str[7:].astype(int); out=dict(all=len(d),left=[19,51,66,91],none=[102]); q=d[~n.isin(out['left']+out['none'])&d.ratio.notna()].assign(n=n)
    if new is not None and len(new): q=pd.concat([q,new])
    r=q.ratio; far=q[(r-1).abs()>.10]; out.update(n=len(q),median=float(r.median()),scatter=float(1.4826*(r-r.median()).abs().median()),std=float(r.std()),within=int(((r-1).abs()<=.10).sum()),far=[(int(a),float(b)) for a,b in zip(far.n,far.ratio)])
    l=pd.read_csv('/home/claude/lam/star_lamost.csv'); out.update(lam=len(l),dT=float(l.dT.median()),dlg=float(l.dlg.median()),slg=float(l.dlg.std()),cool=[(int(a[7:]),float(b)) for a,b in zip(l['name'],l.dT) if b<-200]); return out
def newstars(O):
    """the same check for the new candidates (new2m.csv, made by star7.py)"""
    p='/home/claude/p7/new2m.csv'; d=pd.read_csv('/home/claude/lam/star120.csv'); cool=d[d['name'].isin([f'Ogiebo-{n}' for n in (14,25,26)])]; out=dict(coolmax=100*float((cool.ratio-1).abs().max()))
    if os.path.exists(p): q=pd.read_csv(p); out['new']=q[q.tic.isin(O)]
    return out
