"""counts of the search for Table 1 and Section 2/3 of paper V, from the search's own logs (cloud) and the numbers printed on the laptop"""
import re,json,glob,sys,pandas as pd; sys.path.insert(0,'/home/claude/v5')
D='/home/claude/s5/'; F={}
for l in open(D+'work/log.txt'):
    m=re.match(r'(s\d{4}-cam\d) \d+ s files (\d+) selected (\d+) searched (\d+)',l)
    if m: F.setdefault(m[1],{}).update(files=int(m[2]),searched=int(m[4]))
for l in open(D+'A.log'):
    m=re.search(r'(s\d{4}-cam\d) \{.*\| (\d+) light curves, (\d+) stars checked, (\d+) pass',l)
    if m: F.setdefault(m[1],{}).update(stars=int(m[3]),passed=int(m[4]))
for l in open(D+'B.log'):
    m=re.search(r'(s\d{4}-cam\d) (\d+) pass the light curves \| (\d+) already listed \| (\d+) settled in the first look \| (\d+) new',l)
    if m: F.setdefault(m[1],{}).update(passed=int(m[2]),listed=int(m[3]),old=int(m[4]),new=int(m[5]))
import os
if 'stars' not in F.get('s0022-cam1',{}):   # the first patch ran before the logs were kept: from its lists
    a=pd.read_csv(D+'A_s0022-cam1.csv'); n=len(pd.read_csv(D+'G_s0022-cam1.csv')); k=len(pd.read_csv(D+'K_s0022-cam1.csv')); p_=int(a[a.ok==True].gaia.nunique()); F['s0022-cam1'].update(stars=len(a),passed=p_,listed=k,new=n,old=p_-k-n)
LAP='''s0016-cam2 2123324 1035602 702 419 51 2 367
s0017-cam2 1969297 1023176 646 423 44 0 379
s0019-cam2 1419278 713153 648 438 41 1 396
s0018-cam3 1505189 742744 586 289 39 4 248
s0019-cam1 2051294 1051481 1015 691 35 0 656
s0014-cam2 1750562 897842 487 249 47 1 201
s0018-cam2 2404144 1210393 888 585 41 0 544
s0016-cam1 3097208 1578694 794 531 45 0 486
s0015-cam1 3597224 1740106 711 390 33 0 357
s0014-cam1 5388659 2415723 292 149 17 0 132'''
L=set()
for l in LAP.splitlines(): a=l.split(); F[a[0]]=dict(zip(('files','searched','stars','passed','listed','old','new'),map(int,a[1:]))); L.add(a[0])
def part(f): return 'Survey II' if f in ('s0025-cam3','s0026-cam4') else 'Survey III' if f in L else 'Survey I'
K=('files','searched','stars','passed','listed','old','new'); miss=[f for f in F if any(k not in F[f] for k in K)]
G={}
for f,d in F.items():
    if f in miss: continue
    g=G.setdefault(part(f),dict(fields=0,**{k:0 for k in K})); g['fields']+=1
    for k in K: g[k]+=d[k]
A={k:sum(g[k] for g in G.values()) for k in ('fields',)+K}
def cands():
    import mk5 as M; o={}
    for b in M.BASES:
        q=pd.read_csv(f'/home/claude/{b}/work/finalists.csv')
        for t,s in zip(q.tic,q.field.astype(str)): o[int(t)]=s
    n={}
    for t in M.ORDER: n[part(o[t])]=n.get(part(o[t]),0)+1
    return n
def table(N):
    r=['| Fields first searched in | Fields | Light curves | Stars checked | Repeating signals | Unlisted | Candidates |','| --- | --- | --- | --- | --- | --- | --- |']
    for p in ('Survey I','Survey II','Survey III'): g=G[p]; r.append(f"| {p} | {g['fields']} | {round(g['searched'],-3):,} | {g['stars']:,} | {g['passed']:,} | {g['new']:,} | {N.get(p,0)} |")
    r.append(f"| All | {A['fields']} | {round(A['searched'],-3):,} | {A['stars']:,} | {A['passed']:,} | {A['new']:,} | {sum(N.values())} |"); return '\n'.join(r)
def toi():
    c=pd.read_csv('/home/claude/v5/toi_cloud.csv'); S={}
    for t,f,p in zip(c.tic,c.found,c.passed): a=S.setdefault(int(t),[0,0]); a[0]|=int(bool(f)); a[1]|=int(bool(p))
    for w in open('/home/claude/v5/toi_laptop.txt').read().split(): t,v=w.split(':'); a=S.setdefault(int(t),[0,0]); a[0]|=int(v[0]); a[1]|=int(v[1])
    return len(S),sum(v[0] for v in S.values()),sum(v[1] for v in S.values())
if __name__=='__main__':
    print('fields',A['fields'],'not complete:',miss); print(pd.DataFrame(G).T.to_string()); print(A); print('listed planets: stars, found, passed',toi())
    rc=json.load(open(D+'rows5_seen.json')); rl=json.load(open(D+'lap/seen.json')); al={**{t:('c',q) for t,q in rl.items()},**{t:('l',q) for t,q in rc.items()}}
    def why(q): return 'own' if q.get('own') else 'judged' if q.get('judged') else 'known' if [k for k in q.get('known',[]) if str(k[3])=='True'] or any(x.endswith('.md') or 'tic-' in x for x in q.get('skydex',[])) else ''
    from cred5 import C as CRED
    W={t:('known' if int(t) in CRED else why(q)) for t,(s,q) in al.items()}; print('automatic round: all',len(W),{k:sum(v==k for v in W.values()) for k in set(W.values())},'in both',len(set(rc)&set(rl))); print('known:',[t for t,v in W.items() if v=='known'])
    O={}
    for f in glob.glob(D+'lap/odds_*.odds')+['/home/claude/v5/cloud.odds']:
        for l in open(f):
            a=l.split()
            if len(a)>=3: O[a[0]]=(float(a[1]),float(a[2]))
    new=[t for t,v in W.items() if v=='']; print('no earlier report',len(new),'with odds',sum(t in O for t in new),'missing odds',[t for t in new if t not in O][:40]); good=[t for t in new if t in O and O[t][0]>=.895 and O[t][1]>=.695]; print('good',len(good),good)
    json.dump(dict(W=W,O=O,good=good,F=F,G=G,A=A),open('/home/claude/v5/round.json','w'))
