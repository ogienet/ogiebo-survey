# every published list, matched by star ID, position (within 45") and period
import numpy as np, pandas as pd, sys, re
def t16():
    L=open('/home/claude/belt/lists/t16_t1.txt').read().split('\n'); d=[i for i,l in enumerate(L) if l.startswith('----')][-1]; hdr={}
    for l in L[:d]:
        m=re.match(r'\s*(\d+)-\s*(\d+)\s+[AIF][\d.]+\s+\S+\s+(\S+)',l)
        if m: hdr[m.group(3)]=(int(m.group(1))-1,int(m.group(2)))
    rows=[{k:l[a:b].strip() for k,(a,b) in hdr.items()} for l in L[d+1:] if l.strip()]; q=pd.DataFrame(rows)
    for c in q.columns:
        if c not in('GAIAID','mh-gspphot'): q[c]=pd.to_numeric(q[c],errors='coerce')
    q['GAIAID']=q.GAIAID.astype(np.int64); return q
T=t16()
if __name__=='__main__':
    print('T16',len(T),list(T.columns)); T.to_pickle('/home/claude/belt/lists/t16.pkl'); print(T[['Tmag','P']].describe().round(2).to_string()); a=pd.read_csv('/home/claude/belt/work/stageA2.csv').drop_duplicates('tic').set_index('tic'); D=pd.read_csv('/home/claude/belt/work/judgedB.csv').set_index('tic')
    m=T.set_index('TICID'); hits=[t for t in a.index if t in m.index]; print('of',len(a),'confirmed signals,',len(hits),'are in T16:',[(t,round(float(np.atleast_1d(m.loc[t].P)[0]),4),round(a.loc[t].P,4)) for t in hits][:40])
    k=pd.read_csv('/home/claude/belt/lists/k2pandc.csv'); 
    for t in D[D.bad.isna()|D.bad.astype(str).str.match(r'^2 on-star not proven \([^)]*\)$')].index:
        r=a.loc[t]; s=np.hypot((k.ra-r.ra)*np.cos(np.radians(r.dec)),k.dec-r.dec)*3600; print(t,'P %.4f'%r.P,'dec %.2f'%r.dec,'| T16:',t in m.index or int(r.gaia) in set(T.GAIAID),'| K2 within 60":',k[s<60][['pl_name','disposition','pl_orbper']].drop_duplicates().values.tolist())
