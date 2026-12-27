import pandas as pd,glob,os,re,warnings,numpy as np; warnings.filterwarnings('ignore')
L=[]
for f in sorted(glob.glob('/home/claude/s5/C_s*.csv'))+sorted(glob.glob('/home/claude/north/work/C_s*.csv'))+['/home/claude/east/work/judgedB.csv']:
    d=pd.read_csv(f); d['file']=f.replace('/home/claude/','')
    if 'bad' not in d: print(f,'no bad',list(d.columns)[:12]); continue
    L.append(d)
A=pd.concat(L,ignore_index=True); A['bad']=A.bad.fillna(''); u=A[A.bad.str.fullmatch(r'2 on-star not proven \([\d.-]+\)')].drop_duplicates('tic').copy(); print(len(A),len(u),'only the proof on the star is missing')
def okd(r):
    v=[(r.get(a),r.get(b)) for a,b in (('zg','ezg'),('zr','ezr'),('zi','ezi'),('Gg','eGg')) if pd.notna(r.get(a)) and pd.notna(r.get(b)) and r.get(b)>0]
    if not v: return np.nan,np.nan,0.
    w=np.array([1/e**2 for _,e in v]); m=(w*np.array([x for x,_ in v])).sum()/w.sum(); e=1/np.sqrt(w.sum()); return m,(1-m)/e,max((1-x)/q for x,q in v)
z=[okd(r) for r in u.to_dict('records')]; u['A'],u['ag1'],u['ag2']=zip(*z); u['cons']=u.ag1.isna()|((u.ag1<2.5)&(u.ag2<3)); c=u[u.cons]; print('consistent',len(c)); R=[x for x in ('Rpj','Rp') if x in u]; print(R); print(c[['tic','P','T']+R+['A','ag1','file']].round(3).to_string()[:6000]); u.to_csv('/home/claude/s6/cloud_unproven.csv',index=False)
