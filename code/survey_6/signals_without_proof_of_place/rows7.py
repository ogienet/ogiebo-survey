# rows for the laptop's odds program: Survey I's signals without proof on the star that Gaia and ZTF allow
import pandas as pd,numpy as np,subprocess,sys,re
S=set(pd.read_csv('s1_unproven.csv').tic); done=set(pd.read_csv('cloud_unproven.csv').tic); a=pd.read_csv('/home/claude/work/gauntlet.csv'); b=pd.read_csv('/home/claude/belt/work/gauntlet.csv'); A=pd.concat([a.assign(file='work'),b.assign(file='belt')],ignore_index=True); A=A[A.tic.isin(S)&~A.tic.isin(done)].drop_duplicates('tic',keep='last').copy()
def okd(r):
    v=[(r.get(x),r.get(y)) for x,y in (('zg','ezg'),('zr','ezr'),('zi','ezi'),('Gg','eGg')) if pd.notna(r.get(x)) and pd.notna(r.get(y)) and r.get(y)>0]
    if not v: return np.nan,np.nan,0.,0.
    w=np.array([1/e**2 for _,e in v]); m=(w*np.array([x for x,_ in v])).sum()/w.sum(); e=1/np.sqrt(w.sum()); return m,(1-m)/e,max((1-x)/q for x,q in v),np.sqrt(sum(max(0,x/q)**2 for x,q in v))
z=[okd(r) for r in A.to_dict('records')]; A['A'],A['ag1'],A['ag2'],A['onstar']=zip(*z); A=A[(A.ag1.isna()|((A.ag1<2.5)&(A.ag2<3)))&(A.dchi2_planet<10)].copy(); A['T']=A.Tmag; A['gaia']=A.dr4
A['Rpj']=np.where(A.template=='planet',A.k_p,A.k)*A.rfl*9.731; A['kk']=np.where(A.template=='planet',A.k_p,A.k); A['bb']=np.where(A.template=='planet',A.b_p,A.b)
rho=A.rho_gaia.where(A.rho_gaia>0,A.mfl/A.rfl**3); A['aRg']=(rho*(A.P/365.25)**2)**(1/3)*215.032; A['dur']=A.P/np.pi*np.arcsin(np.clip(np.sqrt(np.clip((1+A.kk)**2-A.bb**2,0.01,None))/A.aRg,0,1)); A['rel']=np.log(A.rho/rho) if 'rho' in A else np.nan; A['ag']=np.nan
u=A[A.Rpj.between(.74,2)&(A.teff<9000)].copy(); print(u[['tic','P','T','Rpj','onstar','A','ag1','dur','rel','rho_gaia','dr4']].round(3).to_string(),file=sys.stderr)
open('cu7.txt','w').write('\n'.join('%d %d %.6f %.6f %.3f %.6f'%(q.tic,q.dr4,q.ra,q.dec,q.T,q.P) for q in u.itertuples())+'\n')
o=subprocess.run([sys.executable,'seen8.py','cu7.txt'],capture_output=True,text=True).stdout.split('\n'); st={}
for l in o:
    v=l.split(' | ')
    if len(v)>4: st[int(v[0].split()[0])]=(v[1],v[2],v[3][:160],v[5])
C='tic dr4 ra dec T P t0 dur mfl rfl teff logg ag zg ezg zr ezr zi ezi Gg eGg m_tide em_tide rel k_p b_p rho_gaia template b aR k depth0 Rpj onstar field'.split(); out=[]
for q in u.sort_values('A').to_dict('records'):
    s=st[int(q['tic'])]
    if s[1] not in('nothing known','raw only','star listed, other period') or s[0].strip()!='own' or 'True' in s[3]: print('left out',int(q['tic']),round(q['P'],3),s,file=sys.stderr); continue
    v=[]
    for c in C:
        x=q.get(c,np.nan)
        if c in('tic','dr4'): v.append(str(int(x)))
        elif c in('ra','dec'): v.append('%.5f'%x)
        elif c=='T': v.append('%.2f'%x)
        elif c=='P': v.append('%.6f'%x)
        elif c=='t0': v.append('%.5f'%x)
        elif c=='template': v.append('p' if x=='planet' else 'f')
        elif c=='field': v.append('0-0')
        elif pd.isna(x): v.append('.')
        elif c=='teff': v.append('%d'%x)
        else: v.append('%.4g'%x)
    out.append(' '.join(v))
print('\n'.join(out)); open('cu7_rows.txt','w').write('\n'.join(out)+'\n'); print(len(out),'lines',file=sys.stderr)
