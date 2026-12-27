import pandas as pd,numpy as np,subprocess,sys,re,os
u=pd.read_csv('/home/claude/s6/cloud_unproven.csv'); u=u[u.cons&u.Rpj.between(.8,2)&(u.teff<9000)].copy()
sc='dr4' if 'dr4' in u else 'gaia'; fcol='field' if 'field' in u and u.field.notna().all() else None
u['fld']=[os.path.basename(f)[2:-4] if '/C_' in f else f for f in u.file]
open('/home/claude/s6/cu.txt','w').write('\n'.join('%d %d %.6f %.6f %.3f %.6f'%(q.tic,getattr(q,sc),q.ra,q.dec,q.T,q.P) for q in u.itertuples())+'\n')
o=subprocess.run([sys.executable,'/home/claude/s6/seen8.py','/home/claude/s6/cu.txt'],capture_output=True,text=True,cwd='/home/claude/s6').stdout.split('\n'); st={}
for l in o:
    v=l.split(' | ')
    if len(v)>4: st[int(v[0].split()[0])]=(v[1],v[2],v[3][:120],v[5])
C='tic dr4 ra dec T P t0 dur mfl rfl teff logg ag zg ezg zr ezr zi ezi Gg eGg m_tide em_tide rel k_p b_p rho_gaia template b aR k depth0 Rpj onstar field'.split(); n=0; out=[]
for q in u.sort_values('A').to_dict('records'):
    s=st[int(q['tic'])]
    if s[1] not in('nothing known','raw only','star listed, other period') or s[0].strip()!='own' or 'True' in s[3]: print('left out',int(q['tic']),round(q['P'],3),s[0][:60],s[1],s[2][:110],s[3],file=sys.stderr); continue
    v=[]
    for c in C:
        x=q['fld'] if c=='field' else q.get(c,np.nan)
        if c in('tic','dr4'): v.append(str(int(x)))
        elif c in('ra','dec'): v.append('%.5f'%x)
        elif c=='T': v.append('%.2f'%x)
        elif c=='P': v.append('%.6f'%x)
        elif c=='t0': v.append('%.5f'%x)
        elif c=='template': v.append('p' if x=='planet' else 'f')
        elif c=='field': v.append(str(int(x[1:5]))+'-'+x[-1] if re.match(r's\d{4}-cam\d',x) else '0-0')
        elif pd.isna(x): v.append('.')
        elif c=='teff': v.append('%d'%x)
        else: v.append('%.4g'%x)
    out.append(' '.join(v))
print('\n'.join(out)); print(len(out),'lines',file=sys.stderr)
