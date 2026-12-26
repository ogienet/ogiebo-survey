import sys,json; from rows5 import r,D
import numpy as np,pandas as pd
sent=set(open(D+'sent5.txt').read().split()) if __import__('os').path.exists(D+'sent5.txt') else set(); S=json.load(open(D+'rows5_seen.json'))
C='tic dr4 ra dec T P t0 dur mfl rfl teff logg ag zg ezg zr ezr zi ezi Gg eGg m_tide em_tide rel k_p b_p rho_gaia template b aR k depth0 Rpj onstar field'.split(); n=0
for q in r.to_dict('records'):
    t=str(int(q['tic']))
    if t in sent or t not in S or S[t]['known'] or any(x.endswith('.md') for x in S[t]['skydex']) or S[t]['own']: continue
    v=[]
    for c in C:
        x=q.get(c,np.nan)
        if c in('tic','dr4'): v.append(str(int(x)))
        elif c in('ra','dec'): v.append('%.5f'%x)
        elif c=='T': v.append('%.2f'%x)
        elif c=='P': v.append('%.6f'%x)
        elif c=='t0': v.append('%.5f'%x)
        elif c=='template': v.append('p' if x=='planet' else 'f')
        elif c=='field': v.append(str(int(x[1:5]))+'-'+x[-1])
        elif pd.isna(x): v.append('.')
        elif c=='teff': v.append('%d'%x)
        else: v.append('%.4g'%x)
    print(' '.join(v)); n+=1; sent.add(t)
open(D+'sent5.txt','w').write(' '.join(sorted(sent))); print(n,'lines',file=sys.stderr)
