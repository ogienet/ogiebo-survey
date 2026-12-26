# tables of the new search's passing, unreported signals for the spectra and measuring steps
import sys,os,json,pandas as pd; sys.path.insert(0,'/home/claude/s5'); from rows5 import r,D
S=json.load(open(D+'rows5_seen.json')); ok=[t for t in r.tic if str(int(t)) in S and not S[str(int(t))]['known'] and not any(x.endswith('.md') for x in S[str(int(t))]['skydex']) and not S[str(int(t))]['own']]
A=r[r.tic.isin(ok)].copy(); A['set']='long5'; A['period']=A.P; A['durh']=A.dur*24; A['tic']=A.tic.astype('int64'); [(d.to_csv('work/'+n+'.tmp',index=False),os.replace('work/'+n+'.tmp','work/'+n)) for d,n in ((A,'finalists.csv'),(A[['tic','P','t0','dur']],'gauntlet.csv'),(A[['tic','dr4']],'dr4.csv'),(A[['tic','dr4']],'ids2.csv'))]; print(' '.join(str(t) for t in A.tic))
