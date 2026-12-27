
"""planet odds of the first 55 candidates: once with the masses used before, once with the final masses (Gaia spectra raised by 0.59 of their error). writes only odds55.csv"""
import os,sys,json,time,pickle,subprocess; sys.path.insert(0,os.getcwd()); import numpy as np,pandas as pd,phot,odds; os.nice(5)
W=os.environ['CS_WORKDIR']+'/.cache/'; S={}
def folder(f):
    if f not in S:
        phot.C=W+f+'/'; T=phot.stars() if f=='fpp' else pd.read_csv(W+f+'/table.csv'); T=T.copy(); T['tic']=T.tic.astype('int64'); S[f]=(T.drop_duplicates('tic').set_index('tic',drop=False),pickle.load(open(W+f+'/lc.pkl','rb')),pd.read_csv(W+f+'/neighbours.csv',dtype={'source_id':'int64'}))
    phot.C=W+f+'/'; return S[f]
def temp(): return int(subprocess.run(['/usr/lib/wsl/lib/nvidia-smi','--query-gpu=temperature.gpu','--format=csv,noheader,nounits'],capture_output=True,text=True,timeout=20).stdout)
O=pd.read_csv(W+'odds55.csv').to_dict('records')
for a in open(W+'odds55_in.txt').read().split():
    n,t,M,eM,p0,c0=a.split(':'); t=int(t)
    if any(o['tic']==t for o in O): continue
    f=next((f for f in ('fpp','fpp2','fpp3') if t in folder(f)[0].index),None)
    if f is None: print(n,t,'not found',flush=True); continue
    try:
        T,LC,N=folder(f); r=T.loc[t].copy(); D=odds.load(r,LC); o=dict(n=int(n),tic=t,part=f,M0=float(r.Mc),eM0=float(r.eMc),M=float(M),eM=float(eM),old=float(p0),old_c=float(c0))
        if 'depth0' in r and np.isfinite(r.depth0):
            for c in ('zg','ezg','zr','ezr','zi','ezi','G','eG'): r[c]=r[c]*(r.depth0*100/D['depth'])
        for tag,(m,e) in (('a',(float(r.Mc),float(r.eMc))),('b',(float(M),float(eM)))):
            r['Mc'],r['eMc']=m,e
            for lab,cfg in (('p',{}),('c',odds.CAUTIOUS)):
                while temp()>85: time.sleep(4)
                odds.CFG.update(odds.BASE); odds.CFG.update(cfg); s=odds.side(r,N); R=odds.run(r,D,s,nb=6,seed=11,keep=[0]); g=odds.groups(R['W']); odds.CFG.update(odds.BASE); o[tag+lab]=100*g['planet']
        O.append(o); pd.DataFrame(O).to_csv(W+'odds55.csv',index=False); print(n,t,f,'mass %.0f+-%.0f -> %s+-%s'%(o['M0'],o['eM0'],M,eM),'published %s %s | again %.1f %.1f | final %.1f %.1f'%(p0,c0,o['ap'],o['ac'],o['bp'],o['bc']),flush=True)
    except Exception as e:
        import traceback; print(n,t,'FAILED',repr(e)[:200],traceback.format_exc()[-300:],flush=True)
print('DONE 55',flush=True)
