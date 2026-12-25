
"""Odds for one star with every TESS sector (also those where the sky was subtracted too strongly, after putting them on the same scale) and with a given period and mid-time."""
import os, sys, pickle, numpy as np, pandas as pd
sys.path.insert(0,os.getcwd()); import odds2, phot, odds, fakes
phot.C=odds2.C2; C2=odds2.C2; tic=int(sys.argv[1]); P,Tc=float(sys.argv[2]),float(sys.argv[3]); skip={int(x) for x in sys.argv[4].split(',')} if len(sys.argv)>4 else set()
LC=pickle.load(open(C2+'lc.pkl','rb')); A=pd.read_csv(C2+'table.csv'); N=pd.read_csv(C2+'neighbours.csv',dtype={'source_id':'int64'}); r=A[A.tic==tic].iloc[0].copy(); r['P']=P; r['Tc']=Tc
v=np.array([[r[a],r[b]] for a,b in (('zg','ezg'),('zr','ezr'),('zi','ezi'),('G','eG')) if np.isfinite(r[a])]); w=1/v[:,1]**2; g=(w*v[:,0]).sum()/w.sum()*r.depth0; D=r.D/24; W=min(max(1.7*D,.16),.42*P)
for how in ('image','ground'):
    L=[]
    for l in LC:
        if l['tic']!=tic or 'err' in l or l['sec'] in skip: continue
        l=dict(l); F=phot.fold(l,P,Tc,D,W)
        if F is None: continue
        x,y,s,n=F; i=np.abs(x)<.4*D; raw=-np.average(y[i])*l['cf']; cf=l['cf'] if how=='image' else raw/g; f=.9/cf; l['sig']=l['sig']*l['cf']/cf; l['y']=1+(l['y']-1)*f; l['cf']=.9; L.append(l)
    d=odds.load(r,L); q=r.copy(); fac=r.depth0*100/d['depth']
    for c in ('zg','ezg','zr','ezr','zi','ezi','G','eG'): q[c]=q[c]*fac
    o=[]
    for cfg in ({},odds.CAUTIOUS):
        odds.CFG.update(odds.BASE); odds.CFG.update(cfg); z=odds.side(q,N); R=odds.run(q,d,z,nb=8,seed=5,keep=[0]); o.append((odds.groups(R['W']),R['scale'],R)); odds.CFG.update(odds.BASE)
    K=[a for j,w_,a in o[0][2]['keep'] if j==0]; S=lambda k: np.concatenate([a[k] for a in K])
    print(how,'sectors',d['nsec'],'dips',d['ndip'],'depth %.2f+-%.2f%%'%(d['depth'],d['edepth']),'| planet %.4f cautious %.4f |'%(o[0][0]['planet'],o[1][0]['planet']),'usual:',' '.join(f'{k} {v:.1e}' for k,v in o[0][0].items() if k!='planet'),'| cautious:',' '.join(f'{k} {v:.1e}' for k,v in o[1][0].items() if k!='planet'),'| Rp %.2f+-%.2f b %.2f k %.3f'%(np.median(S('Rp')),np.std(S('Rp')),np.median(S('b')),np.median(S('k'))),'second %.3f+-%.3f odd-even %.2f+-%.2f noise %.2f'%(d['sec'],d['esec'],d['oe'],d['eoe'],o[0][1]),'mass limit %.0f+-%.0f'%(r.Mc,r.eMc),flush=True)
