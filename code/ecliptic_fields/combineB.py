import numpy as np, pandas as pd
D=pd.read_csv('work/derived.csv').set_index('tic'); V=pd.read_csv('work/rvs_results.csv').drop_duplicates('tic',keep='last').set_index('tic'); S=1.3; out=[]
for t in D.index:
    d=D.loc[t]; mm=[]
    if np.isfinite(d.emt): mm.append(('tide',d.mt,S*d.emt))
    if t in V.index: v=V.loc[t]; s=(v.K84-v.K16)/2; k1=v.Kstar/83.8; mm.append(('rv',v.K/k1,s/k1))
    if not mm: continue
    w=np.array([1/x[2]**2 for x in mm]); m=(w*np.array([x[1] for x in mm])).sum()/w.sum(); em=1/np.sqrt(w.sum()); g=lambda n,i:[x[i] for x in mm if x[0]==n][0] if any(x[0]==n for x in mm) else np.nan
    out.append(dict(tic=t,P=d.P,tide=d.mt,etide=S*d.emt,rv=g('rv',1),erv=g('rv',2),M=m,eM=em,lim2=max(0,m)+2*em,lim3=max(0,m)+3*em,star_sig=(83.8-m)/em))
O=pd.DataFrame(out).set_index('tic'); O.to_csv('work/masscombo.csv'); pd.set_option('display.width',200); print(O.sort_values('lim3').round(1).to_string())
