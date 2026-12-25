import numpy as np, pandas as pd
D=pd.read_csv('work/derived.csv').set_index('tic'); V=pd.read_csv('work/rvs_results.csv').drop_duplicates('tic',keep='last').set_index('tic'); T=pd.read_csv('work/finaltests.csv').set_index('tic')
z=(D.mt/D.emt); print('tidal z:',z.round(2).to_dict()); print('rms all %.2f, without the two outliers %.2f'%(np.sqrt((z**2).mean()),np.sqrt((z.drop([257063503,157374301])**2).mean())))
S=1.3; out=[]
for t in D.index:
    d=D.loc[t]; e=S*d.emt; mm=[] 
    if t not in (257063503,157374301): mm.append(('tide',d.mt,e))
    if t in V.index and t not in (165157353,355786219):
        v=V.loc[t]; s=(v.K84-v.K16)/2; k1=v.Kstar/83.8; mm.append(('rv',v.K/k1,s/k1))
    if not mm: continue
    w=np.array([1/x[2]**2 for x in mm]); m=(w*np.array([x[1] for x in mm])).sum()/w.sum(); em=1/np.sqrt(w.sum()); out.append(dict(tic=t,P=d.P,tide=d.mt,etide=e,rv=[x[1] for x in mm if x[0]=='rv'][0] if any(x[0]=='rv' for x in mm) else np.nan,erv=[x[2] for x in mm if x[0]=='rv'][0] if any(x[0]=='rv' for x in mm) else np.nan,M=m,eM=em,lim2=max(0,m)+2*em,lim3=max(0,m)+3*em,star_sig=(80-m)/em))
O=pd.DataFrame(out).set_index('tic'); O.to_csv('work/masscombo.csv'); pd.set_option('display.width',200); print(O.sort_values('P').round(1).to_string())
r=(D.R_tic/D.Rs).dropna(); print('TIC / Gaia radius: median %.3f, range %.2f-%.2f'%(r.median(),r.min(),r.max())); print(r.round(3).to_dict())
