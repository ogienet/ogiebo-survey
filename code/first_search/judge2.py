# final classification of the 101 signals that got the full battery; first failed rule counts
import numpy as np, pandas as pd
G=pd.read_csv('work/gauntlet.csv').drop_duplicates('tic',keep='last').set_index('tic'); F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); J=pd.read_csv('work/judged.csv').set_index('tic')
R=pd.concat([pd.read_csv(f) for f in('work/final_21.csv','work/fs1.csv','work/fs2.csv')]+[pd.read_csv('work/final_old.csv').query('tic==255807400')]).drop_duplicates('tic').set_index('tic'); S=pd.concat([pd.read_csv(f) for f in('work/shapetest.csv','work/sh1.csv','work/sh2.csv')]).drop_duplicates('tic').set_index('tic'); T=pd.read_csv('work/finaltests.csv').set_index('tic'); C=pd.read_csv('work/masscombo.csv').set_index('tic'); pub={255807400,202385191}; out=[]
for t,g in G.iterrows():
    f=F.loc[t]; r=R.loc[t] if t in R.index else None; j=J.loc[t]; o=dict(tic=t,P=float(r.P) if r is not None else g.P)
    if r is not None:
        ok={b:(r.get('A_'+b,np.nan),r.get('eA_'+b,np.nan)) for b in('g','r','i','G')}; ok={b:v for b,v in ok.items() if np.isfinite(v[0]) and np.isfinite(v[1]) and v[1]<2}; o['onstar']=np.sqrt(sum(max(0,v[0]/v[1])**2 for v in ok.values())); w=np.array([1/(v[1]**2+(.1*max(v[0],.1))**2) for v in ok.values()]); x=np.array([v[0] for v in ok.values()]); m=(w*x).sum()/w.sum() if len(x) else np.nan; o['chi']=((x-m)**2*w).sum() if len(x) else 0; o['nb']=len(x)
        red=[ok[b] for b in('r','i') if b in ok]; o['br']=0
        if 'g' in ok and red: ww=np.array([1/v[1]**2 for v in red]); mr=(ww*np.array([v[0] for v in red])).sum()/ww.sum(); o['br']=(ok['g'][0]-mr)/np.hypot(ok['g'][1],1/np.sqrt(ww.sum()))
        o['Rp']=r.k*f.rfl*9.731; o['relk']=r.e_k/r.k; o['b']=r.b
    else: o.update(onstar=j.onstar,chi=j.chi_col if np.isfinite(j.chi_col) else 0,nb=(j.ndf+1) if np.isfinite(j.ndf) else 1,br=j.blue_red if np.isfinite(j.blue_red) else 0,Rp=j.Rp,relk=np.nan)
    o['shape']=S.loc[t].dshape if t in S.index else (0.5 if t==255807400 else j['shape'])
    if t in T.index: o['oe']=T.loc[t].oe_sig; o['sec']=T.loc[t].sec; o['secs']=T.loc[t].sec_sig
    else: o['oe']=j.oe; o['sec']=100*j.sec; o['secs']=j.sec_s
    lim=[0,6.63,9.21,11.34][min(3,max(0,int(o['nb'])-1))]; bad=[]
    if f.ruwe>1.6 or pd.notna(f.nss) or pd.notna(f.efreq) or pd.isna(f.plx): bad.append('1 Gaia lists a binary or a poor single-star fit')
    if o['onstar']<5: bad.append('2 dip not proven to be on this star')
    if o['shape']>10: bad.append('3 shape does not fit a planet crossing this star')
    if o['Rp']>2: bad.append('4 companion larger than 2 Jupiter radii')
    elif o['relk']>0.15: bad.append('4b size not pinned down')
    if (o['nb']>1 and o['chi']>lim) or abs(o['br'])>2.6: bad.append('5 depth changes with color')
    if o['oe']>3.5: bad.append('6 alternate dips differ')
    if o['secs']>3.5 and o['sec']>8: bad.append('7 second eclipse')
    if t in C.index and C.loc[t].M>80-1.0*C.loc[t].eM*0.5 and C.loc[t].M/C.loc[t].eM>1.7: bad.append('8 mass tests prefer a star')
    o['bad']='; '.join(bad); o['first']=bad[0] if bad else ('9b passes, already published' if t in pub else '9 passes'); out.append(o)
D=pd.DataFrame(out).set_index('tic'); D.to_csv('work/judged2.csv'); print(len(D)); print(D['first'].value_counts().sort_index().to_string()); print(D[D['first'].str.startswith(('9','4b','8'))].sort_values('P').round(2).to_string())
c=pd.read_csv('work/classes.csv'); print(c.columns.tolist()); print(c.iloc[:,1:].apply(lambda s:s.value_counts().head(12).to_dict() if s.nunique()<20 else '').to_string())
