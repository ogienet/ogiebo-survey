import pandas as pd,numpy as np
pd.set_option('display.width',260,'display.max_columns',60)
O=[]
for b in ('np','np2'):
    F=pd.read_csv(f'/home/claude/{b}/work/final3.csv').set_index('tic')
    for t,r in F.iterrows():
        ok={k:(r['A_'+k],r['eA_'+k]) for k in ('g','r','i','G') if np.isfinite(r['A_'+k]) and np.isfinite(r['eA_'+k]) and r['eA_'+k]<2}
        w=np.array([1/(v[1]**2+(0.10*max(v[0],.1))**2) for v in ok.values()]); x=np.array([v[0] for v in ok.values()]); m=(w*x).sum()/w.sum(); chi=((x-m)**2*w).sum(); nd=len(ok)-1
        red=[ok[k] for k in ('r','i') if k in ok]; br=np.nan
        if 'g' in ok and red: ww=np.array([1/v[1]**2 for v in red]); mr=(ww*np.array([v[0] for v in red])).sum()/ww.sum(); br=(ok['g'][0]-mr)/np.hypot(ok['g'][1],1/np.sqrt(ww.sum()))
        lim=[0,6.63,9.21,11.34][min(3,nd)]
        O.append(dict(tic=t,b=b,chi=chi,nd=nd,fail=(nd>0 and chi>lim) or (np.isfinite(br) and abs(br)>2.6),g_vs_red=br,**{k:f"{r['A_'+k]:.2f}±{r['eA_'+k]:.2f}" for k in ('g','r','i','G','BP','RP')}))
X=pd.DataFrame(O); print(X.round(2).to_string())
