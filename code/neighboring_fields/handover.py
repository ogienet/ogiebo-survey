# east: write work/handover.csv (stars with okA true and known==0 in work/stageA_flag.csv) and print the counts for the report
import pandas as pd, numpy as np, os, sys, glob, csv
W='/home/claude/east/work/'; pd.set_option('display.width',250); pd.set_option('display.max_columns',40); pd.set_option('display.max_colwidth',90)
a=pd.read_csv(W+'stageA_flag.csv',dtype={'gaia':'int64','tic':'int64'}); a['okA']=a.okA.astype(str).str.lower().eq('true')
done=[os.path.basename(f)[:-5] for f in glob.glob(W+'*.done')]; unf=a[~a.src.isin(done)]   # stars that came only from a field that was not finished stay out of the handover file
h=a[a.okA&(a.known==0)&a.src.isin(done)].copy(); C=['tic','gaia','T','bprp','P','t0','dur','depth','durh','snr','nsec_ok','nsec','persec','src','ra','dec']
h=h.sort_values('snr',ascending=False)[C]; assert h.gaia.dtype==np.int64 and h.gaia.is_unique and not h[C].isna().any().any(), 'bad handover table'
h.to_csv(W+'handover.csv',index=False)
r=pd.read_csv(W+'handover.csv',dtype=str); assert list(r.columns)==C and (r.gaia.values==h.gaia.astype(str).values).all()
print('handover rows',len(h))
if '--raw' in sys.argv: # every Gaia/TIC pair must appear, as text, in the raw search output of its field
    want={}; [want.setdefault(s,set()).add((g,t)) for s,g,t in zip(r.src,r.gaia,r.tic)]; miss=[]
    for s,w in want.items():
        left=set(w)
        for l in open(W+s+'.csv'):
            k=tuple(l.split(',',2)[:2])
            if k in left: left.discard(k)
            if not left: break
        miss+=[(s,)+x for x in left]
    print('Gaia/TIC pairs not found in the raw output:',len(miss),miss[:5])
f1=pd.read_csv(W+'stageA_flag1.csv').drop_duplicates('gaia'); p=pd.read_csv(W+'pass1.csv').drop_duplicates('gaia'); print('finished fields',len(done),sorted(done)); print('image-checked stars from unfinished fields (not in handover.csv):',len(unf)); print(unf[['tic','gaia','src','T','P','depth','durh','nsec_ok','nsec','okA']].to_string(index=False)) if len(unf) else None
print('first cuts: stars now in pass1.csv',len(p),'| from finished fields',int(p.src.isin(done).sum()))
print('archive check: checked',len(f1),'pass',int(f1.okA.sum()),'| image confirmation: checked',len(a),'pass',int(a.okA.sum()),'unlisted',len(h),'known',int((a.okA&(a.known==1)).sum()))
wait=set(f1[f1.okA].gaia)-set(a.gaia); print('passed archive check but not image-checked yet:',len(wait),f1[f1.gaia.isin(wait)].src.value_counts().to_dict()); nolc=set(p.gaia)-set(f1.gaia); print('in pass1 but without archive light curves (not checked):',len(nolc))
gone=h[~h.gaia.isin(p.gaia)]; print('handover rows that no longer pass the first cuts on the complete fields:',len(gone),gone.tic.tolist())
t=pd.DataFrame({'pass1':p.src.value_counts(),'archive_checked':f1.src.value_counts(),'archive_pass':f1[f1.okA].src.value_counts(),'image_checked':a.src.value_counts(),'image_pass':a[a.okA].src.value_counts(),'handover':h.src.value_counts()}).fillna(0).astype(int); print(t.to_string())
d=h[h.tic.duplicated(keep=False)]; print('TIC numbers used by more than one Gaia star:',d[['tic','gaia','T','P']].to_string(index=False) if len(d) else 'none')
# neighbours sharing one period (or a simple multiple): usually one signal seen on two stars
G=[]; X=a[a.okA].reset_index(drop=True); ra=np.radians(X.ra.values); de=np.radians(X.dec.values)
for i in range(len(X)):
    s=np.degrees(np.hypot((ra-ra[i])*np.cos(de[i]),de-de[i]))*3600
    for j in np.where((s<240))[0]:
        if j<=i: continue
        for m in (1,2,0.5):
            if abs(X.P[i]*m/X.P[j]-1)<4e-4: G.append((X.tic[i],round(X['T'][i],1),round(X.P[i],5),X.tic[j],round(X['T'][j],1),round(X.P[j],5),m,round(float(s[j]),1),X.known[i],X.known[j]))
print('pairs within 4 arcmin sharing a period:',len(G)); [print('  ',*g) for g in G]
z=h[(h.P>0.9)&(h.P<2.2)]; print('0.9<P<2.2 d:',len(z),'rows'); y=z.head(25).copy(); y['depth%']=(100*y.depth).round(3); y['P']=y.P.map('{:.5f}'.format); y['durh']=y.durh.round(2); y['snr']=y.snr.round(0); y['ok/n']=y.nsec_ok.astype(str)+'/'+y.nsec.astype(str); print(y[['tic','T','bprp','P','depth%','durh','ok/n','snr','src']].to_string(index=False))
