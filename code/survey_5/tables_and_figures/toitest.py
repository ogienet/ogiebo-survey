"""test on listed planets: how many TESS Objects of Interest with years of 2.2 to 10 days the search finds and passes. usage: toitest.py toi.csv out.csv listdir listsuffix Adir field field ..."""
import sys,os,pandas as pd
toi,out,D,suf,AD=sys.argv[1:6]; fields=sys.argv[6:]; t=pd.read_csv(toi,low_memory=False,comment='#').rename(columns={'TIC ID':'tic','Period (days)':'per','Depth (ppm)':'dep','TESS Mag':'Tm','TFOPWG Disposition':'disp','TESS Disposition':'tdisp'}); t['disp']=t.disp.fillna('')
q=t[t.per.between(2.2,10)&(t.dep>3000)&t.Tm.between(13.3,15.4)&~t.disp.isin(['FP','FA','APC'])&~t.tdisp.fillna('').isin(['EB','V','IS','O'])]; O=[]
for f in fields:
    w=pd.read_csv(f'{D}/{f}{suf}.csv',on_bad_lines='skip',low_memory=False); w['tic']=pd.to_numeric(w.tic,errors='coerce'); w=w[w.tic.isin(q.tic)].drop_duplicates('tic').set_index('tic'); a=f'{AD}/A_{f}.csv'; A=pd.read_csv(a).drop_duplicates('tic').set_index('tic') if os.path.exists(a) and os.path.getsize(a)>5 else pd.DataFrame()
    for r in q[q.tic.isin(w.index)].itertuples():
        s=w.loc[r.tic]; P=float(s.P); same=abs(P/r.per-1)<0.004; inA=len(A)>0 and r.tic in A.index; ok=bool(A.loc[r.tic].ok) and abs(A.loc[r.tic].P/r.per-1)<0.004 if inA else False
        O.append(dict(field=f,tic=int(r.tic),toi=r.TOI,disp=r.disp,T=r.Tm,per=r.per,dep=r.dep,P=P,snr=float(s.snr),sde=float(s.sde),found=same,first_cuts=inA,passed=ok))
T=pd.DataFrame(O); T.to_csv(out,index=False); g=T.groupby('tic'); print(len(q),'listed;',len(T),'cases;',T.tic.nunique(),'stars; found',int(T.found.sum()),'cases',int(g.found.max().sum()),'stars; passed',int(T.passed.sum()),'cases',int(g.passed.max().sum()),'stars')
print(T.groupby('field')[['found','passed']].agg(['sum','count']).to_string())
