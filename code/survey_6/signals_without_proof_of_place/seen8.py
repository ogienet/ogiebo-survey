"""earlier reports for many signals at once: seen8.py lines.txt (tic dr4 ra dec T P ...)"""
import sys,subprocess,glob,warnings,time,re; warnings.filterwarnings('ignore'); sys.path.insert(0,'/home/claude/known_marion'); import pandas as pd; from check import known
t0=time.time(); R='/home/claude/night/repo/'; own={}
for f in ['candidates.csv','signals_set_aside.csv','published_signals.csv','data_release_4/signals_102.csv','data_release_5/signals_255.csv','data_release_3/signals_52.csv']:
    d=pd.read_csv(R+f)
    for q in d.itertuples(): own.setdefault(int(q.tic),[]).append(f.split('/')[-1][:14]+':'+str(getattr(q,'name','') if isinstance(getattr(q,'name',''),str) else '')+':'+str(getattr(q,'outcome',getattr(q,'status','')))[:60])
L=[l.split() for l in open(sys.argv[1]) if l.strip()]; nums={x for v in L for x in (v[0],v[1])}
g=subprocess.run(['git','-C','/home/claude/sky5','grep','-o','-h','-w','-E','|'.join(sorted(nums)),'origin/main'],capture_output=True,text=True).stdout.split(); sky=set(g); print('ready %.0f s'%(time.time()-t0),flush=True)
for v in L:
    t,ra,dec,P=int(v[0]),float(v[2]),float(v[3]),float(v[5]); a=known(tic=t,ra=ra,dec=dec,period=P,online=False,epoch=2016.); x=a[a.match==True]; near=a[(a.match!=True)&(a.sep_arcsec<3)]
    print(t,'P',P,'| own',own.get(t,''),'|',a.attrs['status'],'|',sorted({(q.source[:34],str(q.disposition)[:14],round(q.period_d,4),q.how,q.sep_arcsec) for q in x.itertuples()})[:4],'| other periods',sorted({(q.source[:26],None if pd.isna(q.period_d) else round(q.period_d,4)) for q in near.itertuples()},key=str)[:3],'| skydex',(v[0] in sky) or (v[1] in sky),'| eclipse flag',a.attrs['eclipse_flag'],flush=True)
print('%.0f s'%(time.time()-t0))
