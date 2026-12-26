# rows of the laptop's signals for the full checks: star data from Gaia's bulk files, signal data from lap/*.txt (typed from the laptop). usage: lap2fin.py tic tic ...
import sys,glob,os,pandas as pd; sys.path.insert(0,'/home/claude/gbulk'); from catg import *
C='tic dr4 ra dec T P t0 durh depth src Rpj onstar'.split(); R={}
for f in sorted(glob.glob('/home/claude/s5/lap/[a-z].txt')):
    for l in open(f):
        if l.strip(): q=dict(zip(C,l.split())); R[int(q['tic'])]=q
out=[]
for t in map(int,sys.argv[1:]):
    q=R[t]; s=int(q['dr4']); r=dict(tic=t,dr4=s,gaia=s,known=0,ra=float(q['ra']),dec=float(q['dec']),T=float(q['T']),P=float(q['P']),t0=float(q['t0']),dur=float(q['durh'])/24,depth=float(q['depth']),durh=float(q['durh']),onstar=float(q['onstar']),Rpj=float(q['Rpj']),set='long5',period=float(q['P'])); a,b=q['src'].split('-'); r['src']=r['field']='s%04d-cam%s'%(int(a),b)
    g=rows('src',s,list(SRC)).rename(columns=SRC); x=rows('xp',s,list(XP)).rename(columns=XP)
    for d in (g,x):
        if len(d): r.update({k:v for k,v in d.iloc[0].to_dict().items() if k!='dr4'})
    n=rows('nss',s,['source_id','solution_type','period']); e=rows('eb',s,['source_id','frequency']); r['nss']=n.solution_type.iloc[0] if len(n) else None; r['efreq']=e.frequency.iloc[0] if len(e) else None; out.append(r); print(t,s,r['src'],round(r['P'],5),'Teff',r.get('teff'),'R',r.get('rfl'),'M',r.get('mfl'),'ruwe',r.get('ruwe'),flush=True)
c=list(pd.read_csv('/home/claude/np5/work/finalists.csv',nrows=1).columns); d=pd.DataFrame(out); d=d.reindex(columns=c+[x for x in d.columns if x not in c]); p='/home/claude/laptop6.csv'
if os.path.exists(p): o=pd.read_csv(p,dtype={'gaia':'int64','dr4':'int64'}); d=pd.concat([o[~o.tic.isin(d.tic)],d],ignore_index=True)
d.to_csv(p,index=False); print(len(d),'stars in laptop6.csv')
