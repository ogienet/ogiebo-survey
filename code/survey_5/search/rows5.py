"""signals of the new search that pass every rule: earlier reports, twin numbers in the TESS catalog, and one line each for the odds program on the laptop"""
import sys,os,glob,json,subprocess,urllib.request,urllib.parse,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'/home/claude/known_marion')
from check import known
D='/home/claude/s5/'; own=pd.read_csv('/home/claude/s4/repo4/candidates.csv').set_index('tic').name.to_dict(); own[2047384039]='Ogiebo-66'
r=pd.concat([pd.read_csv(f,dtype={'dr4':'int64','gaia':'int64'},converters={}).assign(field=f[len(D)+2:-4]) for f in sorted(glob.glob(D+'C_*.csv')) if os.path.getsize(f)>50],ignore_index=True); r=r[r.bad.fillna('')==''].drop_duplicates('tic')
def tic_twins(ra,dec,tic):
    q=dict(service='Mast.Catalogs.Filtered.Tic.Position.Rows',format='json',params=dict(columns='ID,Tmag,disposition,duplicate_id,GAIA',filters=[],ra=float(ra),dec=float(dec),radius=4/3600.))
    try:
        b=urllib.request.urlopen(urllib.request.Request('https://mast.stsci.edu/api/v0/invoke',data=('request='+urllib.parse.quote(json.dumps(q))).encode(),headers={'Content-Type':'application/x-www-form-urlencoded'}),timeout=60).read(); return [(x['ID'],x['disposition'],x['duplicate_id'],x['Tmag']) for x in json.loads(b).get('data',[])]
    except Exception as e: return [('ERR',repr(e)[:80])]
if __name__=='__main__':
    seen=D+'rows5_seen.json'; S=json.load(open(seen)) if os.path.exists(seen) else {}
    for q in r.itertuples():
        t=str(int(q.tic))
        if t in S: continue
        d=known(tic=int(q.tic),period=float(q.P),online=False); e=known(ra=q.ra,dec=q.dec,period=float(q.P),online=False); k=sorted({(x.source,str(x.name)[:24],None if pd.isna(x.period_d) else round(x.period_d,4),str(x.match)) for z in (d,e) for x in z.itertuples()})
        g=subprocess.run(['git','-C','/home/claude/skydex_wt','grep','-l','-w',t,'origin/main'],capture_output=True,text=True).stdout.split(); w=tic_twins(q.ra,q.dec,t); S[t]=dict(field=q.field,P=q.P,own=own.get(int(q.tic),''),known=k,skydex=g,twins=[x for x in w if str(x[0])!=t],self=[x for x in w if str(x[0])==t]); print(t,q.field,round(q.P,5),'T',round(q.T,2),'Rp',round(q.Rpj,2),'on-star',round(q.onstar,1),own.get(int(q.tic),''),k,g,S[t]['self'],S[t]['twins'][:4],flush=True)
        json.dump(S,open(seen,'w'))
