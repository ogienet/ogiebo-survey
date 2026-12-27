"""odds for signals of the new cloud search: rows typed over from the cloud -> TESS images and Gaia neighbours -> odds3.py on the graphics card. usage: run5.py rows.txt"""
import os,sys,json,time,subprocess,numpy as np,pandas as pd,concurrent.futures as cf
sys.path.insert(0,'.cache/north'); O='.cache/fpp3/'; tag=sys.argv[1][:-4]; t=time.time()
C='tic dr4 ra dec T P t0 dur mfl rfl teff logg ag zg ezg zr ezr zi ezi Gg eGg m_tide em_tide rel k_p b_p rho_gaia template b aR k depth0 Rpj onstar field'.split()
R=[dict(zip(C,l.split())) for l in open(O+sys.argv[1]) if l.strip()]; a=pd.DataFrame(R)
for c in C:
    if c in('tic','dr4'): a[c]=a[c].astype('int64')
    elif c=='template': a[c]=a[c].map({'p':'planet','f':'free'})
    elif c=='field': a[c]=['s%04d-cam%s'%(int(x.split('-')[0]),x.split('-')[1]) for x in a[c]]
    else: a[c]=pd.to_numeric(a[c].replace('.',np.nan))
a['set']='cloud5'; a.to_csv(O+tag+'.csv',index=False); a[['tic','dr4','ra','dec']].to_csv(O+'list_'+tag+'.csv',index=False)
p=pd.read_csv(O+'passers.csv',dtype={'dr4':'int64'}); p=pd.concat([p[~p.tic.isin(a.tic)],a],ignore_index=True); p.to_csv(O+'passers.csv',index=False)
import prep3
n=pd.read_csv(O+'neighbours.csv',dtype={'source_id':'int64'}); new=a[~a.tic.isin(n.tic)]
def near(r):
    for k in range(6):
        try: return prep3.near((int(r['tic']),r['ra'],r['dec']))
        except Exception as e: err=repr(e)[:120]; time.sleep(5+5*k)
    print('neighbours failed',r['tic'],err,flush=True); return None
with cf.ThreadPoolExecutor(3) as ex: Q=[x for x in ex.map(near,new.to_dict('records')) if x is not None and len(x)]
if Q: pd.concat([n]+Q,ignore_index=True).to_csv(O+'neighbours.csv',index=False)
print('neighbours',{int(x.tic.iloc[0]):len(x) for x in Q},f'{time.time()-t:.0f} s',flush=True)
subprocess.run([sys.executable,'.cache/north/prep3.py','list_'+tag+'.csv','sectors_'+tag+'.json'])
J=json.load(open(O+'sectors.json')); J.update(json.load(open(O+'sectors_'+tag+'.json'))); json.dump(J,open(O+'sectors.json','w')); print('images ready',f'{time.time()-t:.0f} s',flush=True)
subprocess.run([sys.executable,'-u','odds3.py']+[str(x) for x in a.tic]+sys.argv[2:]); print('ALL DONE',f'{time.time()-t:.0f} s')
