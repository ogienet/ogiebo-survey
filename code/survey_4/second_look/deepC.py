"""Second look, stage C: ZTF brightness histories for the stars still in the running, then the test battery again with every band, and the fixed rules (errors scaled by the measured red noise)."""
import sys,os; sys.path.insert(0,'/home/claude/deep'); from deepB import *; import subprocess
def one(r):
    q={k:v for k,v in r.items() if k!='err'}; b=safeC(q); q.update(b)
    if 'err' not in b: q.update(judge2(q))
    return q
def field(w,ex):
    t=time.time(); b=pd.read_csv(D+f'B_{w}.csv'); a=b[b.alive==True].copy() if 'alive' in b else b.iloc[:0]
    if not len(a): pd.DataFrame(columns=['tic','bad']).to_csv(D+f'C_{w}.csv',index=False); say(w,'nobody left'); return
    f=D+f'ask_{w}.csv'; a[['tic','ra','dec']].to_csv(f,index=False); subprocess.run(['python3',N+'ztfb.py',f],stdout=open(D+'ztfb.log','a'),stderr=subprocess.STDOUT); z=sum(os.path.exists(N+f'ztf/{int(x)}.csv') for x in a.tic); R=list(ex.map(one,a.to_dict('records'))); c=pd.DataFrame(R); c['field']=w; c.to_csv(D+f'C_{w}.csv',index=False); bad=c.bad.fillna('?') if 'bad' in c else pd.Series(['?']*len(c)); p=c[bad=='']; u=c[bad.str.match(r'^2 on-star not proven \([^)]*\)$')]
    say(w,'ZTF for',z,'of',len(a),'| pass every rule:',len(p),list(p.tic.astype(int)),'| only on-star unproven:',{int(x.tic):round(x.onstar,1) for x in u.itertuples()},'| failed:',{int(x.tic):x.bad for x in c[(bad!='')&~c.index.isin(u.index)].itertuples()},f'| {time.time()-t:.0f} s')
    for x in c[(bad!='')&~c.index.isin(u.index)].tic:
        for g in glob.glob(N+f'cut/{int(x)}_s*.fits'): os.remove(g)
if __name__=='__main__':
    import multiprocessing as mp
    order=[x.split('/')[-1] for l in open(D+'all.sh') if l.startswith('for f in') for x in l.split(' in ')[1].split(';')[0].split()]; want=[w for w in (sys.argv[1:] or order) if not os.path.exists(D+f'C_{w}.csv')]
    with cf.ProcessPoolExecutor(1,max_tasks_per_child=10,mp_context=mp.get_context('spawn')) as ex:
        while want:
            for w in list(want):
                p=D+f'B_{w}.csv'
                if os.path.exists(p) and time.time()-os.path.getmtime(p)>5:
                    try: field(w,ex)
                    except Exception as e: import traceback; say(w,'FAILED',repr(e)[:300],traceback.format_exc()[-500:])
                    want.remove(w)
            time.sleep(15)
    say('STAGE C DONE')
