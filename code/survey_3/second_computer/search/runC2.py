
"""last checking step, quicker order: the tests that need only TESS and Gaia come first, and only stars that pass those are looked up in ZTF. The rules themselves are unchanged (vet3.judge)."""
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import vet3, bulkg; from vet3 import *
_ztf=vet3.ztf
def cached(t,ra,dec): return _ztf(t,ra,dec) if os.path.exists(N+f'ztf/{int(t)}.csv') else None
vet3.ztf=cached
def run(rows,ex):
    R=[]
    for r,o in zip(rows,ex.map(vet3.safeC,rows)):
        q={**r,**o}
        if 'err' not in o: q.update(judge(q))
        R.append(q)
    return R
def needs(q):
    if 'err' in q and isinstance(q.get('err'),str): return False
    k=q['k_p'] if np.isfinite(q.get('k_p',np.nan)) else np.sqrt(q['depth0']/1.2)
    return not (re.search(r'(^|; )[13678] ',q['bad']) or k*q['rfl']*9.731>2 or not np.isfinite(q['rfl']))
def field(w,ex):
    t=time.time(); b=pd.read_csv(N+f'B_{w}.csv'); b=b[b.okB==True].drop_duplicates('gaia').reset_index(drop=True)
    if not len(b): pd.DataFrame().to_csv(N+f'C_{w}.csv',index=False); say(w,'nothing to test'); return
    g=bulkg.many(b.dr4); G=[onstar(r) for r in b.to_dict('records')]; b=pd.concat([b,pd.DataFrame(G)],axis=1); say(w,len(b),'stars; Gaia histories asked/got',g,b.gclass.value_counts().to_dict(),f'| {time.time()-t:.0f} s'); keep=b[b.gclass.isin(['on-star','undecided'])]
    R=run(keep.to_dict('records'),ex); ask=[q for q in R if needs(q)]; say(w,'TESS and Gaia tests done; still in the running:',len(ask),'of',len(R),f'| {time.time()-t:.0f} s'); pd.DataFrame(R).to_csv(N+f'C1_{w}.csv',index=False)
    with cf.ThreadPoolExecutor(12) as tx: z=list(tx.map(lambda q:_ztf(int(q['tic']),q['ra'],q['dec']) is not None,ask))
    say(w,'ZTF for',sum(z),'of',len(z),f'| {time.time()-t:.0f} s'); ids={int(q['tic']) for q in ask}; R2=run([r for r in keep.to_dict('records') if int(r['tic']) in ids],ex); R=[q for q in R if int(q['tic']) not in ids]+R2
    c=pd.DataFrame(R); rest=b[~b.gclass.isin(['on-star','undecided'])].copy(); rest['bad']='0 '+rest.gclass; c=pd.concat([c,rest],ignore_index=True); c.to_csv(N+f'C_{w}.csv',index=False); p=c[c.bad.fillna('x')=='']; q=c[c.bad.astype(str).str.match(r'^2 on-star not proven \([^)]*\)$')]
    say(w,'battery done:',len(R),'| pass every rule:',len(p),list(p.tic.astype(int)),'| only on-star unproven:',list(q.tic.astype(int)),f'| {time.time()-t:.0f} s')
if __name__=='__main__':
    os.nice(5); os.makedirs(N+'ztf',exist_ok=True); nw=int(sys.argv[1]); want=['s%04d-cam%d'%tuple(map(int,x.split('-'))) for x in sys.argv[2:]]
    with cf.ProcessPoolExecutor(nw) as ex:
        while want:
            for w in list(want):
                if os.path.exists(N+f'B_{w}.csv') and time.time()-os.path.getmtime(N+f'B_{w}.csv')>5:
                    try: os.close(os.open(N+f'C2_{w}.lock',os.O_CREAT|os.O_EXCL))
                    except FileExistsError: want.remove(w); continue
                    try: field(w,ex)
                    except Exception as e: say(w,'FAILED',repr(e)[:400])
                    want.remove(w)
            if want: time.sleep(20)
    say('STAGE C DONE')
