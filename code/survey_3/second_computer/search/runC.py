
"""second copy of the last step: more Gaia and ZTF questions at once, a lock per field"""
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import vet3, bulkg; from vet3 import *
_ztf=vet3.ztf
if __name__=='__main__':
    os.nice(5); nw=int(sys.argv[1]); want=['s%04d-cam%d'%tuple(map(int,x.split('-'))) for x in sys.argv[2:]]
    with cf.ProcessPoolExecutor(nw) as ex:
        while want:
            for w in list(want):
                if os.path.exists(N+f'B_{w}.csv') and time.time()-os.path.getmtime(N+f'B_{w}.csv')>5:
                    try: os.close(os.open(N+f'C_{w}.lock',os.O_CREAT|os.O_EXCL))
                    except FileExistsError: want.remove(w); continue
                    try:
                        b=pd.read_csv(N+f'B_{w}.csv'); b=b[b.okB==True].drop_duplicates('gaia'); os.makedirs(N+'ztf',exist_ok=True); t=time.time(); g=bulkg.many(b.dr4); say(w,'Gaia histories from the bulk files',g,f'| {time.time()-t:.0f} s')
                        with cf.ThreadPoolExecutor(12) as tx: z=list(tx.map(lambda r:_ztf(int(r['tic']),r['ra'],r['dec']) is not None,b.to_dict('records')))
                        say(w,'ZTF for',sum(z),'of',len(z),f'| {time.time()-t:.0f} s')
                        vet3.stageC(w,ex)
                    except Exception as e: say(w,'FAILED',repr(e)[:400])
                    want.remove(w)
            if want: time.sleep(20)
    say('STAGE C DONE')
