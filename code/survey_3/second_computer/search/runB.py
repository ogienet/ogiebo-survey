
"""second copy of the image step: Gaia questions asked eight at a time, a lock per field so two copies never do the same one"""
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import vet2; from vet2 import *
one=vet2.gaia
def fast(ids):
    ids=[int(x) for x in ids]; fnn=[ids[i:i+100] for i in range(0,len(ids),100)]
    with cf.ThreadPoolExecutor(8) as ex: return pd.concat(list(ex.map(one,fnn)),ignore_index=True).drop_duplicates('gaia')
vet2.gaia=fast
if __name__=='__main__':
    os.nice(5); os.makedirs(N+'cut',exist_ok=True); nw=int(sys.argv[1]); want=['s%04d-cam%d'%tuple(map(int,x.split('-'))) for x in sys.argv[2:]]
    with cf.ProcessPoolExecutor(nw) as ex:
        while want:
            for w in list(want):
                if os.path.exists(N+f'A_{w}.csv') and time.time()-os.path.getmtime(N+f'A_{w}.csv')>5:
                    try: os.close(os.open(N+f'B_{w}.lock',os.O_CREAT|os.O_EXCL))
                    except FileExistsError: want.remove(w); continue
                    try: vet2.stageB(w,ex)
                    except Exception as e: say(w,'FAILED',repr(e)[:400])
                    want.remove(w)
            if want: time.sleep(20)
    say('STAGE B DONE')
