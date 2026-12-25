
import sys,os; sys.path.insert(0,'.cache/north/'); import bulkg, vet3; from vet3 import *
if __name__=='__main__':
    w='s0017-cam2'; b=pd.read_csv(N+f'B_{w}.csv'); b=b[b.okB==True].drop_duplicates('gaia'); t=time.time()
    with cf.ThreadPoolExecutor(12) as tx: z=list(tx.map(lambda r:ztf(int(r['tic']),r['ra'],r['dec']) is not None,b.to_dict('records')))
    say(w,'ZTF for',sum(z),'of',len(z),f'| {time.time()-t:.0f} s')
    with cf.ProcessPoolExecutor(8) as ex: vet3.stageC(w,ex)
