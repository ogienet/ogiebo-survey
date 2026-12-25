# fill the cache with Gaia epoch photometry from the bulk files for every star the next step will ask for
import sys; sys.path.insert(0,'/home/claude/gbulk'); from fetch import *; from vetlib import gaia_ids
def save(s,CD='/home/claude/east/cache'):
    fn=cachename(s,CD)
    if os.path.exists(fn): return 'have'
    try: d=grab(s)
    except Exception as e: return 'ERR '+repr(e)[:80]
    if d is None or not len(d): return 'none'
    d.to_csv(fn+'.tmp',index=False); os.replace(fn+'.tmp',fn); return str(len(d))
if __name__=='__main__':
    if len(sys.argv)>1: ids=[int(x) for x in sys.argv[1:]]
    else:
        a=pd.read_csv('work/stageA_flag.csv'); a=a[a.okA&(a.nsec_ok>=2)]; done=set(pd.read_csv('work/stageB.csv').gaia); a=a[(a.P<2.3)&(~a.gaia.isin(done))&(a.known==0)].sort_values('P'); idm={}
        for i in range(0,len(a),100): idm.update(gaia_ids(a.gaia.values[i:i+100]))
        ids=[int(v) for v in idm.values() if v]
    from collections import Counter; C=Counter(); t=time.time()
    with cf.ThreadPoolExecutor(3) as ex:
        for r in ex.map(save,ids): C['got' if r.isdigit() else r]+=1
    print(len(ids),dict(C),'%.0f s'%(time.time()-t)); pickle.dump(FT,open(FC,'wb'))
