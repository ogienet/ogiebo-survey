import sys,io,contextlib,pandas as pd,numpy as np,glob; sys.path.insert(0,'/home/claude/known_marion'); from check import known
D='/home/claude/deep/'
def look(tic,ra,dec,P):
    o=[]
    for kw in (dict(tic=int(tic),period=P),dict(ra=ra,dec=dec,period=P)):
        try: d=known(online=False,**kw); o.append((d.attrs.get('status'),d.attrs.get('verdict'),len(d),str(d.attrs.get('mentions'))[:160],str(d.attrs.get('eclipse_flag'))[:100]))
        except Exception as e: o.append(('ERR',repr(e)[:200]))
    return o
if __name__=='__main__':
    C=pd.concat([pd.read_csv(f) for f in glob.glob(D+'C_*.csv')]); 
    for t in map(int,sys.argv[1:]):
        r=C[C.tic==t].iloc[0]; print(t,'P %.6f T %.2f RA %.5f Dec %+.5f Rp %.2f onstar %.1f src %s'%(r.P,r['T'],r.ra,r.dec,r.get('Rpj',np.nan),r.get('onstar',np.nan),r.src)); 
        for x in look(t,r.ra,r.dec,r.P): print('   ',x)
