# are the candidates in the lists of Kostov et al. 2025 (ApJS 279, 50)? and in other named lists of VizieR: El-Badry et al. 2021 wide pairs, VSX, ASAS-SN, Gaia variability
import sys,pandas as pd,time,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'/home/claude/night/chk/hub2/kit'); from cosmic import net
d=pd.read_csv('/home/claude/p6/newall.csv'); d=d[d.name!='x']; T={'kostov':'J/ApJS/279/50','elbadry':'J/MNRAS/506/2269','vsx':'B/vsx/vsx','asassn':'II/366/catalog','lamost_bin':'J/ApJS/277/15'}
for k,t in T.items():
    for r in d.itertuples():
        for a in range(3):
            try:
                x=net.vizier(t,r.ra,r.dec,5)
                
                for n,y in (x.items() if isinstance(x,dict) else [('',x)]):
                    if y is not None and len(y): print(k,r.ids,n,len(y),'|',' ; '.join(f'{c}={y[c].iloc[0]}' for c in list(y.columns)[:10])[:300],flush=True)
                break
            except Exception as e: err=repr(e)[:100]; time.sleep(3)
        else: print(k,r.ids,'NOT READ',err,flush=True)
    print(k,'done',time.strftime('%T'),flush=True)
