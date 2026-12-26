# Jing et al. 2025 (ApJS 277, 15): are the 81 earlier candidates on the list of double-star candidates from LAMOST spectra?
import sys,pandas as pd,time,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'/home/claude/night/chk/hub2/kit'); from cosmic import net
d=pd.read_csv('/home/claude/night/repo/candidates.csv'); n=0
for r in d.itertuples():
    for a in range(3):
        try:
            x=net.vizier('J/ApJS/277/15',r.ra_deg,r.dec_deg,3); n+=1
            for k,y in (x.items() if isinstance(x,dict) else [('',x)]):
                if y is not None and len(y): print(r.name,r.tic,k,' ; '.join(f'{c}={y[c].iloc[0]}' for c in y.columns if c in('_r','ObsID','m_Gaia','Pbin','SNRg')),flush=True)
            break
        except Exception as e: err=repr(e)[:100]; time.sleep(3)
    else: print(r.name,r.tic,'NOT READ',err,flush=True)
print('done',n,'of',len(d),time.strftime('%T'),flush=True)
