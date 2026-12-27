import sys; sys.path.insert(0,'/home/claude/night/chk/hub3/kit')
from cosmic import net
import warnings; warnings.filterwarnings('ignore')
ra,de,rad=map(float,sys.argv[1:4])
for cat,cols in (('I/355/gaiadr3',['Source','Plx','e_Plx','Gmag','BP-RP','RUWE','Teff']),):
    x=net.vizier(cat,ra,de,rad,cols=cols,tries=2,timeout=60); import pandas as pd; d=list(x.values())[0]; d['Gmag']=pd.to_numeric(d.Gmag,errors='coerce'); d=d[d.Gmag<19.5]; print(d.to_string())
