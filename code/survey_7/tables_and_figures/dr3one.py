import sys; sys.path.insert(0,'/home/claude/night/chk/hub3/kit')
from cosmic import net
import warnings; warnings.filterwarnings('ignore')
for a in sys.argv[1:]:
    ra,dec=a.split(',')
    x=net.vizier('I/355/gaiadr3',float(ra),float(dec),5,cols=['Source','Plx','e_Plx','Gmag','RUWE','IPDfmp','Solved','Dup'],tries=2,timeout=60); d=list(x.values())[0]; print(a,d.to_string())
