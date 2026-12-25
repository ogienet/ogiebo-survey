import json, urllib.request, urllib.parse, pandas as pd, numpy as np
from names2 import NAME,ORDER,T
req={'service':'Mast.Catalogs.Filtered.Tic','format':'json','params':{'columns':'ID,rad,e_rad,Teff,mass,Tmag','filters':[{'paramName':'ID','values':[str(t) for t in ORDER]}]}}
b=urllib.request.urlopen(urllib.request.Request('https://mast.stsci.edu/api/v0/invoke',data=urllib.parse.urlencode({'request':json.dumps(req)}).encode()),timeout=120).read(); d=pd.DataFrame(json.loads(b)['data']); d['ID']=d.ID.astype(int); d=d.set_index('ID'); r=pd.Series({t:d.rad.get(t,np.nan)/T.Rs[t] for t in ORDER}); print(len(d),'median ratio TIC/Gaia %.3f'%r.median(),'n',r.notna().sum()); print({NAME[t]:round(r[t],2) for t in ORDER if pd.notna(r[t]) and abs(r[t]-1)>.12}); r.to_csv('ticrad.csv')
