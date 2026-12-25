import urllib.request, pandas as pd, numpy as np
x=urllib.request.urlopen(urllib.request.Request('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',data=b"-source=J/ApJS/258/26/table4\n-c=211.795078 +43.871131\n-c.rs=3\n-out=**\n-out.max=500\n"),timeout=120).read().decode()
open('zhang_raw.tsv','w').write(x); H=[l for l in x.split('\n') if l.startswith('#')]; L=[l for l in x.split('\n') if l and not l.startswith('#')]; z=pd.DataFrame([l.split('\t') for l in L[3:]],columns=L[0].split('\t')); print(len(z)); print([h for h in H if 'Column' in h or 'Title' in h or 'Name' in h][:80]); print(L[1]); 
for c in z.columns: z[c]=pd.to_numeric(z[c].str.strip(),errors='coerce') if c not in ('Teff',) else z[c]
z.to_csv('zhang.csv',index=False); print(z.describe().T[['count','mean','min','max']].round(3).to_string())
