import sys, types, concurrent.futures as cf, re
src=open('stageA2.py').read(); i=src.index('def slim'); j=src.index('S={}\ndef one'); exec("import os,io,time,urllib.request,zipfile\nimport numpy as np, pandas as pd\nfrom astropy.io import fits\nfrom cutall import secs\n"+src[i:j])
F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic')
for t in map(int,sys.argv[1:]):
    r=F.loc[t]; ss=secs(r.ra,r.dec)
    with cf.ThreadPoolExecutor(8) as ex: o=list(ex.map(lambda s:slim(t,r.ra,r.dec,s),ss))
    print(t,len(ss),'sectors',sum(x is not None for x in o),'saved')
