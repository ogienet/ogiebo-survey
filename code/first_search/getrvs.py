import sys,time,urllib.request,urllib.parse
from vetlib import gaia_ids; import pandas as pd
a=pd.read_csv('work/stageA_flag.csv').set_index('tic')
for tic in map(int,sys.argv[1:]):
    s=int(gaia_ids([a.loc[tic].gaia])[a.loc[tic].gaia]); u='https://gea.esac.esa.int/data-server/data?'+urllib.parse.urlencode({'RETRIEVAL_TYPE':'EPOCH_SPECTRUM_RVS','ID':f'Gaia DR4 {s}','RELEASE':'Gaia DR4','FORMAT':'csv','DATA_STRUCTURE':'DATAMODEL_STANDARD'})
    for k in range(4):
        try: b=urllib.request.urlopen(u,timeout=250).read(); open(f'work/rvs_{tic}.zip','wb').write(b); print(tic,s,len(b),b[:2]); break
        except Exception as e: print(tic,repr(e)[:100]); time.sleep(4)
