import csv, urllib.request, urllib.parse, time, io, sys, concurrent.futures as cf
import pandas as pd, numpy as np
B='/home/claude/skeptic2/'
T=list(csv.DictReader(open(B+'targets_all.csv')))
def tap(q):
    d=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)).encode()
    for k in range(8):
        try:
            return pd.read_csv(io.BytesIO(urllib.request.urlopen('https://gea.esac.esa.int/tap-server/tap/sync',data=d,timeout=180).read()))
        except Exception as e:
            err=str(e)
            try: err+=' '+e.read().decode()[:400]
            except Exception: pass
            time.sleep(4)
    return err
if __name__=='__main__':
    q="select column_name from TAP_SCHEMA.columns where table_name='gaiadr4.gaia_source'"
    r=tap(q)
    print(type(r)); print(list(r.column_name) if hasattr(r,'column_name') else r)
    r=tap("select table_name from TAP_SCHEMA.tables where table_name like 'gaiadr4.%'")
    print(list(r.table_name) if hasattr(r,'table_name') else r)
