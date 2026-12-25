import urllib.request, urllib.parse, urllib.error, io, time, pandas as pd
def tap(q,t=300,tries=8,url='https://gea.esac.esa.int/tap-server/tap/sync'):
    d=urllib.parse.urlencode({'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q}).encode()
    for k in range(tries):
        try: return urllib.request.urlopen(url,d,timeout=t).read().decode()
        except urllib.error.HTTPError as e:
            body=e.read().decode(errors='replace')
            if e.code in (400,404): raise RuntimeError(body[:1500])
            err=f'{e.code} {body[:200]}'
        except Exception as e: err=str(e)
        time.sleep(5+8*k)
    raise RuntimeError('gave up: '+err)
def tapdf(q,**k): return pd.read_csv(io.StringIO(tap(q,**k)))
