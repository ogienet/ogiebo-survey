import urllib.request,os,time,sys,concurrent.futures as cf
B='https://data.desi.lbl.gov/public/dr1/vac/dr1/mws/iron/v1.0/rv_output/240521/healpix/main/backup/'
def g(p):
    f=f'hp/{p}.fits'
    if os.path.exists(f): return p,os.path.getsize(f)
    for k in range(3):
        try: b=urllib.request.urlopen(f'{B}{p//100}/{p}/rvtab_spectra-main-backup-{p}.fits',timeout=200).read(); open(f,'wb').write(b); return p,len(b)
        except urllib.error.HTTPError as e: 
            if e.code==404: return p,'none'
            time.sleep(3)
        except Exception as e: time.sleep(3)
    return p,'fail'
P=[int(x) for x in sys.argv[1:]]
with cf.ThreadPoolExecutor(4) as ex: print(list(ex.map(g,P)))
