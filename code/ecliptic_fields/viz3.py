import sys, urllib.request, urllib.parse, concurrent.futures as cf, pandas as pd, time
S='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'
CAT={'TESS eclipsing binaries (Prsa 2022)':'J/ApJS/258/16','TESS Objects (Guerrero 2021)':'J/ApJS/254/39','ZTF periodic variables (Chen 2020)':'J/ApJS/249/18','ATLAS variables (Heinze 2018)':'J/AJ/156/241','ASAS-SN variables':'II/366','Gaia DR3 variability':'I/358','KELT false positives (Collins 2018)':'J/AJ/156/234','SuperWASP candidates (Schanche 2019)':'J/MNRAS/483/5534','VSX':'B/vsx','WISE variables (Chen 2018)':'J/ApJS/237/28','Catalina variables (Drake 2014)':'J/ApJS/213/9','LINEAR variables':'J/AJ/146/101','spectroscopic binaries SB9':'B/sb9','Gaia DR3 EB (Mowlavi 2023)':'J/A+A/674/A16','APOGEE binaries (Price-Whelan 2020)':'J/ApJ/895/2','Exoplanet.eu':'B/planets'}
def q(src,ra,dec,rs=10):
    u=S+urllib.parse.urlencode([('-source',src),('-c',f'{ra:.6f}{dec:+.6f}'),('-c.rs',str(rs)),('-out.max','3'),('-out.add','_r')])
    for k in range(3):
        try: return urllib.request.urlopen(u,timeout=60).read().decode(errors='ignore')
        except Exception as e: err=repr(e); time.sleep(2)
    return 'ERR '+err
d=pd.read_csv(sys.argv[1]); d=d[d.name.notna()] if 'name' in d else d
jobs=[(n,s,r) for n,s in CAT.items() for _,r in d.iterrows()]
with cf.ThreadPoolExecutor(6) as ex: R=list(ex.map(lambda j:q(j[1],j[2].ra_deg,j[2].dec_deg),jobs))
res={}
for (n,s,r),t in zip(jobs,R):
    rows=[l for l in t.split('\n') if l and l[0]!='#']; rows=[l for i,l in enumerate(rows) if i>2 or not set(l)<=set('-\t ')]
    k=res.setdefault(n,dict(miss=0,err=0,hit=[]))
    if 'not found' in t: k['miss']+=1
    elif t.startswith('ERR'): k['err']+=1
    elif len(rows)>3: k['hit'].append((r['name'],rows[3][:150] if len(rows)>3 else rows[-1][:150]))
for n,k in res.items(): print(f"{n}: "+('catalog not on this mirror' if k['miss'] else f"{len(k['hit'])} of {len(d)} listed"+(f", {k['err']} lookups failed" if k['err'] else ''))); [print('     ',*h) for h in k['hit']]
