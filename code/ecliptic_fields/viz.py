import sys, re, json, time, urllib.request, urllib.parse, concurrent.futures as cf, pandas as pd
S='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'
def q(ra,dec,rs=8,tries=3):
    p=[('-c',f'{ra:.6f}{dec:+.6f}'),('-c.rs',str(rs)),('-out.max','3'),('-out.add','_r'),('-sort','_r')]
    u=S+urllib.parse.urlencode(p)
    for k in range(tries):
        try: return urllib.request.urlopen(u,timeout=170).read().decode(errors='ignore')
        except Exception as e: err=repr(e); time.sleep(3)
    return 'ERR '+err
def parse(t):
    out=[]; cur=None
    for l in t.split('\n'):
        if l.startswith('#Name:'): cur=[l[6:].strip(),'']; out.append(cur)
        elif l.startswith('#Title:') and cur: cur[1]=l[7:].strip()
    seen={}; 
    for n,ti in out: seen.setdefault(n,ti)
    return seen
if __name__=='__main__':
    d=pd.read_csv(sys.argv[1]); d=d[d.name.notna()] if 'name' in d else d
    with cf.ThreadPoolExecutor(4) as ex: R=list(ex.map(lambda r:q(r[0],r[1]),zip(d.ra_deg,d.dec_deg)))
    out={}
    for (i,r),t in zip(d.iterrows(),R):
        c=parse(t); out[r['name']]=c; print(r['name'],int(r.tic),'bytes',len(t),'catalogs',len(c),t[:80] if t.startswith('ERR') else '',flush=True)
        open(f'work/viz_{int(r.tic)}.tsv','w').write(t)
    json.dump(out,open('work/viz14.json','w'))
    allc={}
    for n,c in out.items():
        for k,v in c.items(): allc.setdefault((k,v),[]).append(n)
    for (k,v),n in sorted(allc.items(),key=lambda z:-len(z[1])): print(len(n),k,'|',v[:130],'|',','.join(x.replace('Ogiebo-','') for x in n) if len(n)<14 else 'all')
