import sys, io, time, urllib.request, urllib.parse, pandas as pd, numpy as np
U='https://simbad.idia.ac.za/simbad/sim-tap/sync'
def tap(q):
    for k in range(4):
        try: return pd.read_csv(io.BytesIO(urllib.request.urlopen(U,data=urllib.parse.urlencode(dict(request='doQuery',lang='adql',format='csv',query=q)).encode(),timeout=90).read()))
        except Exception as e: err=repr(e); time.sleep(2)
    return err
if __name__=='__main__':
    T=pd.read_csv(sys.argv[1])
    for r in T.itertuples():
        d=tap(f"SELECT oid,main_id,otype,sp_type,nbref,plx_value,ra,dec,DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{r.ra_deg},{r.dec_deg}))*3600 AS sep FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra_deg},{r.dec_deg},{30/3600.})) ORDER BY sep")
        if isinstance(d,str): print(r.name,r.tic,'ERR',d[:100],flush=True); continue
        if not len(d): print(f'{r.name} TIC {r.tic}: nothing in SIMBAD within 30"',flush=True); continue
        for x in d.itertuples():
            s=f'{r.name} TIC {r.tic}: {x.main_id} type {x.otype} sp {x.sp_type} papers {x.nbref} at {x.sep:.1f}"'
            if x.sep<4:
                i=tap(f"SELECT id FROM ident WHERE oidref={x.oid}"); s+=' | names: '+'; '.join(i.id.astype(str)) if not isinstance(i,str) else ''
                b=tap(f"SELECT bibcode,title,\"year\" FROM has_ref JOIN ref ON oidbibref=oidbib WHERE oidref={x.oid}"); s+=' | papers: '+'; '.join(f'{q.bibcode} {str(q.title)[:90]}' for q in b.itertuples()) if not isinstance(b,str) and len(b) else ''
            print(s,flush=True)
