import sys, json, glob, time, urllib.request, numpy as np, pandas as pd; from astropy.coordinates import SkyCoord; import astropy.units as u
A=pd.read_csv('work/stageA_flag.csv').drop_duplicates('tic').set_index('tic')
def deg(t):
    if t.RA.dtype==object or str(t.RA.dtype).startswith('str'):
        c=SkyCoord(t.RA.astype(str).values,t.Dec.astype(str).values,unit=(u.hourangle,u.deg)); return c.ra.deg,c.dec.deg
    return t.RA.values.astype(float),t.Dec.values.astype(float)
L={}
p=pd.read_csv('data/pscomp.csv'); L['confirmed planet']=(p.ra.values.astype(float),p.dec.values.astype(float),p.pl_name.values)
t=pd.read_csv('data/toi.csv'); r,d=deg(t); L['TOI']=(r,d,t.TOI.values)
t=pd.read_csv('data/ctoi.csv'); r,d=deg(t); L['CTOI']=(r,d,t.CTOI.values)
e=pd.read_csv('data/gaia_dr4_exocand.csv'); L['Gaia DR4 planet cand']=(e.ra.values.astype(float),e.dec.values.astype(float),e.solution_type.values)
rows=[]
for l in open('data/ultrasat_cand.txt'):
    q=l.split()
    if len(q)>8 and q[0].isdigit():
        try: rows.append((float(q[2]),float(q[3]),q[0]))
        except ValueError: pass
L['ULTRASAT cand']=tuple(np.array(x) for x in zip(*rows)); L['ULTRASAT cand']=(L['ULTRASAT cand'][0].astype(float),L['ULTRASAT cand'][1].astype(float),L['ULTRASAT cand'][2])
def web(url,t=60):
    for k in range(3):
        try: return urllib.request.urlopen(url,timeout=t).read().decode(errors='ignore')
        except Exception as e: err=repr(e); time.sleep(2)
    return 'ERR '+err
if __name__=='__main__':
    for tic in map(int,sys.argv[1:]):
        r=A.loc[tic]; hits=[]
        for n,(ra,dec,nm) in L.items():
            s=np.hypot((ra-r.ra)*np.cos(np.radians(r.dec)),dec-r.dec)*3600; k=np.where(s<45)[0]; hits+=[f'{n} {nm[i]} at {s[i]:.0f}"' for i in k]
        v=web(f'https://vsx.aavso.org/index.php?view=api.list&ra={r.ra}&dec={r.dec}&radius=0.0125&format=json')
        try: v=[(o.get('Name'),o.get('VariabilityType'),o.get('Period'),o.get('RA2000')) for o in json.loads(v).get('VSXObjects',{}).get('VSXObject',[])] if 'VSXObject"' in v else []
        except Exception as e: v=v[:120]
        x=web(f'https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json',90)
        try: j=json.loads(x); ex={k:len(j.get(k,[])) for k in ('tois','ctois','planet_parameters','files','spectroscopy','imaging','time_series')}; ex={k:n for k,n in ex.items() if n}
        except Exception: ex=x[:80]
        print(tic,'| lists:',hits or 'none','| VSX(45"):',v or 'none','| ExoFOP:',ex or 'nothing on file',flush=True)
