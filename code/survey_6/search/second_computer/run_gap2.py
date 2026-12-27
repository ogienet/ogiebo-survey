# second look at the last gap: when both patches have their TESS checks, apply the gentler rule to the dips that the strict rule had dropped, then the Gaia and ZTF checks
import os,sys,time,subprocess,glob
CC=os.path.dirname(os.path.abspath(__file__)); F='44-2 44-3'.split(); W=['s%04d-cam%d'%tuple(map(int,f.split('-'))) for f in F]; py=sys.executable; os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'; t0=time.time()
def ready(d): return all(os.path.exists(f'{CC}/{d}/A_{w}.csv') and time.time()-os.path.getmtime(f'{CC}/{d}/A_{w}.csv')>5 for w in W)
while not (ready('north5') and ready('north5_long')):
    time.sleep(15)
    if os.path.exists(CC+'/north5/stop') or time.time()-t0>14400: sys.exit('stopped')
for s,g in (('north5','gentle5S'),('north5_long','gentle5L')):
    r=subprocess.run([py,'-u',CC+'/gentle/gentle.py',CC+'/'+s,CC+'/'+g],capture_output=True,text=True,cwd=CC); print(s,r.stdout[-900:],r.stderr[-300:],flush=True)
P=[subprocess.Popen([py,'-u',CC+'/run_gentle.py',CC+'/'+g+'/',*F],cwd=CC) for g in ('gentle5S','gentle5L')]
while any(p.poll() is None for p in P):
    time.sleep(10)
    if os.path.exists(CC+'/north5/stop'): [p.terminate() for p in P]; break
print('second look of the gap done %.2f h'%((time.time()-t0)/3600))
