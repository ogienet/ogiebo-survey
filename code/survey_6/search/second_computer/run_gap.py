# the last gap of the northern sky (sector 44, cameras 2 and 3): search for years of 0.45 to 10 days, then TESS pictures (A), Gaia (B, C) and ZTF (Z) for the short and the long years, each program waiting for the one before
import os,sys,time,subprocess
CC=os.path.dirname(os.path.abspath(__file__)); F='44-2 44-3'.split(); py=sys.executable; os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'; os.nice(3)
J={('S',''):[py,'-u',CC+'/north5/north4.py','T','16','7',*F]}
for d in ('north5','north5_long'):
    J[('A',d)]=[py,'-u',CC+'/'+d+'/vet.py',*F]; J[('B',d)]=[py,'-u',CC+'/'+d+'/runB.py','4',*F]; J[('C',d)]=[py,'-u',CC+'/'+d+'/runC5.py','3',*F]; J[('Z',d)]=[py,'-u',CC+'/runZ.py',CC+'/'+d+'/','6',*F]
P={k:subprocess.Popen(c,stdout=open(CC+'/'+(k[1] or 'north5')+'/log_'+k[0]+'.txt','a'),stderr=subprocess.STDOUT,cwd=CC) for k,c in J.items()}
t0=time.time()
while any(p.poll() is None for p in P.values()):
    time.sleep(20)
    if os.path.exists(CC+'/north5/stop'):
        for p in P.values(): p.terminate()
        print('stopped by the stop file'); break
print({'/'.join(k):p.returncode for k,p in P.items()},'%.2f h'%((time.time()-t0)/3600))
