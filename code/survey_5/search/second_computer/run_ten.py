# the ten patches of Survey III, years of 2.2 to 10 days: search, then TESS pictures (A), Gaia (B, C) and ZTF (Z), each program waiting for the one before
import os,sys,time,subprocess
CC=os.path.dirname(os.path.abspath(__file__)); F='16-2 17-2 19-2 18-3 19-1 14-2 18-2 16-1 15-1 14-1'.split(); py=sys.executable; os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'
J={'S':[py,'-u',CC+'/north3/north4.py','T','16','7',*F],'A':[py,'-u',CC+'/north3_long/vet.py',*F],'B':[py,'-u',CC+'/north3_long/runB.py','3',*F],'C':[py,'-u',CC+'/north3_long/runC5.py','3',*F],'Z':[py,'-u',CC+'/runZ.py',CC+'/north3_long/','8',*F]}
P={k:subprocess.Popen(c,stdout=open(CC+'/north3_long/log_'+k+'.txt','a'),stderr=subprocess.STDOUT,cwd=CC) for k,c in J.items()}
t0=time.time()
while any(p.poll() is None for p in P.values()): time.sleep(20)
print({k:p.returncode for k,p in P.items()},'%.2f h'%((time.time()-t0)/3600))
