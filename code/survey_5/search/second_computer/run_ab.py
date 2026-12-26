# checks A and B of the ten patches, in the environment that has their packages (the search itself runs beside it)
import os,sys,time,subprocess
CC=os.path.dirname(os.path.abspath(__file__)); F='16-2 17-2 19-2 18-3 19-1 14-2 18-2 16-1 15-1 14-1'.split(); py=sys.executable; os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'
todo=[f for f in F if not os.path.exists(CC+'/north3_long/A_s%04d-cam%d.csv'%tuple(map(int,f.split('-'))))]
J={'A':[py,'-u',CC+'/north3_long/vet.py',*todo],'B':[py,'-u',CC+'/north3_long/runB.py','5',*F]}
P={k:subprocess.Popen(c,stdout=open(CC+'/north3_long/log_'+k+'.txt','a'),stderr=subprocess.STDOUT,cwd=CC) for k,c in J.items()}
t0=time.time()
while any(p.poll() is None for p in P.values()): time.sleep(20)
print({k:p.returncode for k,p in P.items()},'%.2f h'%((time.time()-t0)/3600))
