# checks B, C and Z of the second look, for the signals that the gentler rule lets through
import os,sys,time,subprocess
CC=os.path.dirname(os.path.abspath(__file__)); F=sys.argv[1]; L=sys.argv[2:]; py=sys.executable; os.nice(5)
J={'B':[py,'-u',F+'runB.py','5',*L],'C':[py,'-u',F+'runC5.py','3',*L],'Z':[py,'-u',CC+'/runZ2.py',F,'8',*L]}
P={k:subprocess.Popen(c,stdout=open(F+'log_'+k+'.txt','a'),stderr=subprocess.STDOUT,cwd=CC) for k,c in J.items()}; t0=time.time()
while any(p.poll() is None for p in P.values()): time.sleep(10)
print({k:p.returncode for k,p in P.items()},'%.2f h'%((time.time()-t0)/3600))
