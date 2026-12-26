# repaired copy of the checks B, C and Z for the ten patches, in the environment that has their packages; it reads the lists that check A writes in north3_long and works in a folder of its own beside the run there
import os,sys,time,subprocess,shutil
CC=os.path.dirname(os.path.abspath(__file__)); O=CC+'/north3_long/'; F=CC+'/north3_fix/'; L='16-2 17-2 19-2 18-3 19-1 14-2 18-2 16-1 15-1 14-1'.split(); py=sys.executable; os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'
J={'B':[py,'-u',F+'runB.py','5',*L],'C':[py,'-u',F+'runC5.py','3',*L],'Z':[py,'-u',CC+'/runZ.py',F,'8',*L]}
P={k:subprocess.Popen(c,stdout=open(F+'log_'+k+'.txt','a'),stderr=subprocess.STDOUT,cwd=CC) for k,c in J.items()}; t0=time.time()
def sync():
    for l in L:
        n='A_s%04d-cam%d.csv'%tuple(map(int,l.split('-'))); a=O+n
        if os.path.exists(a) and not os.path.exists(F+n) and time.time()-os.path.getmtime(a)>5: shutil.copy(a,F+'.'+n); os.replace(F+'.'+n,F+n)
while any(p.poll() is None for p in P.values()): sync(); time.sleep(10)
print({k:p.returncode for k,p in P.items()},'%.2f h'%((time.time()-t0)/3600))
