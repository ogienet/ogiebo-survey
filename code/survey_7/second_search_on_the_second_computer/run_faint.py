# fields of later TESS sectors: search for years of 0.45 to 10 days, then TESS pictures (A), Gaia (B, C) and ZTF (Z) for the short and the long years, then the gentler rule and the same checks for what it lets through
# usage: run_second.py TAG 48-1 48-2 ...   folders secTAG, secTAG_long, gentTAG_S, gentTAG_L; stop file secTAG/stop
import os,sys,time,subprocess,shutil
CC=os.path.dirname(os.path.abspath(__file__)); TAG=sys.argv[1]; F=sys.argv[2:]; W=['s%04d-cam%d'%tuple(map(int,f.split('-'))) for f in F]; py=sys.executable; os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'; os.nice(3); t0=time.time()
A,B,GS,GL=(CC+'/'+x for x in ('sec'+TAG,'sec'+TAG+'_long','gent'+TAG+'_S','gent'+TAG+'_L'))
def setup(d,src,files):
    os.makedirs(d,exist_ok=True)
    for f in files:
        if os.path.exists(src+'/'+f) and not os.path.lexists(d+'/'+f): shutil.copy2(src+'/'+f,d+'/'+f)
    for f in ('cut','gaia','ztf','distutils'):
        if not os.path.lexists(d+'/'+f): os.symlink(CC+'/north/'+f,d+'/'+f)
P=('vet.py','vet2.py','vet3.py','runB.py','runC5.py','finC.py','bulkg.py','judged_before.txt','known_periods.csv','tess_stars2px.py','gunz','gaia_files.json')
setup(A,CC+'/north5',P+('search4','known_tics.txt','north4.py')); setup(B,CC+'/north5_long',P); setup(GS,CC+'/gentle5S',P); setup(GL,CC+'/gentle5L',P)
v=open(B+'/vet.py').read(); open(B+'/vet.py','w').write(v.replace('/.cache/north5/','/.cache/sec'+TAG+'/')); assert '/.cache/sec'+TAG+'/' in open(B+'/vet.py').read()
J={('S',A):[py,'-u',A+'/north4.py','T','16','7',*F]}
for d in (A,B):
    J[('A',d)]=[py,'-u',d+'/vet.py',*F]; J[('B',d)]=[py,'-u',d+'/runB.py','4',*F]; J[('C',d)]=[py,'-u',d+'/runC5.py','3',*F]; J[('Z',d)]=[py,'-u',CC+'/runZ2.py',d+'/','6',*F]
start=lambda k:subprocess.Popen(J[k],stdout=open(k[1]+'/log_'+k[0]+'.txt','a'),stderr=subprocess.STDOUT,cwd=CC)
P1={k:start(k) for k in J if k[0]=='S'}
def halt(L):
    if os.path.exists(A+'/stop'):
        for p in L: p.terminate()
        print('stopped by the stop file'); sys.exit()
def free_gb(): return int([l for l in open('/proc/meminfo') if l.startswith('MemAvailable')][0].split()[1])/1e6
def says(f,x):
    try: return x in open(f).read()
    except Exception: return False
# the checks start when the run before them is over (two sets of checks at once would need too much memory) and when at least 5 GB are free, but no later than after 80 minutes
prev={'E1':['gentle5S/log_Z.txt','gentle5L/log_Z.txt'],'E2':['gentE1_S/log_Z.txt','gentE1_L/log_Z.txt']}.get(TAG,[]); t1=time.time()
while time.time()-t1<4800 and not (all(says(CC+'/'+f,'ALL PATCHES DONE') for f in prev) and any(os.path.exists(f'{A}/{w}.done') for w in W) and free_gb()>5): time.sleep(20); halt(P1.values())
print('checks start %.2f h after the search, %.1f GB free'%((time.time()-t0)/3600,free_gb()),flush=True)
for k in J:
    if k[0]!='S': P1[k]=start(k); time.sleep(3)
def ready(d): return all(os.path.exists(f'{d}/A_{w}.csv') and time.time()-os.path.getmtime(f'{d}/A_{w}.csv')>5 for w in W)
while not (ready(A) and ready(B)): time.sleep(15); halt(P1.values())
P2=[]
for s,g in ((A,GS),(B,GL)):
    r=subprocess.run([py,'-u',CC+'/gentle/gentle9.py',s,g],capture_output=True,text=True,cwd=CC); open(g+'/log_G.txt','a').write(r.stdout+r.stderr); P2.append(subprocess.Popen([py,'-u',CC+'/run_gentle2.py',g+'/',*F],cwd=CC,stdout=open(g+'/log_R.txt','a'),stderr=subprocess.STDOUT))
while any(p.poll() is None for p in [*P1.values(),*P2]): time.sleep(20); halt([*P1.values(),*P2])
print('done %.2f h'%((time.time()-t0)/3600),{k[0]:p.returncode for k,p in P1.items()},[p.returncode for p in P2])
