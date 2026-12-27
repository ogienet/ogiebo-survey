"""code/survey_6 for the repository: every program that is new or changed since Data Release 5. A program counts as known when a file of the same name in the repository differs from it only in the names of the batch folders."""
import os,re,glob,shutil,hashlib
R='/home/claude/night/repo/code/'; O='/home/claude/p6/repo6/code/survey_6/'; shutil.rmtree('/home/claude/p6/repo6/code',ignore_errors=True)
norm=lambda t:re.sub(r'/home/claude/(np\d*|n17|east|north|last2|belt|deep|s6|s5|s4|work|p6|v5)\b','/home/claude/X',re.sub(r'skeptic\d*b?','skepticN',t)).replace('\r','')
known={}
for p in glob.glob(R+'**/*',recursive=True):
    if os.path.isfile(p): known.setdefault(os.path.basename(p),set()).add(hashlib.md5(norm(open(p,errors='ignore').read()).encode()).hexdigest())
def new(p): return hashlib.md5(norm(open(p,errors='ignore').read()).encode()).hexdigest() not in known.get(os.path.basename(p),set())
def put(files,folder,force=False):
    n=0; os.makedirs(O+folder,exist_ok=True)
    for p in files:
        if os.path.isfile(p) and (force or new(p)): shutil.copy(p,O+folder+'/'+os.path.basename(p)); n+=1
    print(folder,n,sorted(os.listdir(O+folder)))
H='/home/claude/'
put([H+'s6/'+f for f in 'cloudunp.py rows6.py rows7.py seen8.py seen9.py quick.sh regaia.py'.split()],'signals_without_proof_of_place',True)
put(glob.glob(H+'p6/code6_lap/*'),'search/second_computer',True)
for b in ('np12','np13','np14','np15','np16'): put(sorted(glob.glob(H+b+'/*.py')+glob.glob(H+b+'/*.sh')),'first_check')
for b in ('skeptic26','skeptic28','skeptic30','skeptic32','skeptic34'): put(sorted(glob.glob(H+b+'/*.py')+glob.glob(H+b+'/*.sh')+glob.glob(H+b+'/code/*.py')),'second_check')
for b in ('skeptic27','skeptic29','skeptic31','skeptic33','skeptic35'): put(sorted(glob.glob(H+b+'/code/*.py')+glob.glob(H+b+'/*.sh')),'third_check')
put([p for p in glob.glob(H+'p6/*.py') if os.path.basename(p) not in ('zen6.py','bases6.py','hand6_five.py','nums6_five.py','q1.py','mkdocx5.py','reason5.py')]+[H+'v6s/tests6.py',H+'v6s/secout.py',H+'night/redo386.sh',H+'refit/refit_all.py'],'tables_and_figures',True)
s=0
for p in glob.glob(O+'**/*',recursive=True):
    if os.path.isfile(p):
        s+=os.path.getsize(p); t=open(p,errors='ignore').read()
        for w in ('password','token=','api_key','Bearer '): 
            if w in t: print('LOOK',p,w)
for d in list(os.walk(O,topdown=False)):
    if not os.listdir(d[0]): os.rmdir(d[0])
print(round(s/1e3),'kB')
