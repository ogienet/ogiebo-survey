"""code/survey_5 for the repository: every program that is new or changed since Data Release 4, sorted into folders. A program counts as known when a file of the same name in the repository differs from it only in the names of the batch folders."""
import os,re,glob,shutil,hashlib
R='/home/claude/night/repo/code/'; O='/home/claude/v5/repo5/code/survey_5/'; shutil.rmtree('/home/claude/v5/repo5/code',ignore_errors=True)
norm=lambda t:re.sub(r'/home/claude/(np\d*|n17|east|north|last2|belt|deep|s5|s4|work)\b','/home/claude/X',re.sub(r'skeptic\d*b?','skepticN',t)).replace('\r','')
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
put([H+'s5/'+f for f in 'search5.c run5.sh run5b.sh longA.py longB.py longC.py sel5.py rows5.py lines5.py lapknown.py'.split()]+[H+'pget.py'],'search',True)
put(glob.glob(H+'v5/code5_lap/*.py'),'search/second_computer',True)
put(sorted(glob.glob(H+'np10/*.py')+glob.glob(H+'np10/*.sh'))+[H+f for f in ('mkbatch.sh','batch6.sh','batch6m.sh','redo.sh','mk6.py','lap2fin.py')]+[H+'np5/auto5.py',H+'retime/retime.sh'],'first_check')
put(sorted(glob.glob(H+'skeptic22/*.py')+glob.glob(H+'skeptic22/*.sh')+glob.glob(H+'skeptic22/code/*.py')),'second_check')
put(sorted(glob.glob(H+'skeptic23/code/*.py')+glob.glob(H+'skeptic23/*.sh')),'third_check')
put([p for p in glob.glob(H+'v5/*.py')+glob.glob(H+'v5/*.sh') if os.path.basename(p) not in ('zen5.py',)],'tables_and_figures',True)
s=0
for p in glob.glob(O+'**/*',recursive=True):
    if os.path.isfile(p):
        s+=os.path.getsize(p); t=open(p,errors='ignore').read()
        for w in ('password','token=','api_key','Bearer '): 
            if w in t: print('LOOK',p,w)
print(round(s/1e3),'kB')
