"""code/survey_7 for the repository: every program that is new or changed since Data Release 6. A program counts as known when a file of the same name in the repository differs from it only in the names of the batch folders."""
import os,re,glob,shutil,hashlib
R='/home/claude/night/repo/code/'; O='/home/claude/p7/repo7/code/survey_7/'; shutil.rmtree('/home/claude/p7/repo7/code',ignore_errors=True)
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
put([H+'nb/'+f for f in 'plan.py build.py fixrows.py ids.py ids2.py dr3ruwe.py margins.py queue.sh'.split()]+[H+'nb2/'+f for f in ('build2.py','ids3.py','queue2.sh')]+[H+'nb3/'+f for f in ('build3.py','queue4.sh')]+[H+'s7/look7.py'],'signals_just_below_the_bar',True)
put(glob.glob(H+'p7/code7_lap/*'),'second_search_on_the_second_computer',True)
put([H+'lam/'+f for f in 'fetch.py fetch2m.py fetchcol.py fetchdr3.py fetchdr4.py nbx.py'.split()]+[H+'p7/star7.py'],'star_check',True)
nps=[os.path.basename(p) for p in glob.glob(H+'np[0-9]*') if p.split('np')[-1].isdigit() and int(p.split('np')[-1])>=17]; sk=lambda k:[f'skeptic{2*int(b[2:])+k}' for b in nps]
for b in nps: put(sorted(glob.glob(H+b+'/*.py')+glob.glob(H+b+'/*.sh')),'first_check')
for b in sk(2): put(sorted(glob.glob(H+b+'/*.py')+glob.glob(H+b+'/*.sh')+glob.glob(H+b+'/code/*.py')),'second_check')
for b in sk(3): put(sorted(glob.glob(H+b+'/code/*.py')+glob.glob(H+b+'/*.sh')),'third_check')
put([p for p in glob.glob(H+'p7/*.py') if os.path.basename(p) not in ('paper6.py','hand6.py','nums6.py','mkdocx6.py','mkdr6.py','mkreadme6.py','mkrepo6.py','mkcode6.py','mk5_v6.py','reason5.py','cover.py')]+[H+'v6s/tests6.py',H+'p7/run7.sh'],'tables_and_figures',True)
s=0
for p in glob.glob(O+'**/*',recursive=True):
    if os.path.isfile(p):
        s+=os.path.getsize(p); t=open(p,errors='ignore').read()
        for w in ('password','token=','api_key','Bearer '): 
            if w in t: print('LOOK',p,w)
for d in list(os.walk(O,topdown=False)):
    if not os.listdir(d[0]): os.rmdir(d[0])
print(round(s/1e3),'kB')
