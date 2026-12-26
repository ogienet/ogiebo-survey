import sys,glob,json,re,os,subprocess,pandas as pd,numpy as np,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'/home/claude/known_marion'); from check import known
# every star still in the running: earlier reports by TIC number and by position, SkyDex text, Crockett repository, and eclipsing-star lists
ids=[int(x) for x in sys.argv[1:]]; rows=[]
for f in glob.glob('/home/claude/deep/B_*.part'):
    rows+=[json.loads(l) for l in open(f)]
for f in glob.glob('/home/claude/deep/B_*.csv'): rows+=pd.read_csv(f).to_dict('records')
D={int(r['tic']):r for r in rows if r.get('alive') is True or r.get('alive')=='True'}
S=ids or sorted(D); R='/home/claude/macrogrants/skydex'; T=subprocess.run(['git','-C',R,'grep','-n','-o','-E','(TIC|tic)[ -]?('+'|'.join(map(str,S))+')\\b','origin/main','--','findings'],capture_output=True,text=True).stdout; C=subprocess.run(['grep','-rnoE','\\b('+'|'.join(map(str,S))+')\\b','/home/claude/eumemic/exoplanets','--include=*.md','--include=*.csv','--include=*.json','--include=*.txt'],capture_output=True,text=True).stdout
for t in S:
    r=D[t]; a=known(tic=t,period=r['P'],online=False); b=known(ra=r['ra'],dec=r['dec'],period=r['P'],online=False); m=pd.concat([a,b]).drop_duplicates(['name','source','period_d']) if len(a) or len(b) else a; q=m[m.match==True] if 'match' in m else m
    print(t,'P=%.5f'%r['P'],'T%.1f'%r['T'],'| by number:',a.attrs['status'],'| by position:',b.attrs['status'],'| eclipse flag',a.attrs.get('eclipse_flag'),'| SkyDex',len(re.findall(r'\b%d\b'%t,T)),'| Crockett',len(re.findall(r'\b%d\b'%t,C)),'|',[(x['name'],x['source'],round(float(x['period_d']),5),x['kind'],round(float(x['sep_arcsec']),1) if pd.notna(x.get('sep_arcsec')) else '') for _,x in q.head(3).iterrows()],flush=True)
