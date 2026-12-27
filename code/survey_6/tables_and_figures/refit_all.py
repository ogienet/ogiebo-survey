"""every published size fit twice, with the first guess of the length (as published) and with the fitted length: refit_all.py. One star at a time in a process of its own"""
import sys,os,json,subprocess,pandas as pd
R='/home/claude/refit/'
if len(sys.argv)>1:
    base,tic,mode=sys.argv[1],int(sys.argv[2]),sys.argv[3]; c=pd.read_csv('/home/claude/night/repo/candidates.csv').set_index('tic')
    f,w=(('/home/claude/final_fit3.py',{'claude':'first'}.get(base,base)) if base in('claude','belt','east') else ('/home/claude/last2/final_fit3_last2.py','last2') if base=='last2' else (f'/home/claude/{base}/final_fit3n.py','n17')); src=open(f).read()
    a="dur=float(TR.loc[tic].duration_h)/24"; assert src.count(a)==1
    if mode=='new': src=src.replace(a,f"dur={float(c.duration_h[tic])}/24")
    src=src.replace("work/final3_",R+f"pk_{mode}_").replace("fn='work/final3.csv'","fn=os.environ['FIN']"); assert "work/final3" not in src.split('F=pd.read_csv')[0]+src.split("for t in ids")[1] and 'FIN' in src; d='/home/claude' if base=='claude' else f'/home/claude/{base}'
    os.environ.update(FIN=R+f'one_{mode}_{tic}.csv',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'); 
    if base not in('claude','belt','east'): os.environ['MYEPH']='1'
    sys.path.insert(0,d); os.chdir(d); sys.argv=['x',w,str(tic)]; exec(compile(src,f,'exec'))
else:
    W=json.load(open(R+'bases.json'))
    for b,L in W.items():
        for t in L:
            for m in ('old','new'):
                if os.path.exists(R+f'one_{m}_{t}.csv'): continue
                r=subprocess.run(['nice','-n','10',sys.executable,R+'refit_all.py',b,str(t),m],capture_output=True,text=True); 
                if not os.path.exists(R+f'one_{m}_{t}.csv'): print(b,t,m,'FAILED',(r.stderr or r.stdout)[-300:].replace('\n',' '),flush=True)
    print('DONE',flush=True)
