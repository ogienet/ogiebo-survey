"""planet odds of the signals of the last gap: those that pass every rule, and those without proof of place that Gaia and ZTF allow. gapodds.py field ...  (writes .cache/gapq/C_field.csv, then lapq7.py in batches)"""
import os,sys,subprocess,time,re,numpy as np,pandas as pd
CC=os.path.dirname(os.path.abspath(__file__)); W=os.path.dirname(CC); O=CC+'/gapq/'; os.makedirs(O,exist_ok=True); os.nice(5)
def allow(r):
    v=[(r.get(a),r.get(b)) for a,b in (('zg','ezg'),('zr','ezr'),('zi','ezi'),('Gg','eGg')) if pd.notna(r.get(a)) and pd.notna(r.get(b)) and r.get(b)>0]
    if not v: return True
    w=[1/e**2 for _,e in v]; m=sum(a*b for a,(b,_) in zip(w,v))/sum(w); e=sum(w)**-.5; return (1-m)/e<2.5 and max((1-x)/q for x,q in v)<3
D=sys.argv[1].split(','); done=set(pd.read_csv(CC+'/fpp3/odds3.csv').tic.astype(int)); T=[]
for w in sys.argv[2:]:
    L=[]
    for d in D:
        f=CC+f'/{d}/C_{w}.csv'
        if not os.path.exists(f) or os.path.getsize(f)<50: continue
        c=pd.read_csv(f,dtype={'dr4':'int64','gaia':'int64'}); c['bad']=c.bad.fillna(''); p=c[c.bad=='']; u=c[c.bad.astype(str).str.match(r'^2 on-star not proven \([^)]*\)$')].copy(); u=u[[allow(r) for r in u.to_dict('records')]] if len(u) else u; u=u[u.Rpj.between(.74,2)&(u.teff<9000)]; L+=[p,u]
    a=pd.concat(L,ignore_index=True).drop_duplicates('tic'); a['bad']=''; g=O+f'C_{w}.csv'; a=pd.concat([pd.read_csv(g,dtype={'dr4':'int64','gaia':'int64'}),a],ignore_index=True).drop_duplicates('tic') if os.path.exists(g) else a; a['bad']=''; a.to_csv(g,index=False); T+=[int(t) for t in a.tic if int(t) not in done]
print(len(T),'signals',flush=True); k=0
while T:
    b,T=T[:12],T[12:]; t=time.time(); r=subprocess.run([sys.executable,CC+'/lapq7.py','gap%s%02d'%(sys.argv[2][-1],k)]+[str(x) for x in b],cwd=W,capture_output=True,text=True,env=dict(os.environ,LAPDIR=O)); print(time.strftime('== %H:%M'),'%.0f s'%(time.time()-t)); print(r.stdout+r.stderr[-300:],flush=True); k+=1
print('GAP ODDS DONE')
