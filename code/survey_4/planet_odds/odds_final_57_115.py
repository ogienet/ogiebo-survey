"""planet odds once more with the final mass limits of the papers (and without the bad sectors): nothing shared is written, only odds_final2.csv. reads odds_final_in2.txt (number:tic:M:eM:old odds:old cautious)"""
import os,sys; sys.path.insert(0,os.getcwd()); import odds3; from odds3 import *; import odds,fakes; os.nice(5)
F='.cache/odds_final2.csv'; V=json.load(open(C2+'spectra.json')) if os.path.exists(C2+'spectra.json') else {}; V={int(k):v for k,v in V.items()}; A0=table(rows(),V).set_index('tic',drop=False); LC0=pickle.load(open(C2+'lc.pkl','rb')); N=pd.read_csv(C2+'neighbours.csv',dtype={'source_id':'int64'}); BAD={325056068:[17],71214894:[47],353778520:[84]}; O=pd.read_csv(F).to_dict('records') if os.path.exists(F) else []; done={o['tic'] for o in O}
def temp(): return int(subprocess.run(['/usr/lib/wsl/lib/nvidia-smi','--query-gpu=temperature.gpu','--format=csv,noheader,nounits'],capture_output=True,text=True,timeout=20).stdout)
for a in open('.cache/odds_final_in2.txt').read().split():
    n,t,M,eM,p0,c0=a.split(':'); t=int(t)
    if t in done: continue
    try:
        LC=[l for l in LC0 if l['tic']==t and l['sec'] not in BAD.get(t,[])]; r=A0.loc[t].copy(); P,Tc,ns,q=retime(r,LC); r['P'],r['Tc'],r['nt'],r['qt']=P,Tc,ns,q; m0=(r.Mc,r.eMc); r['Mc'],r['eMc']=float(M),float(eM)
        D=odds.load(r,LC); fac=r.depth0*100/D['depth']
        for c in ('zg','ezg','zr','ezr','zi','ezi','G','eG'): r[c]=r[c]*fac
        o=dict(n=int(n),tic=t,M_first=round(m0[0],1),eM_first=round(m0[1],1),M=float(M),eM=float(eM),old=float(p0),old_c=float(c0))
        for lab,cfg in (('base',{}),('caut',odds.CAUTIOUS)):
            while temp()>85: time.sleep(4)
            odds.CFG.update(odds.BASE); odds.CFG.update(cfg); s=odds.side(r,N); R=odds.run(r,D,s,nb=6,seed=11,keep=[0]); g=odds.groups(R['W']); odds.CFG.update(odds.BASE); o.update({lab+'_'+k:v for k,v in g.items()})
        O.append(o); pd.DataFrame(O).to_csv(F,index=False); d=100*o['caut_planet']-o['old_c']
        print(n,t,'mass %.0f+-%.0f -> %s+-%s'%(m0[0],m0[1],M,eM),'odds %s -> %.1f cautious %s -> %.1f'%(p0,100*o['base_planet'],c0,100*o['caut_planet']),'<<<' if 100*o['caut_planet']<69.5 or 100*o['base_planet']<89.5 else ('<' if abs(d)>2 else ''),flush=True)
    except Exception as e: print(n,t,'FAILED',repr(e)[:200],flush=True)
print('FINAL ODDS DONE',flush=True)
