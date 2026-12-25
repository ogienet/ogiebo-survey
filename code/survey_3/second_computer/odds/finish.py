
"""Last two checks on the 39 candidates. Waits until nothing else uses the graphics card, then: (1) invented planets and look-alikes with a known answer, (2) a search of every star that is not told the period."""
import os, sys, time, pickle, json, subprocess, numpy as np, pandas as pd
def card():
    v=subprocess.run(['/usr/lib/wsl/lib/nvidia-smi','--query-gpu=temperature.gpu,utilization.gpu','--format=csv,noheader,nounits'],capture_output=True,text=True,timeout=20).stdout.split(','); return int(v[0]),int(v[1])
t00=time.time(); free=0; seen=[]
while free<4:
    try: c=card()
    except Exception as e: c=(99,99)
    seen.append(c); free=free+1 if c[1]<20 and c[0]<74 else 0
    if time.time()-t00>11*3600: print('the card never came free',seen[-5:]); sys.exit()
    time.sleep(15)
print('card free after',round((time.time()-t00)/60),'minutes of waiting',time.strftime('%H:%M'),flush=True)
sys.path.insert(0,os.getcwd()); import phot, odds, fakes, gpu_transit_search as gts; cp=odds.cp
HOT=[0]; last=[0.]
def cool():
    if time.time()-last[0]<4: return
    t=card()[0]; HOT[0]=max(HOT[0],t)
    if t>84:
        while card()[0]>76: time.sleep(5)
    last[0]=time.time()
T=phot.stars(); LC=pickle.load(open(odds.C+'lc.pkl','rb')); N=pd.read_csv(odds.C+'neighbours.csv',dtype={'source_id':'int64'}); O=pd.read_csv('odds_final.csv'); SC=dict(O[O.set=='baseline'][['tic','noise']].values); t0=time.time()
rng=np.random.default_rng(20261223); F=[]; Y=[]
for _,r in T.iterrows():
    D=odds.load(r,LC); sc=float(SC[r['tic']])
    for kind,m,tr in (('planet',5,3),('hidden pair',6,12),('small star',4,8),('brown dwarf',3,4)):
        tries=draws=ok=0
        while ok<m and tries<m*tr:
            cool(); f=fakes.fake(kind,r,D,N,sc,rng); tries+=1
            if f is None: draws+=6000; continue
            draws+=f[3]['draws']
            if not f[3]['passes']: continue
            sh=fakes.shape(f[0],f[1],sc)
            if sh[0]-sh[1]>10: continue
            ok+=1; W=odds.run(f[0],f[1],f[2],nb=2,N=2**21,seed=int(rng.integers(1e9))); g=odds.groups(W['W']) if W['W'].sum()>0 else {k:np.nan for k in odds.GROUP}
            F.append(dict(n=int(r['n']),kind=kind,depth=f[3]['depth'],t14=f[3]['t14'],truth=json.dumps({k:round(float(v),3) for k,v in f[3].items() if k in('Rp','MB','mc','f','m','b','k')}),noise=W['scale'],**{'p_'+k:v for k,v in g.items()},**{f'b{i}':w for i,w in enumerate(W['best'])}))
        Y.append(dict(n=int(r['n']),kind=kind,passed=ok,tries=tries,draws=draws))
    pd.DataFrame(F).to_csv('fake_test.csv',index=False); pd.DataFrame(Y).to_csv('fake_yield.csv',index=False)
    if int(r['n'])%8==0: print('fakes',len(F),round(time.time()-t0),'s',flush=True)
F=pd.DataFrame(F); print(pd.DataFrame(Y).groupby('kind')[['passed','tries','draws']].sum()); print(F.groupby('kind').p_planet.describe(percentiles=[.05,.25,.5,.75,.95]).round(3).to_string()); print({k:[float((g.p_planet>x).mean().round(3)) for x in (.5,.9,.95,.99)] for k,g in F.groupby('kind')}); print('FAKES DONE',round(time.time()-t0),'s, hottest',HOT[0],'C',flush=True)
B=[]
for _,r in T.iterrows():
    cool(); t,y,s=fakes.flat(LC,int(r['tic'])); fl=gts.find_planets(t,y,s,passes=2,min_strength=6.5,pmin=.5,pmax=20.,oversample=2,widths=(3,6,12,24,48,96),burst=4e8)
    for i,p in enumerate(fl): B.append(dict(n=int(r['n']),tic=int(r['tic']),rank=i+1,period=p['period'],t0=p['t0'],duration_h=p['duration_h'],strength=p['strength'],depth_ppm=p['depth_ppm'],odd_ppm=p['odd_ppm'],even_ppm=p['even_ppm'],transits=p['transits'],listed=r['P'],ratio=p['period']/r['P'],points=t.size,span_d=t.max()-t.min()))
    pd.DataFrame(B).to_csv('blind_search.csv',index=False); print(f"Ogiebo-{int(r['n'])} listed {r['P']:.6f}: "+' | '.join(f"{p['period']:.6f} d ({p['period']/r['P']:.5f}x) strength {p['strength']:.1f} depth {p['depth_ppm']/1e4:.2f}%" for p in fl),flush=True)
B=pd.DataFrame(B); a=B[B['rank']==1]; print('strongest signal at the listed period:',int((abs(a.ratio-1)<1e-4).sum()),'of',len(a)); print('second signals above 7.3:',B[(B['rank']==2)&(B.strength>7.3)][['n','period','strength','depth_ppm','transits']].to_string(index=False)); print('ALL DONE',round(time.time()-t0),'s, hottest',HOT[0],'C',time.strftime('%H:%M'))
