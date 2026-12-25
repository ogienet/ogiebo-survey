
import os, sys, time, pickle, ctypes, json, numpy as np, pandas as pd
sys.path.insert(0,os.getcwd()); import phot, odds, fakes, gpu_transit_search as gts; cp=odds.cp
h=ctypes.CDLL('libnvidia-ml.so.1'); h.nvmlInit_v2(); dv=ctypes.c_void_p(); h.nvmlDeviceGetHandleByIndex_v2(0,ctypes.byref(dv))
def temp(): v=ctypes.c_uint(); h.nvmlDeviceGetTemperature(dv,0,ctypes.byref(v)); return v.value
HOT=[0]
def cool():
    t=temp(); HOT[0]=max(HOT[0],t)
    if t>82:
        while temp()>74: time.sleep(3)
T=phot.stars(); LC=pickle.load(open(odds.C+'lc.pkl','rb')); N=pd.read_csv(odds.C+'neighbours.csv',dtype={'source_id':'int64'}); t0=time.time(); KEEP={}
# 1. odds, two sets of assumptions
rows=[]; SC={}; DD={}
def star(r,label,cfg,nb=6,seed=11,**over):
    odds.CFG.update(odds.BASE); odds.CFG.update(cfg); r=r.copy()
    for k,v in over.items(): r[k]=v
    D=DD.get(r['tic']) or odds.load(r,LC); DD[r['tic']]=D; q=odds.side(r,N); R=odds.run(r,D,q,nb=nb,seed=seed,keep=[0,1,2,4,6,9]); g=odds.groups(R['W']); b=R['best']; odds.CFG.update(odds.BASE); s={}
    for j,w,d in R['keep']:
        for k,v in d.items(): s.setdefault((j,k),[]).append(v)
    s={k:np.concatenate(v) for k,v in s.items()}; KEEP[(int(r['n']),label)]=s; med=lambda j,k: float(np.median(s[(j,k)])) if (j,k) in s else np.nan; sd=lambda j,k: float(np.std(s[(j,k)])) if (j,k) in s else np.nan
    if label=='baseline': SC[int(r['tic'])]=R['scale']
    sh=fakes.shape(r,D,R['scale'])
    return dict(n=int(r['n']),tic=int(r['tic']),set=label,**{'p_'+k:v for k,v in g.items()},**{f'w{i}':w for i,w in enumerate(R['W'])},**{f'e{i}':w for i,w in enumerate(R['eW'])},**{f'b{i}':w for i,w in enumerate(b)},noise=R['scale'],nsec=D['nsec'],ndip=D['ndip'],dropped=D['drop'],depth=D['depth'],edepth=D['edepth'],sec=D['sec'],esec=D['esec'],oe=D['oe'],eoe=D['eoe'],share=D['cf'],above_ms=-q['dMS'],chi_held=sh[0],chi_free=sh[1],nbins=D['X'].size,k=med(0,'k'),ek=sd(0,'k'),Rp=med(0,'Rp'),eRp=sd(0,'Rp'),b=med(0,'b'),k_paper=r['k'],Rp_paper=r['Rp'],hid_third=r['hid'],MB=med(6,'MB'),mc=med(6,'mc'),mbd=med(2,'m'))
for _,r in T.iterrows():
    for lab,cfg in (('baseline',{}),('cautious',odds.CAUTIOUS)): cool(); rows.append(star(r,lab,cfg))
    a,b=rows[-2:]; print(f"Ogiebo-{a['n']}: planet {a['p_planet']:.4f} cautious {b['p_planet']:.4f} | hidden planet {a['p_hidden_planet']:.1e} brown dwarf {a['p_brown_dwarf']:.1e} small star {a['p_small_star']:.1e} hidden pair {a['p_hidden_pair']:.1e} background {a['p_background']:.1e} | k {a['k']:.3f}/{a['k_paper']:.3f} Rp {a['Rp']:.2f}/{a['Rp_paper']:.2f} | pair-planet {a['b6']-min(a['b0'],a['b1']):+.0f} third {a['hid_third']:+.0f} | shape {a['chi_held']-a['chi_free']:.1f} | sec {a['sec']:.3f}+-{a['esec']:.3f} oe {a['oe']:.2f}+-{a['eoe']:.2f}",flush=True)
r2=T[T.n==2].iloc[0]
for lab,cfg in (('baseline+LAMOST',{}),('cautious+LAMOST',odds.CAUTIOUS)): rows.append(star(r2,lab,cfg,Mc=1.7,eMc=2.8))
print('Ogiebo-2 with the LAMOST velocities:',[round(x['p_planet'],5) for x in rows[-2:]],[f"{x['p_brown_dwarf']:.1e}" for x in rows[-2:]])
pd.DataFrame(rows).to_csv('odds_all.csv',index=False); pickle.dump(KEEP,open(odds.C+'odds_samples.pkl','wb')); print('ODDS DONE',round(time.time()-t0),'s, hottest',HOT[0],'C',flush=True)
# 3. fakes that get through the paper's own limits
rng=np.random.default_rng(20261223); F=[]; Y=[]
for _,r in T.iterrows():
    D=DD[r['tic']]; sc=SC[int(r['tic'])]
    for kind,m,tr in (('planet',6,3),('hidden pair',8,12),('small star',4,8),('brown dwarf',3,4)):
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
    if int(r['n'])%5==0: print('fakes',len(F),round(time.time()-t0),'s',temp(),'C',flush=True)
F=pd.DataFrame(F); print(pd.DataFrame(Y).groupby('kind')[['passed','tries','draws']].sum()); print(F.groupby('kind').p_planet.describe(percentiles=[.05,.25,.5,.75,.95]).round(3).to_string()); print({k:[float((g.p_planet>x).mean().round(3)) for x in (.5,.9,.95,.99)] for k,g in F.groupby('kind')}); print('FAKES DONE',round(time.time()-t0),'s, hottest',HOT[0],'C')

# 2. blind search
B=[]
for _,r in T.iterrows():
    cool(); t,y,s=fakes.flat(LC,int(r['tic'])); fl=gts.find_planets(t,y,s,passes=2,min_strength=6.5,pmin=.5,pmax=20.,oversample=2,widths=(3,6,12,24,48,96),burst=4e8)
    for i,p in enumerate(fl): B.append(dict(n=int(r['n']),tic=int(r['tic']),rank=i+1,period=p['period'],t0=p['t0'],duration_h=p['duration_h'],strength=p['strength'],depth_ppm=p['depth_ppm'],odd_ppm=p['odd_ppm'],even_ppm=p['even_ppm'],transits=p['transits'],listed=r['P'],ratio=p['period']/r['P'],points=t.size,span_d=t.max()-t.min()))
    print(f"Ogiebo-{int(r['n'])} listed {r['P']:.6f}: "+' | '.join(f"{p['period']:.6f} d ({p['period']/r['P']:.5f}x) strength {p['strength']:.1f} depth {p['depth_ppm']/1e4:.2f}%" for p in fl),flush=True)
pd.DataFrame(B).to_csv('blind_search.csv',index=False); print('SEARCH DONE',round(time.time()-t0),'s, hottest',HOT[0],'C',flush=True)
