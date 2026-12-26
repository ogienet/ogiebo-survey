import pandas as pd,numpy as np,sys,os
from scipy.spatial import cKDTree
xyz=lambda a,b: np.c_[np.cos(np.radians(b))*np.cos(np.radians(a)),np.cos(np.radians(b))*np.sin(np.radians(a)),np.sin(np.radians(b))]
def load(f):
    d=pd.read_csv(f,on_bad_lines='skip',low_memory=False)
    for c in d.columns: d[c]=pd.to_numeric(d[c],errors='coerce')
    return d.dropna(subset=['P','snr','depth','ra','dec']).drop_duplicates('gaia')
def cuts(d,mode):
    g=d[d.snr>8].copy(); bad=np.zeros(len(g),bool)
    for k,idx in g.groupby('ccd').indices.items():
        P=g.P.values[idx]; o=np.argsort(P); Ps=P[o]; n=np.searchsorted(Ps,Ps*1.0012)-np.searchsorted(Ps,Ps*0.9988); lim=max(6,4*len(Ps)*0.0024/np.log(2.2/0.45)); b=np.zeros(len(P),bool); b[o]=n>lim; bad[idx]=b
    g['crowdP']=bad; odd=np.abs(g.dodd-g.deven); eodd=np.hypot(g.eodd,g.eeven); rat=g.dalt/g.depth; old=(g.snr>8.5)&(g.sde>6.0)
    if mode=='old': S=old; O=(odd<3.2*eodd)|(odd<0.12*g.depth); E=(g.dsec<4*g.esec)|(g.dsec<0.1*g.depth); A=(np.hypot(g.c1,g.s1)<0.35*g.depth)|(np.hypot(g.c1,g.s1)<3*g.edepth*0.6)
    else: S=old|((g.snr>12)&(g.sde>4.3)); O=(odd<5*eodd)|(odd<0.35*g.depth); E=(g.dsec<5*g.esec)|(g.dsec<0.15*g.depth); A=(np.hypot(g.c1,g.s1)<0.7*g.depth)|(np.hypot(g.c1,g.s1)<3*g.edepth*0.6)
    cut={'depth':(g.depth>0.0025)&(g.depth<0.045),'snr':S,'crowdP':~g.crowdP,'twophot':(rat.isna())|((rat>0.5)&(rat<1.7)),'oddeven':O,'second':E,'dur':(g.durh>0.7)&(g.durh<4.2),'ntr':(g.ntr>=(6 if mode=='old' else 5))&(g.maxfrac<0.4),'ell':(np.abs(g.c2)<0.12*g.depth)|(np.abs(g.c2)<3*g.edepth*0.5),'sin':A}
    ok=np.ones(len(g),bool); n=[len(d),len(g)]
    for v in cut.values(): ok&=v.values; n.append(int(ok.sum()))
    c=g[ok].copy(); e=d[(d.snr>7)&(d.depth>0)]; T=cKDTree(xyz(e.ra.values,e.dec.values)); L=e.depth.values*10**(-0.4*e['T'].values); near=[]
    for r,x in zip(c.itertuples(),xyz(c.ra.values,c.dec.values)):
        j=np.array(T.query_ball_point(x,np.radians(3/60.)),int); j=j[e.gaia.values[j]!=r.gaia]; q=e.P.values[j]/r.P if len(j) else np.array([]); same=np.min([np.abs(q/z-1) for z in (.5,1,2)],axis=0)<0.0025 if len(j) else np.array([],bool)
        near.append((int(same.sum()),bool((L[j][same]>1.15*r.depth*10**(-0.4*r.T)).any()) if len(j) else False))
    c['ntwin']=[a for a,b in near]; c['blend']=[b for a,b in near]; c=c[~c.blend&(c.ntwin<3)]; n.append(len(c)); return c,dict(zip(['rows','snr>8']+list(cut)+['no louder twin'],n))
if __name__=='__main__':
    d=load(sys.argv[1]); d=d[(d['T']>=13.3)&(d['T']<=15.4)]
    for m in ('old','new'): c,n=cuts(d,m); print(m,n); T={428403686,286726690,163757998,271659818,233954563}; print('  has',sorted(T&set(c.tic.astype(int))))
