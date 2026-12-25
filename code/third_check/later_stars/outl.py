import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import *; from lc import phase
from scipy.stats import binom, fisher_exact
E16=dict(EP); E16.update(EP7); rows=[]
for tic in E16:
    P,T0,D=E16[tic]; bs=BASE.get(tic,'/home/claude/skeptic2/'); g=pd.read_csv(f'{bs}gaia/{tic}_EPOCH_PHOTOMETRY.dat')
    for b in ('g','bp','rp'):
        x=g[[f'{b}_obs_time',f'{b}_flux',f'{b}_flux_error']].dropna().to_numpy(float); t=x[:,0]+2455197.5-2457000; y=100*(x[:,1]/np.median(x[:,1])-1); s=1.4826*np.median(np.abs(y-np.median(y))); p=np.abs(phase(t,P,T0))
        for a,q,z in zip(p*24/D,y,y/s): rows.append((tic,b,a,q,z,s))
d=pd.DataFrame(rows,columns=['tic','band','x','y','z','s']); d['inn']=d.x<.45; d['off']=d.x>.6
for th in (3.5,4.5,6.0):
    for b in (('bp',),('rp',),('bp','rp'),('g',)):
        q=d[d.band.isin(b)]; i=q[q.inn]; o=q[q.off]; hi=(i.z>th).sum(); ho=(o.z>th).sum(); lo=(i.z<-th).sum(); print(f"bright by >{th} sigma, {'+'.join(b)}: in dip {hi}/{len(i)} = {100*hi/len(i):.1f}%, outside {ho}/{len(o)} = {100*ho/len(o):.1f}%, one-sided p = {fisher_exact([[hi,len(i)-hi],[ho,len(o)-ho]],alternative='greater')[1]:.3f}")
print(d[(d.inn)&(d.z>3.5)&(d.band!='g')].assign(name=lambda u:[NAME.get(t,'new') for t in u.tic]).round(2).to_string(index=False))
# is the outlier rate tied to neighbours or to the star's own faintness rather than to the dip?
r=d[(d.off)&(d.band!='g')].groupby('tic').apply(lambda u:100*(u.z>4.5).mean()); print('outside-dip bright-outlier rate per star, %:',{NAME.get(t,'new '+str(t)):round(v,1) for t,v in r.items()})
