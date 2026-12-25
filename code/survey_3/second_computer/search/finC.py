
"""last part of the last step: add the ZTF depths measured in the cloud (public bulk files) or kept here, and apply the fixed rules. usage: finC.py field ..."""
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import vet3; from vet3 import *
_z=vet3.ztf
def cached(t,ra,dec): return _z(t,ra,dec) if os.path.exists(N+f'ztf/{int(t)}.csv') else None
vet3.ztf=cached
def needs(q):
    if isinstance(q.get('err'),str): return False
    k=q['k_p'] if np.isfinite(q.get('k_p',np.nan)) else np.sqrt(q['depth0']/1.2)
    return not (re.search(r'(^|; )[13678] ',str(q['bad'])) or k*q['rfl']*9.731>2 or not np.isfinite(q['rfl']))
def amp(q):
    """as in the battery: depth in each ZTF colour relative to the TESS model"""
    zt=cached(q['tic'],q['ra'],q['dec'])
    if zt is None: return
    f=q['template']=='free'; b,k=(q['b'],q['k']) if f else (q['b_p'],q['k_p']); a=q['aR'] if f else (q['rho_gaia']*(q['P']*86400)**2*6.674e-8/(3*np.pi))**(1/3); U=LD(q['teff'] if np.isfinite(q['teff']) else 5000.); P=q['P']; win=min(0.32*P,max(1.7*q['dur'],0.09)); d0=-flux(np.array([0.0]),P,b,a,k,U['T'],1e-4,1)[0]
    for fid,bn in ((1,'g'),(2,'r'),(3,'i')):
        s_=series(zt,fid)
        if s_ is None: continue
        X,Y,E=s_; x=ph(X,P,q['t0']); oo=np.abs(x)>0.6*q['dur']; s=np.std(Y[oo]); i=np.abs(x)<win
        if i.sum()<8: continue
        m=flux(x[i],P,b,a,k,U[bn],30/86400,1)
        if (m<-0.2*d0).sum()<2: continue
        q['z'+bn],q['ez'+bn]=wls(m,Y[i],np.full(i.sum(),1/s**2))
if __name__=='__main__':
    Z={}
    if os.path.exists(N+'zcloud.csv'):
        for l in open(N+'zcloud.csv'):
            v=l.strip().split(',')
            if len(v)==7: Z[int(v[0])]=[float(x) if x else np.nan for x in v[1:]]
    for w in sys.argv[1:]:
        c=pd.read_csv(N+f'C1_{w}.csv'); c['bad']=c.bad.fillna(''); R=[]; n=[0,0,0]
        for q in c.to_dict('records'):
            if needs(q):
                t=int(q['tic'])
                if t in Z:
                    for k_,v in zip(('zg','ezg','zr','ezr','zi','ezi'),Z[t]): q[k_]=v
                    n[0]+=1
                elif os.path.exists(N+f'ztf/{t}.csv'): amp(q); n[1]+=1
                else: n[2]+=1; q['noztf']=1
                q.update(judge(q))
            R.append(q)
        c=pd.DataFrame(R); c.to_csv(N+f'C_{w}.csv',index=False); p=c[c.bad.fillna('x')=='']; q=c[c.bad.astype(str).str.match(r'^2 on-star not proven \([^)]*\)$')]; say(w,'ZTF from the cloud / kept here / still missing',n,'| pass every rule:',len(p),list(p.tic.astype(int)),'| only on-star unproven:',len(q),list(q.tic.astype(int)))
