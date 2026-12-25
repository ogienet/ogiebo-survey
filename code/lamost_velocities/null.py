# how often does noise alone give a signal like this? same fit with the clock shifted at random, and with velocities shuffled between nights
from orbit import *
from scipy.optimize import minimize
B,R=data('abs','B',5),data('abs','R',5)
def quick(V,sh=0.0,sn=0.2,sj=0.1):
    v=[];e=[];p=[];n=[];A=[]
    for i,a in enumerate(V):
        for j in range(len(a[0])): v.append(a[0][j]);e.append(np.hypot(a[1][j],sj));p.append(a[2][j]+sh);n.append(a[3][j]);A.append(i)
    v,e,p,n,A=map(np.array,(v,e,p,n,A)); C=np.diag(e**2)+sn**2*(n[:,None]==n[None,:]); X=np.array([-np.sin(2*np.pi*p)]+[(A==i).astype(float) for i in range(len(V))]).T; Ci=np.linalg.inv(C); Q=np.linalg.inv(X.T@Ci@X); b=Q@(X.T@Ci@v); r=v-X@b; return b[0],np.sqrt(Q[0,0]),r@Ci@r,len(v)-X.shape[1]
for sn in (0.0,0.2,0.5,1.0):
    k=quick([B,R],0,sn); rng=np.random.default_rng(5); K=np.array([quick([B,R],s,sn)[0] for s in rng.uniform(0.08,0.92,400)]); print('night drift %.1f km/s: K=%.3f+-%.3f, chi2 %.0f/%d; random clocks: scatter %.3f, |K| as large in %.1f%% of trials'%(sn,k[0],k[1],k[2],k[3],K.std(),100*np.mean(np.abs(K)>=abs(k[0]))))
# nightly means against phase
for nm,a in (('blue',B),('red',R)):
    print(nm); 
    for u in np.unique(a[3]):
        k=a[3]==u; w=1/a[1][k]**2; print('  night %d n=%d phase %.2f to %.2f  v=%.2f+-%.2f'%(u,k.sum(),a[2][k].min(),a[2][k].max(),(w*a[0][k]).sum()/w.sum(),1/np.sqrt(w.sum())))
