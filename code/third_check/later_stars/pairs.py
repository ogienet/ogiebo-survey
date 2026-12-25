# Gaia dip depth from passages hours apart: in-dip passage minus the same visit's out-of-dip passages (spots cancel); noise from identical pairs outside the dip
import sys, os; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import *; from lc import phase, model, SH, EP
MAXD=.32   # days: passages of one visit
def load_g(tic,path=None):
    g=pd.read_csv(path or f'{BASE[tic]}gaia/{tic}_EPOCH_PHOTOMETRY.dat'); return g
def pairs(tic,b,g,verbose=False):
    P,T0,D=EP[tic]; k,bb,ar=SH[tic]; d=g[[f'{b}_obs_time',f'{b}_flux',f'{b}_flux_error']].dropna().to_numpy(float); d=d[np.argsort(d[:,0])]; t=d[:,0]+2455197.5-2457000; med=np.median(d[:,1]); y=100*(d[:,1]/med-1); e=100*d[:,2]/med; ph=phase(t,P,T0); m=100*model(ph,P,k,bb,ar,45/86400.); d0=100*model(np.array([0.]),P,k,bb,ar,1e-5)[0]
    out=np.abs(ph)>.53*D/24; s=1.4826*np.median(np.abs(y[out]-np.median(y[out]))); good=np.abs(y)<np.where(out,6*s,40)
    # clean pair noise: out-of-dip passage minus mean of its visit mates
    R=[]
    for i in np.where(out&good)[0]:
        j=np.where(out&good&(np.abs(t-t[i])<MAXD)&(np.arange(len(t))!=i))[0]
        if len(j): R.append((y[i]-np.average(y[j],weights=1/e[j]**2))/np.sqrt(e[i]**2+1/np.sum(1/e[j]**2)))
    R=np.array(R); infl=max(1.,1.4826*np.median(np.abs(R))) if len(R)>8 else 1.5; L=[]
    for i in np.where((m>.15*d0))[0]:
        j=np.where(out&good&(np.abs(t-t[i])<MAXD))[0]
        if not len(j): continue
        dy=-(y[i]-np.average(y[j],weights=1/e[j]**2)); er=infl*np.sqrt(e[i]**2+1/np.sum(1/e[j]**2)); L.append((t[i],24*ph[i],dy,er,m[i],len(j)))
    if not L: return None
    L=np.array(L); w=(L[:,4]/d0)/L[:,3]**2; A=(w*L[:,2]).sum()/((L[:,4]/d0)**2/L[:,3]**2).sum(); eA=1/np.sqrt(((L[:,4]/d0)**2/L[:,3]**2).sum()); chi=(((L[:,2]-A*L[:,4]/d0)/L[:,3])**2).sum(); return A,eA,len(L),chi,infl,L,d0,len(R)
if __name__=='__main__':
    rows=[]
    for tic in ([int(a) for a in sys.argv[1:]] or EP):
        g=load_g(tic); print(f"\n{NAME[tic]} {tic}: expected depth at mid-dip {100*model(np.array([0.]),EP[tic][0],*SH[tic],1e-5)[0]:.2f}%")
        for b in ('g','bp','rp'):
            r=pairs(tic,b,g)
            if r is None: print(f"   {b.upper()}: no in-dip passage with a visit mate"); continue
            A,eA,n,chi,infl,L,d0,nr=r; rows.append((tic,b,A,eA,n,d0)); print(f"   {b.upper()}: depth {A:.2f}+-{eA:.2f}% from {n} passages ({A/eA:.1f} sig; chi2 {chi:.1f}/{n-1}; pair noise x{infl:.2f} from {nr} pairs) | "+' '.join(f"{a[1]:+.2f}h:{a[2]:.2f}({a[3]:.2f};exp {a[4]:.2f})" for a in L))
    pd.DataFrame(rows,columns=['tic','band','A','eA','n','exp']).to_csv(O+'pairs.csv',index=False)
