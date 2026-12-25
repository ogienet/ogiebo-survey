# how much of the hider's disc is covered at the second eclipse, for every hidden-star fit where that test decides; corrected dchi2
import sys, io, contextlib; sys.path.insert(0,'/home/claude/skeptic3/code16'); from blend import *
S=pd.read_csv(O+'second_hidden.csv'); J=pd.read_csv(O+'joint.csv'); rows=[]
def cover(k,b):   # fraction of a disc of radius k behind a unit disc at distance b
    if b+k<=1: return 1.
    if b>=1+k: return 0.
    if k>=1 and b<=k-1: return 1/k**2
    a=np.arccos((b*b+k*k-1)/(2*b*k)); c=np.arccos((b*b+1-k*k)/(2*b)); return (k*k*a+c-.5*np.sqrt(max(0,(-b+k+1)*(b+k-1)*(b-k+1)*(b+k+1))))/(np.pi*k*k)
for tic in ([int(a) for a in sys.argv[1:]] or EP):
    q=S[(S.tic==tic)&(S.fT<.5)]
    if not len(q): continue
    P,T0,D=EP[tic]; F=folded(tic); o=[]
    for r in q.itertuples():
        RB,TB,GB,xB=ms(r.MB); arB=lambda k:(74.6*(r.MB+(0. if k*RB<.12 else np.interp(k*RB,MT[:,1],MT[:,0])))*P**2)**(1/3)/RB; dT=pd.read_csv(O+'aper.csv').query('tic==@tic and r==1.0').cor.iloc[0]; kk=np.sqrt(min(1.,dT/100/r.fT)); c0=None
        ob=fit(F,P,arB,r.fT,'pl',[(min(kk,1.2),b,0,0) for b in (.05,.5,.8)]+[(min(kk*1.3,1.25),1.,0,0)]); k,b=ob.x[0],ob.x[1]; cv=cover(k,b)
        # worst case: largest impact parameter still within dchi2 4 of the best fit for this mass
        bw=b
        for bt in np.arange(b,1.2,.04):
            def res(p,bt=bt):
                out=[]; ar=arB(p[0])*np.exp(p[1])
                for x,y,e,ex in F:
                    m=r.fT*lcm(x-p[2],P,p[0],bt,ar,ex); w=1/e**2; z=y+m; out.append((z-(w*z).sum()/w.sum())/e)
                return np.r_[np.concatenate(out),p[1]/.05]
            oo=least_squares(res,[k,ob.x[2],ob.x[3]],bounds=([.02,-.6,-.02],[1.3,.6,.02]),diff_step=2e-3,x_scale=[.03,.05,.002])
            if 2*oo.cost-2*ob.cost>4: break
            bw=bt; kw=oo.x[0]
        cw=cover(kw if bw>b else k,bw); d=lambda c: r.tot+((r.s-c*r.pred)/r.es)**2-(r.s/r.es)**2; o.append((r.MB,k,b,cv,d(cv),bw,cw,d(cw))); rows.append((tic,r.MB,k,b,cv,r.tot,d(cv),bw,cw,d(cw)))
    m=min(o,key=lambda x:x[4]); w=min(o,key=lambda x:x[7]); print(f"{NAME[tic]} {tic}: "+'  '.join(f"{a[0]:.2f}[k{a[1]:.2f} b{a[2]:.2f} covered {100*a[3]:.0f}%]={a[4]:+.1f}" for a in o)+f" | best {m[4]:+.1f} at {m[0]:.2f}; most off-centre path allowed: {w[7]:+.1f} at {w[0]:.2f} (b {w[5]:.2f}, covered {100*w[6]:.0f}%)",flush=True)
pd.DataFrame(rows,columns=['tic','MB','k','b','cov','tot','tot2','bw','covw','tot2w']).to_csv(O+'cover.csv',index=False)
