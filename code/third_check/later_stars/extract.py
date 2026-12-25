# independent extraction: difference-background, scene fit on the median image, exact circular apertures
import sys, glob, json, re, warnings, time, os
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import least_squares, nnls
import resource; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import O,BASE,NB as G,SEC,TG
MAXR=lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024
RAD=(1.0,1.5,2.0,2.5,3.0)
PFS={}
for bs in set(BASE.values()):
    PF_={}
    for f in glob.glob(bs+'prf/*.fits'):
        m=re.search(r'prf-(\d)-(\d)-row(\d+)-col(\d+)',f); PF_.setdefault((int(m[1]),int(m[2])),{})[(int(m[3]),int(m[4]))]=f
    PFS[bs]=PF_
PF=None
def prf_at(cam,ccd,row,col,bs=None):
    D=(PFS[bs] if bs else PF)[(cam,ccd)]; rs=sorted({k[0] for k in D}); cs=sorted({k[1] for k in D})
    def br(v,L):
        L=np.array(L); i=int(np.clip(np.searchsorted(L,v)-1,0,len(L)-2)); return L[i],L[i+1],float(np.clip((v-L[i])/(L[i+1]-L[i]),0,1))
    r0,r1,u=br(row,rs); c0,c1,v=br(col,cs); A=np.zeros((117,117))
    for (r,c,w) in ((r0,c0,(1-u)*(1-v)),(r1,c0,u*(1-v)),(r0,c1,(1-u)*v),(r1,c1,u*v)): A+=w*fits.getdata(D[(r,c)]).astype(float)
    g=(np.arange(117)-58)/9.; sp=RectBivariateSpline(g,g,A,kx=3,ky=3,s=0)
    def f(dy,dx):
        z=sp.ev(np.clip(dy,-6.4,6.4),np.clip(dx,-6.4,6.4)); return np.where((np.abs(dx)<6.4)&(np.abs(dy)<6.4),z,0.0)
    return f
def tmag(g,bprp):
    c=np.where(np.isfinite(bprp),bprp,np.nan); t=g-0.00522555*c**3+0.0891337*c**2-0.633923*c+0.0324473; return np.where(np.isfinite(t),t,g-0.43)
def apmask(ny,nx,x0,y0,r,n=15):
    s=(np.arange(n)+0.5)/n-0.5; yy,xx=np.mgrid[:ny,:nx]; m=np.zeros((ny,nx))
    for a in s:
        for b in s: m+=((xx+a-x0)**2+(yy+b-y0)**2<r*r)
    return m/n**2
def run(tic):
    bs=BASE[tic]; ra,dec,sid=TG[tic]; nb=G[G.tic==tic].copy(); nb['T']=tmag(nb.phot_g_mean_mag.values.astype(float),nb.bp_rp.values.astype(float))
    T0=nb[nb.source_id==sid]['T'].iloc[0]; nb['f']=10**(-0.4*(nb['T']-T0)); nb=nb.sort_values('sep').reset_index(drop=True); ti=int(np.where(nb.source_id==sid)[0][0])
    out=[]; info=[]
    for fn in sorted(glob.glob(f'{bs}cut/{tic}_s*.fits')):
        sec=int(fn[-9:-5]); inf=([x for x in SEC[str(tic)] if int(x['sector'])==sec]+[None])[0]
        if inf is None: print('no sector info',tic,sec); continue
        cam,ccd=int(inf['camera']),int(inf['ccd'])
        with fits.open(fn,memmap=False) as h:
            d=h[1].data; t=np.array(d['TIME'],float); q=np.array(d['QUALITY']); F=np.array(d['FLUX'],np.float32); hd=h[1].header; w=WCS(h[2].header)
        c0,r0=hd.get('1CRV5P',1000),hd.get('2CRV5P',1000)
        ok=np.isfinite(t)&np.isfinite(F).all((1,2))&(F.sum((1,2))!=0); t,q,F=t[ok],q[ok],F[ok].astype(np.float64)
        if len(t)<200 or np.median(np.abs(F))<1e-3: print('no signal',tic,sec); continue
        ny,nx=F.shape[1:]; yy,xx=np.mgrid[:ny,:nx]; px,py=w.all_world2pix(nb.ra.values,nb.dec.values,0); x0,y0=px[ti],py[ti]; prf=prf_at(cam,ccd,r0+y0,c0+x0,bs)
        gq=(q&(1|2|4|8|16|32|128|2048|4096|8192|16384|32768))==0
        med=np.median(F[gq],0); D=F-med; r=np.hypot(xx-x0,yy-y0)
        # background change: robust plane on faint pixels away from target
        scene0=sum(fk*prf(yy-b,xx-a) for fk,a,b in zip(nb.f,px,py)); cand=np.argsort(scene0.ravel()); sky=np.zeros(ny*nx,bool); sky[cand[:int(.45*ny*nx)]]=True; sky=sky.reshape(ny,nx)&(r>3.2)
        X=np.c_[np.ones(sky.sum()),(xx[sky]-x0)/6,(yy[sky]-y0)/6]; Y=D[:,sky]; W=np.ones_like(Y)
        Pn=np.linalg.pinv(X); co=Y@Pn.T
        for _ in range(3):
            res=Y-co@X.T; s=1.4826*np.median(np.abs(res),1,keepdims=True)+1e-9; Yc=np.where(np.abs(res)<3.5*s,Y,co@X.T); co=Yc@Pn.T
        full=np.c_[np.ones(ny*nx),((xx-x0)/6).ravel(),((yy-y0)/6).ravel()]; Fc=F-(co@full.T).reshape(F.shape)
        bk=co[:,0]; img=np.median(Fc[gq],0)
        # scene fit: free offset, target group, bright neighbours free, faint fixed ratio
        reg=r<5.0; big=[k for k in range(len(nb)) if k==ti or (nb.f[k]>0.04 and nb.sep[k]>18 and nb.sep[k]<235)]; near=[k for k in range(len(nb)) if k!=ti and nb.sep[k]<=18]; tied=[k for k in range(len(nb)) if k not in big and k not in near]
        def build(dx,dy,m):
            cols=[]
            for k in big:
                z=prf(yy[m]-py[k]-dy,xx[m]-px[k]-dx)
                if k==ti:
                    for j in near: z=z+nb.f[j]*prf(yy[m]-py[j]-dy,xx[m]-px[j]-dx)
                cols.append(z)
            cols.append(sum(nb.f[k]*prf(yy[m]-py[k]-dy,xx[m]-px[k]-dx) for k in tied) if tied else np.zeros(m.sum()))
            cols+=[np.ones(m.sum()),-np.ones(m.sum())]; return np.array(cols).T
        def rf(p):
            A=build(p[0],p[1],reg); s,_=nnls(A,img[reg]); return (A@s-img[reg])/np.sqrt(np.abs(img[reg])+100)
        o=least_squares(rf,[0,0],bounds=([-1.2,-1.2],[1.2,1.2]),diff_step=1e-2); dx,dy=o.x; A=build(dx,dy,reg); s,_=nnls(A,img[reg]); const=s[-2]-s[-1]; ft=s[big.index(ti)]
        # catalogue (Gaia T) scene scaled to one free factor -> second estimate of the dilution
        cat=sum(nb.f[k]*prf(yy-py[k]-dy,xx-px[k]-dx) for k in range(len(nb))); tar=prf(yy-py[ti]-dy,xx-px[ti]-dx)
        Mc=np.c_[cat[reg],np.ones(reg.sum())]; wc=np.ones(reg.sum())
        for _ in range(12):
            c2=np.linalg.lstsq(Mc*wc[:,None],img[reg]*wc,rcond=None)[0]; rc=img[reg]-Mc@c2; sc=1.4826*np.median(np.abs(rc-np.median(rc)))+1e-6; uu=rc/(5*np.hypot(sc,.01*np.abs(img[reg]-c2[1]))); wc=np.where(np.abs(uu)<1,(1-uu**2),1e-3)
        nrej=int((wc<.05).sum())
        fitall=build(dx,dy,np.ones_like(reg))[:, :-2]@s[:-2]; fitall=fitall.reshape(ny,nx)
        L=[];cfF=[];cfC=[]
        for R in RAD:
            m=apmask(ny,nx,x0+dx,y0+dy,R); L.append((Fc*m).sum((1,2))-c2[1]*m.sum()); cfF.append((tar*ft*m).sum()/(fitall*m).sum()); cfC.append((tar*m).sum()/(cat*m).sum())
        L=np.array(L).T
        mb=np.median(bk[gq]); sb=1.4826*np.median(np.abs(bk[gq]-mb)); 
        out.append(dict(sec=sec,t=t,q=q,gq=gq,L=L,bk=(bk-mb),npx=np.array([apmask(ny,nx,x0+dx,y0+dy,R).sum() for R in RAD]),EE=np.array([(tar*apmask(ny,nx,x0+dx,y0+dy,R)).sum() for R in RAD]),nbf=nb[['source_id','sep','T','f']].assign(px=px+dx,py=py+dy),img=img,cfF=np.array(cfF),cfC=np.array(cfC),cad=float(np.median(np.diff(t))),dx=dx,dy=dy,x0=x0,y0=y0,ft=ft,nrej=nrej,ftcat=c2[0],const=const,constcat=c2[1],scat=np.std((fitall+const-img)[reg])/img[reg].max()))
        info.append((sec,cam,ccd,len(t),int(gq.sum()),round(out[-1]['cad']*86400),round(dx,3),round(dy,3),*[round(x,3) for x in cfF],*[round(x,3) for x in cfC],round(ft/c2[0],3),round(out[-1]['scat'],4)))
    np.save(f'{O}{tic}_ap.npy',np.array(out,dtype=object),allow_pickle=True)
    print(tic); print(pd.DataFrame(info,columns=['sec','cam','ccd','n','ngood','cad','dx','dy']+[f'F{r}' for r in RAD]+[f'C{r}' for r in RAD]+['ft/cat','rms']).to_string(index=False),flush=True)
if __name__=='__main__':
    for a in (sys.argv[1:] or TG): t0=time.time(); run(int(a)); print(f'  {time.time()-t0:.0f}s maxRSS {MAXR()} MB',flush=True)
