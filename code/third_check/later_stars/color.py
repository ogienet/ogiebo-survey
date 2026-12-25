# depth by colour with own baseline (weighted local linear in time within +-25 d, same ZTF object) and an empirical null from fake phases
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from lc import *; from rotn import ztf
def base(t,y,grp,inn,w):
    out=np.full(len(t),np.nan)
    for g in np.unique(grp):
        k=np.where(grp==g)[0]; o=k[~inn[k]]; medall=np.median(y[o]) if len(o) else np.nan
        for i in k:
            q=o[(np.abs(t[o]-t[i])<w)&(o!=i)]
            if len(q)>=6: u=(t[q]-t[i])/w; W=(1-np.abs(u)**3)**3; med=np.median(y[q]); s=1.4826*np.median(np.abs(y[q]-med))+1e-6; W=W*(np.abs(y[q]-med)<4*s); out[i]=np.sum(W*y[q])/W.sum() if W.sum()>0 else med
            elif len(o)>=8: out[i]=medall
    return out
RES=[]
LIST=[int(a) for a in sys.argv[1:]] or list(EP)
for tic in LIST:
    P,T0,D=EP[tic]; Dd=D/24; k,b,ar=SH[tic]; tess=pd.read_csv(O+'aper.csv'); tess=tess[(tess.tic==tic)&(tess.r==1.0)].iloc[0]; print(f"\n{NAME[tic]} TIC {tic}: TESS depth at mid-dip {tess.cor:.2f}+-{tess.ecor:.2f}%")
    ser={}
    for nm,a in ztf(tic).items(): ser['z'+nm]=(a[:,0]+69.184/86400,a[:,1],a[:,2],a[:,3],30.)
    gg=pd.read_csv(f'{BASE[tic]}gaia/{tic}_EPOCH_PHOTOMETRY.dat')
    for bn in ('g','bp','rp'):
        x=gg[[f'{bn}_obs_time',f'{bn}_flux',f'{bn}_flux_error']].dropna().to_numpy(float); m=np.median(x[:,1]); ser['G'+bn]=(x[:,0]+2455197.5-2457000,x[:,1]/m,x[:,2]/m,np.zeros(len(x)),40.)
    for nm,(t,y,e,g,ex) in ser.items():
        ph=phase(t,P,T0); inn=np.abs(ph)<.55*Dd; B=base(t,y,g,inn,25. if nm[0]=='z' else 60.); r=y/B-1; ok=np.isfinite(r); t_,r_,e_,ph_=t[ok],r[ok],e[ok],ph[ok]; oo=np.abs(ph_)>.55*Dd; s=1.4826*np.median(np.abs(r_[oo]-np.median(r_[oo]))); sx=np.sqrt(max(s**2-np.median(e_[oo])**2,0)); W=1/(e_**2+sx**2); good=(np.abs(r_)<np.where(oo,5*s,.25)); 
        d0=model(np.array([0.]),P,k,b,ar,1e-5)[0]
        def fit(phx,sel):
            m=model(phx[sel],P,k,b,ar,ex/86400.)/d0; o=m==0; w=W[sel]; yy=r_[sel]; mu=(w[o]*yy[o]).sum()/w[o].sum(); z=yy-mu; den=(w*m*m).sum()
            return (np.nan,np.nan,0) if den<=0 else (-100*(w*m*z).sum()/den,100/np.sqrt(den),int((m>.5).sum()))
        d,de,n=fit(ph_,good)
        if n<1: print(f"   {nm}: none in dip"); continue
        nul=[]
        for f in np.linspace(.09,.91,83):
            p2=phase(t_,P,T0+f*P); q=fit(p2,good&oo); 
            if q[2]>=max(1,n/3): nul.append(q[0]/q[1])
        ns=max(1.0,1.4826*np.median(np.abs(np.array(nul)-np.median(nul)))) if len(nul)>10 else 1.5; er=de*ns; RES.append(dict(tic=tic,band=nm,d=d,e=er,n=n)); i=(np.abs(ph_)<.5*Dd)&good
        pts=sorted(zip(24*ph_[i],-100*r_[i],100*np.sqrt(1/W[i]),t_[i])); print(f"   {nm}: {d:.2f}+-{er:.2f}% (n={n}, null x{ns:.2f}, rms {100*s:.2f}%) vs TESS {(d-tess.cor)/np.hypot(er,tess.ecor):+.1f} sig"+('   pts: '+' '.join(f"{a:+.2f}h:{b_:.1f}({c:.1f})" for a,b_,c,_ in pts) if len(pts)<=26 else ''),flush=True)
pd.DataFrame(RES).to_csv(O+('color.csv' if len(LIST)==len(EP) else 'color_sel.csv'),index=False)
R=pd.DataFrame(RES); wl={'zg':472,'zr':634,'zi':789,'Gg':640,'Gbp':520,'Grp':780}
for tic in LIST:
    q=R[R.tic==tic]; 
    if len(q)<2: continue
    bl=q[q.band.isin(['zg','Gbp'])]; rd=q[q.band.isin(['zr','zi','Grp','Gg'])]; f=lambda z: wm(z.d,z.e) if len(z) else (np.nan,np.nan,0,0); a,b_=f(bl),f(rd); c=f(q); print(f"TIC {tic}: blue (g,BP) {a[0]:.2f}+-{a[1]:.2f}  red (r,i,RP,G) {b_[0]:.2f}+-{b_[1]:.2f}  all {c[0]:.2f}+-{c[1]:.2f} (chi2 {c[2]:.1f}/{c[3]}) TESS {pd.read_csv(O+'aper.csv').query('tic==@tic and r==1.0').cor.iloc[0]:.2f}")
