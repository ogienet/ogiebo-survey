# do the Gaia-resolved neighbours themselves dim at the transit times?  Gaia epoch photometry, resolved at <1 arcsec
import sys; sys.path.insert(0,'/home/claude/skeptic3/code'); from lc import *
for sid,tic,lab in ((2784572540906433024,384880905,'co-moving neighbour 11.4"'),(2784574014079749632,384880905,'TARGET'),(64672483672998912,113955503,'red neighbour 6.7"'),(64672487968175616,113955503,'TARGET')):
    f=f'{O}{sid}_EPOCH_PHOTOMETRY.dat' if lab!='TARGET' else f'/home/claude/skeptic2/gaia/{tic}_EPOCH_PHOTOMETRY.dat'; g=pd.read_csv(f); P,T0,D=EP[tic]; Dd=D/24
    print('\n',tic,lab,'n',len(g))
    for b in ('g','bp','rp'):
        x=g[[f'{b}_obs_time',f'{b}_flux',f'{b}_flux_error']].dropna().to_numpy(float)
        if len(x)<5: continue
        t=x[:,0]+2455197.5-2457000; y=x[:,1]/np.median(x[:,1]); e=x[:,2]/np.median(x[:,1]); p=phase(t,P,T0); i=np.abs(p)<.42*Dd; o=np.abs(p)>.6*Dd; s=1.4826*np.median(np.abs(y[o]-np.median(y[o]))); i5=np.abs(phase(t,P,T0+P/2))<.42*Dd
        print(f"  {b}: out-of-dip rms {100*s:.2f}%  median err {100*np.median(e):.2f}%  in-dip points: "+', '.join(f"{24*a:+.2f}h {100*(1-c/np.median(y[o])):.2f}%({100*max(d,s):.2f})" for a,c,d in zip(p[i],y[i],e[i]))+f" | at 0.5: "+', '.join(f"{100*(1-c/np.median(y[o])):.2f}%" for c in y[i5]))
