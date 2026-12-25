import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); import extract as X; from cfg16 import *; from scipy.optimize import nnls
for tic,secs in ((252953399,(20,47,60)),(257063503,(26,80,40)),(400409254,(40,85)),(406537067,(52,78)),(459766716,(21,47)),(14826370,(22,72)),(137479581,(40,59))):
    S=np.load(f'{O}{tic}_ap.npy',allow_pickle=True)
    for s in S:
        if s['sec'] not in secs: continue
        nb=s['nbf']; img=s['img']; inf=[x for x in SEC[str(tic)] if int(x['sector'])==s['sec']][0]
        from astropy.io import fits
        h=fits.getheader(f"{BASE[tic]}cut/{tic}_s{s['sec']:04d}.fits",1); prf=X.prf_at(int(inf['camera']),int(inf['ccd']),h.get('2CRV5P',1000)+s['y0'],h.get('1CRV5P',1000)+s['x0'],BASE[tic]); ny,nx=img.shape; yy,xx=np.mgrid[:ny,:nx]; ti=int(np.where(nb.source_id==TG[tic][2])[0][0]); r=np.hypot(xx-nb.px[ti],yy-nb.py[ti]); reg=r<5.5
        big=[k for k in range(len(nb)) if k==ti or nb.f[k]>.15]; oth=[k for k in range(len(nb)) if k not in big]; A=np.array([prf(yy[reg]-nb.py[k],xx[reg]-nb.px[k]) for k in big]+[sum(nb.f[k]*prf(yy[reg]-nb.py[k],xx[reg]-nb.px[k]) for k in oth),np.ones(reg.sum())]).T; c,_=nnls(A,img[reg]); res=A@c-img[reg]
        flux_exp=15000*10**(-.4*(nb['T'][ti]-10)); print(f"\n{NAME[tic]} {tic} S{s['sec']}: expected target flux {flux_exp:.0f} e/s, free fit {c[big.index(ti)]:.0f}, single-scale fit {s['ftcat']:.0f}; residual rms {np.std(res):.1f} (peak {img[reg].max():.0f})"); print('   star: sep, T, catalogue ratio to target -> fitted ratio to expected target flux | '+' | '.join(f"{nb.sep[k]:.0f}\" T{nb['T'][k]:.1f} {nb.f[k]:.2f}->{c[i]/flux_exp:.2f}" for i,k in enumerate(big) if np.hypot(nb.px[k]-nb.px[ti],nb.py[k]-nb.py[ti])<8.5))
