# lumpen() from joint.py on its own, so that other scripts can use it without rerunning the scan
# finer scan of the hidden-star mass with dip shape + colour + main-sequence position of the remaining star, all relative to a planet on the seen star
import sys; sys.path.insert(0,'/home/claude/skeptic9/code'); from blend import *
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): import lumb
from lumb import ridge
def lumpen(tic,MB):
    g=GR.loc[tic]; E=EBV[tic]; mu=-5*np.log10(g.parallax/100)
    if MB is None: GA=g.phot_g_mean_mag; xA=g.bp_rp
    else:
        RB,TB,GB,xB=ms(MB); c=np.interp(xB,[.5,.8,1.,1.4,1.7,2.,2.4,2.8,3.3,3.9],[.21,.33,.44,.65,.80,1.05,1.40,1.85,2.45,3.1]); BPB=GB+c+mu+3.1*E; RPB=GB+c-xB+mu+1.85*E; G_=10**(-.4*g.phot_g_mean_mag)-10**(-.4*(GB+mu+2.45*E)); b_=10**(-.4*g.phot_bp_mean_mag)-10**(-.4*BPB); r_=10**(-.4*g.phot_rp_mean_mag)-10**(-.4*RPB)
        if min(G_,b_,r_)<=0: return np.nan,np.nan
        GA=-2.5*np.log10(G_); xA=-2.5*np.log10(b_/r_)
    if not np.isfinite(ridge(g.bp_rp-1.25*E)[0]): return 0.,0.   # star hotter than the comparison stars: brightness gives no vote
    cA=xA-1.25*E
    if cA<.45: return np.nan,np.nan
    m,p,k=ridge(cA)
    if not np.isfinite(m): return np.nan,np.nan
    d=GA-mu-2.45*E-m; s=max(p[3]/1.645 if d>0 else -p[0]/1.645,.15); return d,(d/s)**2
