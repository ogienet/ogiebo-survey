"""one block of facts per star, to write the notes from: python3 star5.py [tic ...]"""
import sys,os,re,glob,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/v5'); from bases import B; from scipy.stats import chi2 as C2
T=pd.read_csv('/home/claude/v5/table.csv').set_index('tic'); t5=pd.read_csv('/home/claude/v5/tests5.csv').drop_duplicates('tic',keep='last').set_index('tic'); D=pd.read_csv('/home/claude/v5/second.csv').drop_duplicates('tic',keep='last').set_index('tic')
def rd(f,i=1):
    o=[]
    for b,v in B.items():
        p=f'/home/claude/{v[i]}/data/{f}'
        if os.path.exists(p): o.append(pd.read_csv(p))
    return pd.concat(o)
sh=rd('share.csv').drop_duplicates('tic',keep='last').set_index('tic'); F=rd('fine.csv'); F6=rd('fine67.csv'); LU={}; SI={}; SM={}
for b,v in B.items():
    p=f'/home/claude/{v[1]}/data/'
    if os.path.exists(p+'lumb.out'):
        for m in re.finditer(r'TIC (\d+): E\(B-V\) ([\d.]+).*?above main sequence ([+-][\d.]+) mag \(no dust: ([+-][\d.]+)\); controls 5-95% ([-+.\d]+)\.\.([-+.\d]+), fraction this bright ([\d.]+) \| extra-light share if a double: ([\d.nan-]+) \| GSP-Phot \[M/H\] ([-+.\dnan]+)',open(p+'lumb.out').read()): LU[int(m[1])]=m.groups()[1:]
    if os.path.exists(p+'single2.out'):
        for l in open(p+'single2.out'):
            m=re.search(r'TIC (\d+): (.*)',l)
            if m: SI[int(m[1])]=m[2]
    if os.path.exists(p+'small.out'):
        for l in open(p+'small.out'):
            m=re.match(r'\S+ (\d+): (.*)',l)
            if m: SM[int(m[1])]=m[2]
MD=1.989e30; RS=6.957e8
def t14c(r):   # longest transit on a round orbit for Gaia's star (b=0)
    a=(6.674e-11*r.Ms*MD*(r.P*86400)**2/(4*np.pi**2))**(1/3); return r.P*24/np.pi*np.arcsin(min(1,(1+r.k)*r.Rs*RS/a))
if __name__=='__main__':
    for t in ([int(a) for a in sys.argv[1:]] or list(T.index)):
        r=T.loc[t]; q=t5.loc[t]; d=D.loc[t]; f=F[F.tic==t]; g=f.loc[f.tot2.idxmin()]; gp=f.loc[f.tot.idxmin()]; g6=F6[(F6.tic==t)&(F6.fT>=.5)] if len(F6) else F6; g6=g6.loc[g6.tot2.idxmin()] if len(g6) else None
        print(f"== {t} T {r['T']:.2f} P {r.P:.5f} nsec {int(q.nt)} dist {r.dist:.0f} Teff {r.Teff:.0f} Rs {r.Rs:.2f} Ms {r.Ms:.2f} Rp {r.Rp:.2f}±{r.eRp:.2f} b {r.b:.2f}±{r.eb:.2f} Teq {r.Teq:.0f} T14 {r.T14:.2f} (max {t14c(r):.2f}) RUWE {r.ruwe:.2f} share {sh.c15.get(t,np.nan):.2f}")
        print(f"   on {q.onstar:.1f} | color chi2 {q.chi:.1f}/{int(q.nd)} p {C2.sf(q.chi,q.nd) if q.nd>0 else 1:.3f} g-red {q.g_red:+.2f} g {q.g} r {q.r} i {q.i} G {q.G} BP {q.BP} RP {q.RP} | alt {q.oe:+.1f} (2nd {d.oe:+.1f}) sec {q.sec:+.1f} | times chi2 {q.chi2t:.1f} of {int(q.nt)} | twin {q.twin:.1f}")
        print(f"   masses tides {r.Mt:.0f}±{r.eMt:.0f} spectra {r.Mv:.0f}±{r.eMv:.0f} all {r.M:.0f}±{r.eM:.0f} lim {r.lim3:.0f} | bright {LU.get(t)}")
        print(f"   hidden pair {g.tot2:.1f} at {g.MB:.2f} Msun share {g.fT:.2f} body {g.Rc:.2f} RJ | hidden star with planet {gp.tot:.1f} share {gp.fT:.2f} body {gp.Rc:.2f} RJ"+(f" | two thirds {g6.tot2:.1f} share {g6.fT:.2f} body {g6.Rc:.2f}" if g6 is not None else ''))
        print(f"   second check dP {d.dP_sig:+.1f} ({d.dP_sig_scaled:+.1f} scaled) size {d.ratio:.3f} off {d.off:.1f}\" | {SI.get(t,'')[:190]}"); print('   '+SM.get(t,'')[:300])
