import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import *; from cfg16 import _T
import re
rows=[];tic=None
for l in open(O+'extract.log'):
    m=re.match(r'^(\d{6,})\s*$',l)
    if m: tic=int(m[1]); continue
    p=l.split()
    if len(p)==20 and p[0].isdigit(): rows.append([tic]+[float(x) for x in p])
c=['tic','sec','cam','ccd','n','ngood','cad','dx','dy']+[f'F{r}' for r in (1.0,1.5,2.0,2.5,3.0)]+[f'C{r}' for r in (1.0,1.5,2.0,2.5,3.0)]+['ratio','rms']
d=pd.DataFrame(rows,columns=c); d.to_csv(O+'secqa.csv',index=False)
bad=d[(d.rms>.02)|(d.dx.abs()>.25)|(d.dy.abs()>.25)|(d.ratio<.7)|(d.ratio>1.4)]; print(len(d),'sectors; suspicious:'); print(bad[['tic','sec','cam','ccd','n','ngood','cad','dx','dy','C1.0','ratio','rms']].to_string(index=False))
from astropy.io import fits
for r in bad.itertuples():
    f=fits.open(f'{BASE[r.tic]}cut/{r.tic}_s{int(r.sec):04d}.fits',memmap=True); h=f[1].header; F=f[1].data['FLUX']; t=np.array(f[1].data['TIME'],float); k=np.linspace(0,len(F)-1,200).astype(int); im=np.nanmedian(np.array([F[i] for i in k],float),0); print(f"\n{NAME[r.tic]} {r.tic} S{int(r.sec)} cam {int(r.cam)} ccd {int(r.ccd)} lower-left col {h.get('1CRV5P')} row {h.get('2CRV5P')} time {np.nanmin(t):.1f}-{np.nanmax(t):.1f}; median image (rounded):"); print('\n'.join(' '.join(f'{v:6.0f}' for v in row) for row in im)); f.close()
s=d.groupby('tic').agg(c10=('C1.0','median'),c15=('C1.5','median'),c30=('C3.0','median'),nsec=('sec','count')); s['T']=[_T[t].Tmag for t in s.index]; s.to_csv(O+'share.csv'); print(s.loc[[t for t in ORD]].round(3).to_string())
