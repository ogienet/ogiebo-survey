# Ogiebo-66: the TESS catalog lists TIC 2047384039 (the number in the light curves) as a duplicate of TIC 315156720, the number used in the paper
import glob, os, re
n=0
for f in sorted(glob.glob('dr4/*.csv')):
    s=open(f).read(); k=len(re.findall(r'(?<!\d)2047384039(?!\d)',s))
    if k: open(f,'w').write(re.sub(r'(?<!\d)2047384039(?!\d)','315156720',s)); n+=k; print(os.path.basename(f),k)
for f in glob.glob('dr4_lc/*2047384039*'): os.rename(f,f.replace('2047384039','315156720')); print(f,'renamed')
print(n,'numbers changed')
