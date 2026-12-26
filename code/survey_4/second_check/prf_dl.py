# download the 25 PRF files for each needed camera/ccd (start_s0004)
import json, re, os, urllib.request, concurrent.futures as cf, glob, time
B='/home/claude/skeptic8/'; os.makedirs(B+'prf',exist_ok=True)
S=json.load(open(B+'out/sectors.json')); need=set()
for f in glob.glob(B+'cut/*.fits'):
    b=os.path.basename(f)[:-5]; tic,s=b.split('_s')
    for x in S[tic]:
        if int(x['sector'])==int(s): need.add((int(x['camera']),int(x['ccd'])))
print(sorted(need))
base='https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/'
def lst(cc):
    c,d=cc
    for k in range(3):
        try:
            h=urllib.request.urlopen(f'{base}cam{c}_ccd{d}/',timeout=60).read().decode()
            return [(c,d,x) for x in sorted(set(re.findall(r'tess\d+-prf-\d-\d-row\d+-col\d+\.fits',h)))]
        except Exception as e: time.sleep(1)
    return []
def get(a):
    c,d,n=a; f=B+'prf/'+n
    if os.path.exists(f): return 1
    for k in range(3):
        try:
            b=urllib.request.urlopen(f'{base}cam{c}_ccd{d}/{n}',timeout=60).read(); open(f,'wb').write(b); return 1
        except Exception as e: time.sleep(1)
    return 0
with cf.ThreadPoolExecutor(6) as ex:
    L=sum(ex.map(lst,sorted(need)),[]); print(len(L)); r=list(ex.map(get,L)); print(sum(r))
