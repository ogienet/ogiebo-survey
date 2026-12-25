import re,urllib.request,urllib.parse,concurrent.futures as cf,json
from s3ls import ls
def one(s):
    P,K=ls(f'mast/hlsp/tglc/s{s:04d}/')
    out={}
    for k,d,n in K:
        m=re.search(r'cam(\d)_tess_v1_bulk-dl.tar.gz$',k)
        if m: out[int(m.group(1))]=(n,d)
    return s,out
with cf.ThreadPoolExecutor(8) as ex: R=dict(ex.map(one,range(1,56)))
json.dump({s:{c:v for c,v in o.items()} for s,o in R.items()},open('work/tglc_sizes.json','w'))
print('sector  cam1 cam2 cam3 cam4 (GB)')
for s in range(1,56): print(s, ' '.join(f"{R[s][c][0]/1e9:7.1f}" if c in R[s] else '     --' for c in (1,2,3,4)), R[s].get(1,('',''))[1])
P,K=ls('mast/hlsp/tglc/target_lists/'); print(len(P),len(K)); print(P[:5]); print(K[:6]); print(sum(k[2] for k in K)/1e9)
