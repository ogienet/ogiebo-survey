import csv, json, urllib.request, time, concurrent.futures as cf
B='/home/claude/skeptic8/'
T=list(csv.DictReader(open(B+'targets_all.csv')))
def get(t):
    u=f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={t['ra']}&dec={t['dec']}&radius=0"
    for k in range(5):
        try:
            return t['tic'], json.load(urllib.request.urlopen(u,timeout=90))['results']
        except Exception as e:
            err=str(e); time.sleep(2)
    return t['tic'], err
with cf.ThreadPoolExecutor(6) as ex:
    R=dict(ex.map(get,T))
json.dump(R,open(B+'out/sectors.json','w'))
for t in T:
    r=R[t['tic']]
    print(t['tic'], len(r), [ (int(x['sector']),int(x['camera']),int(x['ccd'])) for x in r] if isinstance(r,list) else r)
