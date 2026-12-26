# ordered parallel range download to stdout: pget.py key [nconn] [maxbytes]
import sys,urllib.request,concurrent.futures as cf,time,collections
key=sys.argv[1]; n=int(sys.argv[2]) if len(sys.argv)>2 else 6; mx=int(float(sys.argv[3])) if len(sys.argv)>3 else None
U='https://stpubdata.s3.amazonaws.com/'+key; SZ=16*1024*1024
tot=int(urllib.request.urlopen(urllib.request.Request(U,method='HEAD')).headers['Content-Length']); end=min(tot,mx) if mx else tot
def g(a):
    b=min(a+SZ,end)-1
    for k in range(8):
        try:
            d=urllib.request.urlopen(urllib.request.Request(U,headers={'Range':f'bytes={a}-{b}'}),timeout=60).read()
            if len(d)==b-a+1: return d
        except Exception as e: err=e
        time.sleep(1+2*k)
    raise SystemExit(f'failed {a} {err}')
out=sys.stdout.buffer
with cf.ThreadPoolExecutor(n) as ex:
    q=collections.deque(); it=iter(range(0,end,SZ))
    for a in it:
        q.append(ex.submit(g,a))
        if len(q)>=n+2: out.write(q.popleft().result())
    while q: out.write(q.popleft().result())
