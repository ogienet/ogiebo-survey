"""Same search as north.py, but a piece of the download that hangs is asked for again after two minutes, so one dead connection can not stop the run.
usage: python north2.py <tag> <connections> <search threads> 14-1 ..."""
import os, sys, time, json, subprocess, threading, collections, urllib.request, concurrent.futures as cf
N=os.path.dirname(os.path.abspath(__file__))+'/'; STORE='https://stpubdata.s3.amazonaws.com/'; SZ=32<<20; GOT=collections.Counter(); TOT={}; T0=time.time(); HOT=[0,0,False]; os.nice(10)
def say(*a): print(time.strftime('%H:%M:%S'),*a,flush=True)
def card():
    try: t,u=subprocess.run(['/usr/lib/wsl/lib/nvidia-smi','--query-gpu=temperature.gpu,utilization.gpu','--format=csv,noheader,nounits'],capture_output=True,text=True,timeout=20).stdout.split(','); return int(t),int(u)
    except Exception: return 0,0
def watch():
    last=0; lt=time.time()
    while True:
        time.sleep(20); t,u=card(); HOT[0]=t; HOT[1]=max(HOT[1],t); HOT[2]=t>=92 or (HOT[2] and t>87); b=sum(GOT.values()); r=(b-last)/(time.time()-lt); last=b; lt=time.time()
        json.dump(dict(time=time.strftime('%H:%M:%S'),got_GB={k:round(v/1e9,2) for k,v in GOT.items()},size_GB={k:round(v/1e9,2) for k,v in TOT.items()},MB_s=round(r/1e6,1),card_C=t,card_busy=u,hottest=HOT[1],paused=HOT[2],load=open('/proc/loadavg').read().split()[0]),open(N+f'status_{TAG}.tmp','w')); os.replace(N+f'status_{TAG}.tmp',N+f'status_{TAG}.json')
def stream(key,out,n,name):
    U=STORE+key; tot=int(urllib.request.urlopen(urllib.request.Request(U,method='HEAD'),timeout=60).headers['Content-Length']); TOT[name]=tot; have=set()
    def g(a):
        b=min(a+SZ,tot)-1; t0=time.time(); k=0
        while True:
            while HOT[2]: time.sleep(5)
            try:
                r=urllib.request.urlopen(urllib.request.Request(U,headers={'Range':f'bytes={a}-{b}'}),timeout=45); d=bytearray(); t1=time.time()
                while len(d)<b-a+1:
                    x=r.read1(1<<20)
                    if not x: break
                    d+=x
                    if time.time()-t1>240: raise TimeoutError('slow piece')
                if len(d)==b-a+1:
                    if a not in have: have.add(a); GOT[name]+=len(d)
                    return bytes(d)
                e='short'
            except Exception as x: e=repr(x)[:100]
            k+=1
            if time.time()-t0>5400: raise RuntimeError(f'gave up at {a}: {e}')
            time.sleep(min(30,1+2*k))
    ex=cf.ThreadPoolExecutor(n); spare=cf.ThreadPoolExecutor(64)
    def head(a,f):
        fs=[f]; t0=time.time()
        while True:
            done,_=cf.wait(fs,timeout=120,return_when=cf.FIRST_COMPLETED)
            for x in done:
                if x.exception() is None: return x.result()
            fs=[x for x in fs if x not in done]
            if time.time()-t0>5400: raise RuntimeError(f'gave up at {a}')
            while HOT[2]: time.sleep(5)
            say(name,'piece at',round(a/1e9,2),'GB is stuck, asking again'); fs.append(spare.submit(g,a))
    try:
        q=collections.deque()
        for a in range(0,tot,SZ):
            q.append((a,ex.submit(g,a)))
            if len(q)>=n+4: out.write(head(*q.popleft()))
        while q: out.write(head(*q.popleft()))
    finally: ex.shutdown(wait=False,cancel_futures=True); spare.shutdown(wait=False,cancel_futures=True)
def field(f,n,nt):
    s,c=map(int,f.split('-')); name=f's{s:04d}-cam{c}'; o=N+name
    if os.path.exists(o+'.done'): return
    try: os.close(os.open(o+'.lock2',os.O_CREAT|os.O_EXCL))
    except FileExistsError: return
    say(name,'started')
    for k in range(3):
        t=time.time(); GOT[name]=0
        with open(o+'.err','w') as e:
            p1=subprocess.Popen([N+'gunz'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=e); p2=subprocess.Popen([N+'search',o+'.csv','/dev/null',N+'known_tics.txt','13.3','15.4','0.45','2.2','8.5',str(nt)],stdin=p1.stdout,stderr=subprocess.PIPE,text=True); p1.stdout.close(); bad=''
            try: stream(f'mast/hlsp/tglc/s{s:04d}/hlsp_tglc_tess_ffi_{name}_tess_v1_bulk-dl.tar.gz',p1.stdin,n,name)
            except Exception as x: bad=repr(x)[:200]
            try: p1.stdin.close()
            except Exception: pass
            m=p2.stderr.read().strip(); r2=p2.wait(); r1=p1.wait()
        if not bad and r1==0 and r2==0:
            open(o+'.done','w').write(m); d=time.time()-t; say(name,f'{TOT[name]/1e9:.1f} GB in {d:.0f} s = {TOT[name]/1e6/d:.0f} MB/s |',m,f'| card {HOT[0]} C, hottest {HOT[1]} C'); return
        say(name,'try',k+1,'failed:',bad,r1,r2,m[-200:]); time.sleep(30)
if __name__=='__main__':
    TAG=sys.argv[1]; n,nt=map(int,sys.argv[2:4]); threading.Thread(target=watch,daemon=True).start()
    for f in sys.argv[4:]:
        try: field(f,n,nt)
        except Exception as x: say(f,'ERROR',repr(x)[:300])
    say('ALL FIELDS DONE',f'{sum(GOT.values())/1e9:.0f} GB in {(time.time()-T0)/3600:.2f} h'); sys.stdout.flush(); os._exit(0)
