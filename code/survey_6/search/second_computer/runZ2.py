# new patches: for every patch whose TESS and Gaia tests are done, get the ZTF histories of the stars still in the running from IRSA, then apply the fixed rules (finC)
import os,sys,time,subprocess,concurrent.futures as cf
D=sys.argv[1]; sys.path.insert(0,os.path.abspath(D)); import finC; from finC import *; import vet3
want=['s%04d-cam%d'%tuple(map(int,x.split('-'))) for x in sys.argv[3:]]; os.nice(5); say(D,'waiting for',len(want),'patches')
def one(q):
    t=time.time(); z=vet3.get('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+%.6f+%.6f+%.6f&FORMAT=csv&BAD_CATFLAGS_MASK=32768'%(q['ra'],q['dec'],1.5/3600),400,4) if not os.path.exists(N+'ztf/%d.csv'%int(q['tic'])) else b'have'
    if z is not None and z!=b'have': open(N+'ztf/%d.csv.t'%int(q['tic']),'wb').write(z); os.replace(N+'ztf/%d.csv.t'%int(q['tic']),N+'ztf/%d.csv'%int(q['tic']))
    return z is not None,time.time()-t
while want:
    for w in list(want):
        f=N+'C1_%s.csv'%w
        if not os.path.exists(f) and os.path.exists(N+'C_%s.csv'%w) and time.time()-os.path.getmtime(N+'C_%s.csv'%w)>60: say(w,'nothing left to ask'); want.remove(w); continue
        if os.path.exists(f) and time.time()-os.path.getmtime(f)>5:
            try:
                t=time.time(); c=pd.read_csv(f); c['bad']=c.bad.fillna(''); a=[q for q in c.to_dict('records') if needs(q)]
                with cf.ThreadPoolExecutor(int(sys.argv[2])) as ex: r=list(ex.map(one,a))
                say(w,'ZTF histories:',sum(x[0] for x in r),'of',len(a),'| %.0f s, %.0f s each'%(time.time()-t,np.mean([x[1] for x in r]) if r else 0)); o=subprocess.run([sys.executable,D+'finC.py',w],capture_output=True,text=True); print(o.stdout.strip()[-1500:],o.stderr.strip()[-600:],flush=True)
            except Exception as e: say(w,'FAILED',repr(e)[:300])
            want.remove(w)
    if want: time.sleep(20)
say('ALL PATCHES DONE')
