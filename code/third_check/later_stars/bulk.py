# neighbours' Gaia epoch photometry from the bulk files, saved only in my own folder
import sys, os; sys.dont_write_bytecode=True; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import O
sys.path.insert(0,'/home/claude/gbulk'); os.chdir('/home/claude/gbulk'); from fetch import grab
import resource, time
for s in [int(a) for a in sys.argv[1:]]:
    f=f'{O}{s}_EPOCH_PHOTOMETRY.dat'
    if os.path.exists(f): print(s,'have'); continue
    t=time.time()
    try: d=grab(s)
    except Exception as e: print(s,'ERR',repr(e)[:120],flush=True); continue
    if d is None or not len(d): print(s,'none',flush=True); continue
    d.to_csv(f,index=False); print(s,len(d),'rows %.0f s, maxRSS %d MB'%(time.time()-t,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024),flush=True)
