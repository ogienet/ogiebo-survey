"""planet odds of the signals of all northern searches that passed every rule except the proof on the star. batches of 24, best forecast first; stops at 5:15 AM laptop time or when .cache/unp/stop exists"""
import os,sys,subprocess,time
CC=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); W=os.path.dirname(CC); os.nice(5)
T=open(CC+'/unp/order_new.txt').read().split(); F=CC+'/unp/done.txt'; done=set(open(F).read().split()) if os.path.exists(F) else set(); T=[t for t in T if t not in done]; k=20+len(done)//24
while T:
    h=time.localtime(); 
    if os.path.exists(CC+'/unp/stop2') or 5.25<=h.tm_hour+h.tm_min/60<18: print('stopped',time.strftime('%H:%M'),len(T),'left',flush=True); break
    b,T=T[:24],T[24:]; t=time.time(); r=subprocess.run([sys.executable,CC+'/lapq7.py','unp%02d'%k]+b,cwd=W,capture_output=True,text=True,env=dict(os.environ,LAPDIR=CC+'/unp/')); open(CC+'/unp/log.txt','a').write(time.strftime('== %H:%M batch ')+str(k)+' %.0f s\n'%(time.time()-t)+r.stdout+r.stderr[-300:]+'\n'); open(F,'a').write(' '.join(b)+' '); k+=1
print('ALL ODDS DONE',time.strftime('%H:%M'),flush=True)
