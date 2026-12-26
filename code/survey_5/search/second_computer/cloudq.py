"""odds of signals from the cloud search (rows in .cache/fpp3/<name>.txt) with a short printout: cloudq.py name"""
import os,sys,subprocess,re
W=os.environ['CS_WORKDIR']; CC=W+'/.cache'; n=sys.argv[1]
r=subprocess.run([sys.executable,'-W','ignore',CC+'/run5.py',n+'.txt'],cwd=W,capture_output=True,text=True); open(CC+'/fpp3/run5_'+n+'.log','w').write(r.stdout+r.stderr)
for l in r.stdout.splitlines():
    m=re.match(r'(\d+) P ([\d.]+) .*?planet ([\d.]+) cautious ([\d.]+)',l)
    if m: print(m[1],m[3],m[4],'<<< '+l[:330] if float(m[3])>=.895 and float(m[4])>=.6 else '')
    elif 'failed' in l or 'DONE' in l: print(l[:200])
print(r.stderr[-600:])
