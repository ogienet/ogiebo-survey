# keep the spectra step in step with the search: every new passing, unreported signal gets its catalogue look-up, Gaia spectra, mass limit and equal-pair test
import os,sys,time,json,subprocess,pandas as pd
os.chdir('/home/claude/np5'); sh=lambda c:subprocess.run(c,shell=True)
def have(f): return set(pd.read_csv(f).tic.astype('int64')) if os.path.exists(f) else set()
while True:
    done=len([f for f in os.listdir('/home/claude/s5') if f.startswith('C_') and f.endswith('.csv')])
    sh('cd /home/claude/s5 && python3 rows5.py >> rows5.log 2>&1'); ids=[int(x) for x in subprocess.run(['python3','build5.py'],capture_output=True,text=True).stdout.split()]
    a=[t for t in ids if not os.path.exists(f'work/rvs_{t}.zip')]
    if a: sh('python3 rvget.py '+' '.join(map(str,a))+' >> work/rvget.log 2>&1')
    b=[t for t in ids if t not in have('work/rvs_results.csv') and os.path.exists(f'work/rvs_{t}.zip')]
    if b: sh('python3 rvbatch.py '+' '.join(map(str,b))+' >> work/rv_all.txt 2>&1')
    c=[t for t in ids if t not in have('work/twin2.csv') and os.path.exists(f'work/rvs_{t}.zip')]
    if c: sh('python3 twin2_last2.py np '+' '.join(map(str,c))+' >> work/twin.txt 2>&1')
    print(time.strftime('%H:%M:%S'),'fields done',done,'| signals',len(ids),'| new spectra',len(a),len(b),len(c),flush=True)
    if done>=32 and not (a or b or c): print('AUTO DONE',flush=True); break
    if not (a or b or c): time.sleep(90)
