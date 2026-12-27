#!/bin/bash
# TIC 386744543: all tests again with the joint period (TESS times, Gaia and ZTF together): 2.88443 +- 0.00007, mid-transit 2537.0835 +- 0.0032
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; echo "start $(date +%T)"
python3 - <<'P'
import pandas as pd
P,eP,T,eT=2.88443,.00007,2537.0835,.0032
e=pd.read_csv('/home/claude/np16/work/ephem_all.csv'); m=e.tic==386744543; e.loc[m,['P','Tc','eP','eTc','n','chi2']]=[P,T,eP,eT,3,5.0]; e.to_csv('/home/claude/np16/work/ephem_all.csv',index=False); print(e.to_string())
for f in ('targets_ref.csv','targets_all.csv'):
    p='/home/claude/skeptic34/'+f; r=pd.read_csv(p,dtype={'gaia_dr4':'int64'}); m=r.tic==386744543; r.loc[m,'period_d']=P; r.loc[m,'epoch_btjd']=T-12*P
    if 'eP' in r: r.loc[m,'eP']=eP
    r.to_csv(p,index=False); print(r.to_string())
g=pd.read_csv('/home/claude/np16/work/gauntlet.csv'); m=g.tic==386744543; g.loc[m,'P']=P; g.loc[m,'t0']=T-12*P; g.to_csv('/home/claude/np16/work/gauntlet.csv',index=False); print(g.to_string())
P
cd /home/claude/np16; export PYTHONPATH=/home/claude/np16; IDS="207012440 386744543"
rm -f work/final_a.csv work/final_b.csv; OUTCSV=work/final_a.csv python3 final_fit2.py 207012440 > work/fit_a.txt 2>&1 & OUTCSV=work/final_b.csv python3 final_fit2.py 386744543 > work/fit_b.txt 2>&1 & wait
python3 -c "
import pandas as pd; pd.concat([pd.read_csv('work/final_a.csv'),pd.read_csv('work/final_b.csv')]).to_csv('work/final.csv',index=False)"; cat work/fit_b.txt | tail -3 | cut -c1-400
rm -f work/rvs_results.csv work/twin2.csv; python3 rvbatch.py $IDS > work/rv_all2.txt 2>&1; python3 twin2_last2.py np $IDS > work/twin_2.txt 2>&1; tail -2 work/twin_2.txt | cut -c1-300
python3 finaltests.py $IDS | cut -c1-500; python3 shapetest.py | cut -c1-300; python3 masses.py $IDS | cut -c1-300; echo "measured $(date +%T)"
bash final17.sh > work/final17.txt 2>&1; cat work/final17.txt | cut -c1-500; echo "final $(date +%T)"
cd /home/claude/skeptic34; bash step2b.sh > out/step2b.txt 2>&1; grep -A8 "TIC 386744543:" out/step2b.txt | cut -c1-260
cd /home/claude/skeptic35; rm -f data/ephem_own.csv; export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/home/claude/skeptic35/code SKSET=n DUST=min
for x in wide nbcol extract secqa; do python3 code/$x.py > data/$x.out 2>&1; done; bash chain_n.sh > data/chain.stdout 2>&1; tail -3 data/chain.stdout; echo "all done $(date +%T)"
