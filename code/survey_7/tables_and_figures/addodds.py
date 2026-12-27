"""addodds.py tic:planet:cautious ... : final odds copied from the laptop's odds_final7.csv"""
import sys,pandas as pd,os
f='/home/claude/p7/odds_all.csv'; d=pd.read_csv(f) if os.path.exists(f) else pd.DataFrame(columns=['tic','planet','cautious'])
n=pd.DataFrame([dict(tic=int(a.split(':')[0]),planet=float(a.split(':')[1]),cautious=float(a.split(':')[2])) for a in sys.argv[1:]])
d=(n if not len(d) else pd.concat([d,n])).drop_duplicates('tic',keep='last'); d.to_csv(f,index=False); print(len(d),'stars with final odds'); b=d[(d.planet>=.895)&(d.cautious>=.695)]; print('at the bar',b.tic.tolist())
