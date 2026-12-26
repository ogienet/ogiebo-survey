# all odds of Survey V in one file: lap/*.odds (typed from the laptop's printouts) and cloud.odds
import glob,pandas as pd
R=[]
for f in sorted(glob.glob('/home/claude/s5/lap/*.odds'))+['/home/claude/v5/cloud.odds']:
    for l in open(f):
        w=l.split()
        if len(w)==3: R.append((int(w[0]),float(w[1]),float(w[2]),'laptop' if '/lap/' in f else 'cloud'))
d=pd.DataFrame(R,columns=['tic','planet','cautious','part']).drop_duplicates('tic',keep='last'); d.to_csv('/home/claude/v5/odds.csv',index=False); print(len(d),'signals;',int(((d.planet>=.895)&(d.cautious>=.695)).sum()),'reach the bar')
