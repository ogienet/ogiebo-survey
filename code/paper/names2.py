# names of all candidates. first 1-14 (number 10 retired: reported first by N. Benoit, 2026-11-20); new ones from 15 by period, weak ones last, also by period
import pandas as pd
OLD={165157353:1,393946979:2,289920797:3,156784318:4,400409254:5,103654754:6,257063503:7,252953399:8,10059391:9,137479581:11,459766716:12,252905402:13,14826370:14}
T=pd.read_csv('/home/claude/plan/table_v2.csv').set_index('tic'); V=pd.read_csv('/home/claude/skeptic3/verdicts.csv'); V=V.drop_duplicates(V.columns[0],keep='last').set_index(V.columns[0]); VD={int(t):str(V.loc[t].iloc[0]) for t in V.index if str(t).isdigit()}
new=[t for t in T.index if t not in OLD]; new=sorted([t for t in new if VD.get(t,'PASS')!='WEAK'],key=lambda t:T.P[t])+sorted([t for t in new if VD.get(t,'PASS')=='WEAK'],key=lambda t:T.P[t])
NUM=dict(OLD); NUM.update({t:15+i for i,t in enumerate(new)}); ORDER=sorted(NUM,key=NUM.get); NAME={t:f'Ogiebo-{NUM[t]}' for t in ORDER}; WEAK=[t for t in ORDER if VD.get(t)=='WEAK']; UNTESTED=[t for t in ORDER if t not in VD]
if __name__=='__main__':
    for t in ORDER: print(NAME[t],t,'P%.4f'%T.P[t],VD.get(t,'(no verdict yet)'))
    print('weak:',[NAME[t] for t in WEAK],'waiting:',len(UNTESTED))
