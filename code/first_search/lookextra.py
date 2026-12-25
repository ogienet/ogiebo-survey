import sys, pickle, numpy as np, pandas as pd, figs, matplotlib.pyplot as plt
D=pd.read_csv('work/derived.csv').set_index('tic'); R=pd.read_csv('work/final.csv').set_index('tic'); F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic')
ids=[int(a) for a in sys.argv[2:]]
for t in ids:
    if t not in figs.D.index:
        row={c:np.nan for c in figs.D.columns}; row['Rp']=R.loc[t].k*F.loc[t].rfl*9.731; row['Tmag']=F.loc[t]['T'] if 'T' in F else np.nan; figs.D.loc[t]=row
figs.LC=3; figs.grid(ids,sys.argv[1],3,'extra',hh=2.6,width=10)
