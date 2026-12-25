import sys; sys.path.insert(0,'/home/claude/n17'); import pandas as pd, numpy as np, mktables as M, json
f=pd.read_csv('/home/claude/skeptic5/data/fine.csv'); HP=f.groupby('tic').tot2.min().to_dict(); print({t:round(HP[t],1) for t in M.ORDER})
for t in M.ORDER: assert (HP[t]<9)==(t in M.W),(t,HP[t])
a,b,c,S=M.tables(HP); print(a);print();print(b);print();print(c); json.dump(dict(t7=a,t8=b,t9=c,S={str(k):v for k,v in S.items()},HP={str(k):float(v) for k,v in HP.items()},NUM={str(k):v for k,v in M.NUM.items()}),open('/home/claude/n17/tables.json','w'))
T=M.T; print(T.loc[M.ORDER][['dist','Rp','P','M','eM','lim3','ax1','ax05','ax2','Mroche','K1','tunc27']].round(3).to_string())
