# targets_all.csv for the second check: python3 mk_targets.py tic tic ...
import pandas as pd,sys
P={};G={}
for l in open('/home/claude/newpass/laptop1.txt'):
    w=l.split()
    if len(w)>=10 and w[0].isdigit(): P[int(w[0])]=w
for l in open('/home/claude/np2/laptop_gaia.txt'):
    w=l.split()
    if len(w)>=9 and w[0].isdigit(): G[int(w[0])]=w
F=pd.read_csv('/home/claude/np2/work/finalists.csv'); I=dict(pd.read_csv('/home/claude/np2/work/ids2.csv',dtype='int64').values.tolist()); out=[]
for t in map(int,sys.argv[1:]):
    if t in P and t in G: w=P[t]; g=G[t]; assert int(g[1])==I[t],(t,g[1],I[t]); out.append((t,float(w[4]),float(w[5]),float(w[3]),int(g[1]),float(w[1]),float(w[2]),round(float(g[2])*24,3)))
    else: r=F[F.tic==t].iloc[0]; out.append((t,round(r.ra,6),round(r.dec,6),round(r['T'],3),I[t],round(r.P,7),round(r.t0,5),round(r.dur*24,3)))
d=pd.DataFrame(out,columns='tic,ra,dec,Tmag,gaia_dr4,period_d,epoch_btjd,duration_h'.split(',')); d.to_csv('targets_all.csv',index=False); print(d.to_string())
