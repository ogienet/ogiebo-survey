# tide masses put on the corrected depth scale: share of light D = (dip in the raw aperture light) / (true dip from the corrected fit); amplitude from the corrected a/R and b. usage: remass.py first|belt|east TIC...
import sys, os; which=sys.argv[1]; ids=[int(x) for x in sys.argv[2:]]; base={'first':'/home/claude','belt':'/home/claude/belt','east':'/home/claude/east','last2':'/home/claude/last2'}[which]; os.chdir(base); sys.path.insert(0,base)
import glob, re, pickle, numpy as np, pandas as pd; from gauntlet import flux, LD
N=pd.read_csv('work/final3.csv').set_index('tic'); F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); out=[]
O=pd.concat([pd.read_csv(f) for f in (['work/final.csv'] if which!='first' else ['work/final.csv','work/final_21.csv','work/fs1.csv','work/fs2.csv']) if os.path.exists(f)]).drop_duplicates('tic').set_index('tic'); M=pd.concat([pd.read_csv(f) for f in sorted(glob.glob('work/masses*.csv')) if not re.search(r'masses(3|_new|_fin|combo)',f)]).drop_duplicates('tic',keep='first').set_index('tic')
for t in ids:
    n=N.loc[t]; f=F.loc[t]; q=pickle.load(open(f'work/final_{t}.pkl','rb')); a=(n.rho*(n.P*86400)**2*6.674e-8/(3*np.pi))**(1/3); num=den=0
    for b_,x,Y,W,ex,ss in q['B']:
        if b_!='T': continue
        m=flux(x,n.P,n.b,a,n.k,q['U']['T'],ex,ss); A=np.vstack([m,np.ones(len(m))]).T; num+=(W*m*(Y-np.average(Y[m>-1e-9],weights=W[m>-1e-9]))).sum(); den+=(W*m*m).sum()
    D=num/den; amp=lambda r,aR: aR**-3*(1-(r.b/aR)**2); row=dict(tic=t,D=D,k_new=n.k,Rp_new=n.k*f.rfl*9.731)
    if t in M.index and t in O.index:
        o=O.loc[t]; Do=min(1.0,max(o.dil,0.02)); s=(amp(o,o.aR)*Do)/(amp(n,n.aR)*min(1.0,D)); row.update(D_old=o.dil,k_old=o.k,scale=s,mt=M.loc[t].m_tide*s,emt=M.loc[t].em_tide*s,mt_old=M.loc[t].m_tide,emt_old=M.loc[t].em_tide)
    out.append(row)
d=pd.DataFrame(out).set_index('tic'); fn='work/masses3.csv'
if os.path.exists(fn): q=pd.read_csv(fn).set_index('tic'); d=pd.concat([q[~q.index.isin(d.index)],d])
d.to_csv(fn); pd.set_option('display.width',220); print(d.round(3).to_string())
