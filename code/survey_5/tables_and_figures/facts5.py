"""every number that the text of paper V quotes, from the result files"""
import sys,os,re,json,glob,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/v5'); import mk5 as M; from bases import B
T=M.T.loc[M.ORDER].copy(); W=M.W; HP=M.hidden(); S=M.small(); X={}
nm=lambda t:f'@{t}@'
def lst(L,f=nm):
    L=[f(t) for t in L]; return L[0] if len(L)==1 else ', '.join(L[:-1])+' and '+L[-1]
word=lambda n:['no','one','two','three','four','five','six','seven','eight','nine','ten','eleven','twelve','thirteen','fourteen','fifteen','sixteen','seventeen','eighteen','nineteen','twenty'][n] if n<=20 else str(n)
X['N']=len(T); X['weak']=len(W); X['solid']=len(T)-len(W); X['first']=min(M.NUM.values()); X['last']=max(M.NUM.values())
for k,c,n in (('T','T',1),('P','P',2),('Rp','Rp',2),('dist','dist',0),('Teq','Teq',0),('Teff','Teff',0),('T14','T14',1)): X[k+'min'],X[k+'max']=round(float(T[c].min()),n),round(float(T[c].max()),n); X[k+'mint'],X[k+'maxt']=int(T[c].idxmin()),int(T[c].idxmax())
X['below80']=[int(t) for t in T.index if T.lim3[t]<80]; X['below80solid']=[t for t in X['below80'] if t not in W]; X['tight']=[(int(t),round(float(v))) for t,v in T.lim3.sort_values().head(8).items()]
X['starsig_low']=[(int(t),round(S[t],1)) for t in sorted(T.index,key=lambda t:S[t])[:8]]
c=np.array([M.ODDS[t] for t in T.index]); X['notplanet']=round(float((1-c[:,0]/100).sum()),1); X['notplanet_cautious']=round(float((1-c[:,1]/100).sum()),1); X['oddsmin']=round(float(c[:,0].min()),1); X['cautmin']=round(float(c[:,1].min()),1)
X['HPlow']=[(int(t),round(HP[t],1)) for t in sorted([t for t in T.index if t not in W],key=lambda t:HP[t])[:8]]; X['HPweak']=[(int(t),round(HP[t],1)) for t in M.ORDER if t in W]
def cat(f,i=1):
    o=[]
    for b,v in B.items():
        p=f'/home/claude/{v[i]}/data/{f}'
        if os.path.exists(p): o.append(pd.read_csv(p).assign(base=b))
    return pd.concat(o)
f67=cat('fine67.csv').groupby('tic').tot2.min(); X['two_thirds']=[(int(t),round(float(f67[t]),1)) for t in M.ORDER if t not in W and t in f67.index and f67[t]<9]
ev=lo=0; ex=0.; few=[]
for b,v in B.items():
    for l in open(f'/home/claude/{v[1]}/data/single2.out'):
        m=re.search(r'TIC (\d+): sectors (\d+); dips with enough clean data (\d+).*?>3s (\d+), 2-3s (\d+), <2s (\d+) \(chance predicts ([\d.]+)\)',l)
        if m and int(m[1]) in M.NUM: ev+=int(m[3]); lo+=int(m[6]); ex+=float(m[7]); few.append((int(m[3]),int(m[1])))
X['dips'],X['lowdips'],X['expdips']=ev,lo,round(ex); X['fewdips']=sorted(few)[:6]; X['mostdips']=sorted(few)[-3:]
D=pd.read_csv('/home/claude/v5/second.csv').set_index('tic').loc[M.ORDER]; X['off_max']=(int(D.off.idxmax()),round(float(D.off.max()),1)); X['dP_max']=[(int(t),round(float(D.dP_sig[t]),1),round(float(D.dP_sig_scaled[t]),1)) for t in D.dP_sig.abs().sort_values(ascending=False).index[:4]]; X['ratio2']=[(int(t),round(float(D.ratio[t]),3)) for t in (D.ratio-1).abs().sort_values(ascending=False).index[:6]]
q=cat('small.csv').drop_duplicates('tic',keep='last').set_index('tic'); r=(q.Rp/T.Rp).dropna(); X['ratio3']=[(int(t),round(float(r[t]),3)) for t in (r-1).abs().sort_values(ascending=False).index[:8]]; X['star3']=[(int(t),round(float(np.sign(q.tot[t])*abs(q.tot[t])**.5),1)) for t in q.loc[T.index].tot.sort_values().index[:6]]
X['big_solid']=[int(t) for t in M.ORDER if t not in W and T.Rp[t]>1.2 and T.eRp[t]/T.Rp[t]<=.0805]; X['big_within_error']=[t for t in X['big_solid'] if T.Rp[t]-T.eRp[t]<1.2]
X['ax1']=[(int(t),round(100*(float(T.ax1[t])-1),2)) for t in T.ax1.sort_values(ascending=False).index[:6]]; X['tunc']=round(float(T.tunc27.max()),1); X['K1']=(round(float(T.K1.min())),round(float(T.K1.max()))); _k40=T.K1*40/1000*(T.Ms/(T.Ms+40/1047.6))**(2/3); X['K40']=(round(float(_k40.min()),1),round(float(_k40.max()),1)); X['HPall']=[(int(t),float(HP[t] if not hasattr(HP[t],'__len__') else HP[t][0])) for t in M.ORDER if t in HP]
sh=cat('share.csv').drop_duplicates('tic',keep='last').set_index('tic'); X['share_low']=[(int(t),round(float(sh.c15[t]),2)) for t in sh.c15.reindex(T.index).sort_values().index[:10]]
X['ruwe']=[(int(t),round(float(T.ruwe[t]),2)) for t in T.ruwe.sort_values(ascending=False).index[:6]]; X['noruwe']=[int(t) for t in T.index if not np.isfinite(T.ruwe[t])]
X['b_high']=[(int(t),round(float(T.b[t]),2),round(float(T.eRp[t]/T.Rp[t]),3)) for t in T.b.sort_values(ascending=False).index[:6]]
json.dump(X,open('/home/claude/v5/facts.json','w'),default=str)
if __name__=='__main__':
    for k,v in X.items(): print(k,v)
