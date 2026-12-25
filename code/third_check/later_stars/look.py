import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from lc import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ev=pd.read_csv(O+'events.csv'); ev=ev[ev.full]; m=ev.groupby('tic').apply(lambda u: wm(u.A,u.e)[0]); ev['zm']=(ev.A-ev.tic.map(m))/ev.e
q=ev[(ev.zm.abs()>3)|((ev.zm<-2.5)&(ev.A/ev.e<2))].copy(); q['name']=[NAME[t] for t in q.tic]; print(q[['name','tic','sec','n','tc','A','e','zm','fI','fL','fR']].round(2).to_string(index=False)); print('expected beyond 3 sigma by chance in',len(ev),':',round(len(ev)*.0027,1))
low=q[q.zm<-3.2].sort_values('zm').head(9); fig,ax=plt.subplots(len(low),3,figsize=(17,2.7*len(low)))
for i,r in enumerate(low.itertuples()):
    s=[x for x in np.load(f'{O}{r.tic}_ap.npy',allow_pickle=True) if x['sec']==r.sec][0]; P,T0,D=EP[r.tic]; w=1.2; k=np.abs(s['t']-r.tc)<w; t=(s['t'][k]-r.tc)*24; g=s['gq'][k]; cf=s['cfC'][1]
    y=s['L'][k,1]; y=100*(y/np.median(y[g])-1)/cf; a=ax[i,0]; a.plot(t[g],y[g],'.',ms=4); a.plot(t[~g],y[~g],'rx',ms=5); a.set_title(f"{r.name} S{r.sec} n{r.n} BTJD {r.tc:.2f}: {r.A:.2f}+-{r.e:.2f}% (mean {m[r.tic]:.2f})",fontsize=9); a.set_ylim(np.percentile(y[g],.5)-3,np.percentile(y[g],99.5)+3)
    for j in range(-3,4):
        if abs(j*P*24)<w*24: a.axvspan(j*P*24-D/2,j*P*24+D/2,color='orange' if j==0 else 'lightgreen',alpha=.3)
    b=ax[i,1]; b.plot(t,s['bk'][k],'k.',ms=3); b.set_title('background (e/s/px); red x = flagged cadence',fontsize=9)
    c=ax[i,2]; S=[x for x in load(r.tic) if x['sec']==r.sec][0]; kk=np.abs(S['t']-r.tc)<.35; c.plot((S['t'][kk]-r.tc)*24,100*S['y'][kk],'.',ms=5); kp,bp,ar=SH[r.tic]; xx=np.linspace(-8,8,300)/24; c.plot(xx*24,-100*model(xx,P,kp,bp,ar,s['cad'])*m[r.tic]/100/model(np.array([0.]),P,kp,bp,ar,1e-5)[0],'r-'); c.set_title('detrended, model of the mean dip',fontsize=9)
plt.tight_layout(); plt.savefig(O+'look.png',dpi=55)
