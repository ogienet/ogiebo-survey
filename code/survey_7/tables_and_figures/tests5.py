# the eight tests in numbers, from the final fits: on-star, size and its error, colors, alternate dips, second dip, two similar stars
import pandas as pd,numpy as np,sys; sys.path.insert(0,'/home/claude/p7'); from bases import B
pd.set_option('display.width',280,'display.max_columns',60,'display.max_rows',200); O=[]
for b in B:
    p=f'/home/claude/{b}/work/'; rd=lambda f:pd.read_csv(p+f).drop_duplicates('tic',keep='last').set_index('tic'); F=pd.read_csv(p+'final3.csv').drop_duplicates('tic',keep='last').set_index('tic'); F=F.assign(**{c:np.nan for k in ('g','r','i','G','BP','RP') for c in ('A_'+k,'eA_'+k) if c not in F}); T=rd('finaltests.csv'); S=rd('shapetest.csv'); W=rd('twin2.csv')
    for t,r in F.iterrows():
        ok={k:(r['A_'+k],r['eA_'+k]) for k in ('g','r','i','G') if np.isfinite(r['A_'+k]) and np.isfinite(r['eA_'+k]) and r['eA_'+k]<2}; w=np.array([1/(v[1]**2+(0.10*max(v[0],.1))**2) for v in ok.values()]); x=np.array([v[0] for v in ok.values()]); m=(w*x).sum()/w.sum(); chi=((x-m)**2*w).sum(); nd=len(ok)-1; red=[ok[k] for k in ('r','i') if k in ok]; br=np.nan
        if 'g' in ok and red: ww=np.array([1/v[1]**2 for v in red]); mr=(ww*np.array([v[0] for v in red])).sum()/ww.sum(); br=(ok['g'][0]-mr)/np.hypot(ok['g'][1],1/np.sqrt(ww.sum()))
        lim=[0,6.63,9.21,11.34][min(3,nd)]; q=T.loc[t]; tw=W.loc[t].twin_best if t in W.index else np.nan; relk=r.e_k/r.k
        fail=[n for n,c in (('on-star',r.onstar<5),('shape',t in S.index and S.loc[t].dshape>10),('size>2',r.Rp>2),('size error',relk>.15),('color',(nd>0 and chi>lim) or (np.isfinite(br) and abs(br)>2.6)),('alternate',abs(q.oe_sig)>3.5),('second',q.sec_sig>4),('twin',tw>0)) if c]
        O.append(dict(tic=t,base=b,onstar=r.onstar,Rp=r.Rp,relk=relk,b=r.b,dshape=S.loc[t].dshape if t in S.index else np.nan,chi=chi,nd=nd,g_red=br,oe=q.oe_sig,sec=q.sec_sig,twin=tw,FAIL=','.join(fail),**{k:f"{r['A_'+k]:.2f}±{r['eA_'+k]:.2f}" for k in ('g','r','i','G','BP','RP')},chi2t=r.chi2t,nt=r.nt))
X=pd.DataFrame(O); X.to_csv('tests5.csv',index=False); print(X.round(2).to_string())
