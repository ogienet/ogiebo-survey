# second upload of Data Release 5: the corrected sizes of two stars (version 2 of the paper), compared cell by cell with the public tables
import pandas as pd,os,shutil,gzip
R='/home/claude/night/repo/'; O='/home/claude/v5/fix5/'; D='/home/claude/v5/dr5/'; shutil.rmtree(O,ignore_errors=True)
for d in ('data_release_5','light_curves','figures','code/survey_5/tables_and_figures','code/survey_5/first_check'): os.makedirs(O+d)
rd=lambda f:pd.read_csv(f,dtype=str,keep_default_na=False)
def cmp(a,b,k):
    n=0
    for i in range(len(a)):
        for c in a.columns:
            if a[c][i]!=b[c][i]: n+=1; print('  ',a[k][i],c,a[c][i][:40],'->',b[c][i][:40])
    return n
a=rd(R+'data_release_5/candidates_83_115.csv'); b=rd(D+'candidates_83_115.csv'); assert list(a.tic)==list(b.tic); print('changed cells',cmp(a,b,'name')); shutil.copy(D+'candidates_83_115.csv',O+'data_release_5/')
m=rd(R+'candidates.csv'); q=m.copy(); b=b.set_index('tic')
for i in m.index[m.data_release=='5']:
    for c in m.columns:
        if c!='tic': q.loc[i,c]=b.loc[m.tic[i],c]
n=sum((m[c]!=q[c]).sum() for c in m.columns); print('whole table, changed cells',n); q.to_csv(O+'candidates.csv',index=False)
a=rd(R+'data_release_5/second_check_by_sector.csv'); s=rd(D+'second_check_by_sector.csv'); assert a.shape==s.shape; print('sectors',cmp(a,s,'name')); shutil.copy(D+'second_check_by_sector.csv',O+'data_release_5/')
for f in sorted(os.listdir('/home/claude/v5/dr5_lc')):
    x=gzip.open('/home/claude/v5/dr5_lc/'+f,'rt').read(); y=gzip.open(R+'light_curves/'+f,'rt').read()
    if x!=y: X=x.split('\n'); Y=y.split('\n'); print('light curve',f,len(Y),'->',len(X),'rows that differ',sum(u!=v for u,v in zip(X,Y))); shutil.copy('/home/claude/v5/dr5_lc/'+f,O+'light_curves/')
for f in ('transit_times.csv','single_dips.csv','third_check_results.csv'): assert open(D+f).read()==open(R+'data_release_5/'+f).read(),f
# earlier reports: Binnenfeld had TIC 408325268 first, with another period; Crockett lists the signal of TIC 468784322 under a neighbor's number
p=rd(R+'published_signals.csv'); print(list(p.columns)); i=p.index[p.tic=='408325268'][0]; p.loc[i,'published_by']='Binnenfeld et al. 2026 (Gaia DR4)'; p.loc[i,'source']='https://arxiv.org/abs/2612.03385'; p.loc[i,'note']='published period 0.6331 days, corrected to 4.7220 days by Daniel 2026 (https://doi.org/10.5281/zenodo.25209741)'
j=p.index[p.tic=='468784322'][0]; sc=[c for c in p.columns if 'same' in c][0]; p.loc[j,sc]='no'; p.loc[j,'note']='listed under the number of a neighbor. Star Discovery AI 2026 (https://doi.org/10.5281/zenodo.25315937) calls it an eclipsing binary'; print(p.loc[[i,j]].T.to_string()); p.to_csv(O+'published_signals.csv',index=False); print('on the same star',(p[sc]=='yes').sum(),'of',len(p))
g=rd(R+'data_release_5/published_signals_found_again.csv')
for t,k in (('408325268',i),('468784322',j)):
    z=g.index[g.tic==t][0]
    for c in ('published_by','source','note'): g.loc[z,c]=p.loc[k,c]
g.to_csv(O+'data_release_5/published_signals_found_again.csv',index=False)
import sys; sys.path.insert(0,'/home/claude/v5'); from reason5 import RE
u=rd(R+'signals_set_aside.csv'); w=[t for t in (99435196,468905918,470889000) if str(t) not in set(u.tic)]; f3=pd.concat([pd.read_csv(f'/home/claude/{b}/work/final3.csv') for b in __import__('bases').B]).drop_duplicates('tic',keep='last').set_index('tic')
u=pd.concat([u,pd.DataFrame([dict(tic=str(t),period_d=f'{f3.P[t]:.5f}',status=RE[t][0],reason=RE[t][1].replace(' (Section 7)','')) for t in w])],ignore_index=True); u.to_csv(O+'signals_set_aside.csv',index=False); print(u.tail(4).to_string(),len(u))
for a,b in (('fig1a.png','survey_5_figure1_transits_a.png'),('fig1b.png','survey_5_figure1_transits_b.png'),('fig2.png','survey_5_figure2_periods_and_shapes.png')): shutil.copy('/home/claude/v5/'+a,O+'figures/'+b)
