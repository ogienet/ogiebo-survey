# the transit times of the 81 earlier candidates, measured again with the old and the new rule for dips (Data Release 5)
import glob,os,pandas as pd,numpy as np
c=pd.read_csv('/home/claude/night/repo/candidates.csv'); c['t']=c.tic.astype('int64'); N=c.set_index('t').name; O='/home/claude/v5/dr5/'; os.makedirs(O,exist_ok=True); fx=lambda t:315156720 if t==2047384039 else int(t)
def rd(kind,sfx): return pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f'/home/claude/retime/*/work/{kind}_{sfx}.csv'))],ignore_index=True).assign(tic=lambda d:d.tic.map(fx))
a,b=rd('ephem','old').set_index('tic'),rd('ephem','sky').set_index('tic'); assert len(a)==len(b)==81 and set(a.index)==set(N.index),(len(a),len(b),set(N.index)-set(a.index))
r=[]
for t in N.index:
    p,q=a.loc[t],b.loc[t]; k=c[c.t==t].iloc[0]
    r.append(dict(name=N[t],tic=t,period_published_d=k.period_d,period_published_err_d=k.period_err_d,sectors_all_dips=int(p.n),period_all_dips_d=round(p.P,7),period_all_dips_err_d=round(p.eP,7),chi2_all_dips=round(p.chi2,2),sectors_new_rule=int(q.n),period_new_rule_d=round(q.P,7),period_new_rule_err_d=round(q.eP,7),chi2_new_rule=round(q.chi2,2)))
d=pd.DataFrame(r); d.to_csv(O+'retimed_periods_1_82.csv',index=False)
x=rd('ttimes','sky'); x.insert(0,'name',x.tic.map(N)); x['bjd_tdb']=(x['T']+2457000).round(5); x['error_d']=x.e.round(5); x['_n']=x.name.str.split('-').str[1].astype(int); x=x.sort_values(['_n','sector'])[['name','tic','sector','epoch','bjd_tdb','error_d']]; x.to_csv(O+'retimed_transit_times_1_82.csv',index=False)
na=(d.sectors_all_dips-2).clip(lower=0).sum(); nb=(d.sectors_new_rule-2).clip(lower=0).sum(); s=((d.period_new_rule_d-d.period_published_d).abs()/d.period_published_err_d); s2=(d.period_new_rule_d-d.period_all_dips_d).abs()/d.period_all_dips_err_d
print(len(d),'stars',len(x),'times; chi2',round(d.chi2_all_dips.sum(),1),'of',na,'->',round(d.chi2_new_rule.sum(),1),'of',nb,'| largest change against the published period',round(s.max(),2),d.name[s.idxmax()],'| against the same fit with all dips',round(s2.max(),2),d.name[s2.idxmax()])
