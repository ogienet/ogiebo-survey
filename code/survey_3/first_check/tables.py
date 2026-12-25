import numpy as np, pandas as pd, pickle; from gauntlet import flux
D=pd.read_csv('work/derived.csv').set_index('tic'); E=pd.read_csv('work/ephem_all.csv').drop_duplicates('tic',keep='last').set_index('tic'); C=pd.read_csv('work/masscombo.csv').set_index('tic'); T=pd.read_csv('work/finaltests.csv').set_index('tic'); R=pd.read_csv('work/final_21.csv').set_index('tic'); J=pd.read_csv('work/judged2.csv').set_index('tic')
main=list(J[J['first']=='9 passes'].sort_values('P').index); second=[157374301,233500698,355786219,240154309]
RJ=71492e3; RS=6.957e8; MJ=1047.57
def err(v,e,n=None):
    # value(uncertainty in last digits)
    nd=max(0,int(np.ceil(-np.log10(e)+0.3010)))+0; nd=nd if n is None else n; return f"{v:.{nd}f}({int(round(e*10**nd))})"
rows=[]
for t in main+[x for x in second if x in D.index]:
    d=D.loc[t]; e=E.loc[t]; r=R.loc[t]; q=pickle.load(open(f'work/final_{t}.pkl','rb')); dt,b,lr,k,Dl=q['best']; a=(np.exp(lr)*(e.P*86400)**2*6.674e-8/(3*np.pi))**(1/3); dep=-float(flux(np.array([0.0]),e.P,b,a,k,q['U']['T'],1e-4,1)[0])*1e6
    ch=q['chain']; ds=[]
    for c in ch[::max(1,len(ch)//150)]:
        aa=(np.exp(c[2])*(e.P*86400)**2*6.674e-8/(3*np.pi))**(1/3); ds.append(-float(flux(np.array([0.0]),e.P,c[1],aa,c[3],q['U']['T'],1e-4,1)[0])*1e6)
    t14=[]; 
    for c in ch[::max(1,len(ch)//400)]:
        aa=(np.exp(c[2])*(e.P*86400)**2*6.674e-8/(3*np.pi))**(1/3); t14.append(24*e.P/np.pi*np.arcsin(np.clip(np.sqrt(max(0,(1+c[3])**2-c[1]**2))/aa,0,1)))
    inc=np.degrees(np.arccos(np.clip(r.b/r.aR,0,1))); K1=28.4329*d.Ms**(-2/3)*(e.P/365.25)**(-1/3)
    ephi=lambda mp: 1.5*(d.Ms*MJ/mp)*(d.Rp*RJ/(d.a_au*1.495979e11))**3
    ax=lambda mp:(1+7/6*ephi(mp))/(1-5/6*ephi(mp)); c=C.loc[t] if t in C.index else None; n27=(4750-e.Tc)/e.P
    rows.append(dict(tic=t,ra=d.ra,dec=d.dec,dr4=int(d.dr4),T=d.Tmag,G=d.G,P=e.P,eP=e.eP,Tc=e.Tc+2457000,eTc=e.eTc,nsec=int(e.n),dist=d.dist_pc,Teff=d.Teff,Rs=d.Rs,eRs=d.eRs,Ms=d.Ms,eMs=d.eMs,b=r.b,eb=r.e_b,k=r.k,ek=r.e_k,Rp=d.Rp,eRp=d.eRp,T14=np.median(t14),eT14=np.std(t14),depth=np.median(ds),edepth=np.std(ds),a=d.a_au,aR=r.aR,inc=inc,Teq=d.Teq,dil=r.dil,on=T.loc[t].onstar if t in T.index else np.nan,oe=T.loc[t].oe_sig if t in T.index else np.nan,sec=T.loc[t].sec if t in T.index else np.nan,esec=T.loc[t].esec if t in T.index else np.nan,chi=T.loc[t].chicol if t in T.index else np.nan,g=r.get('A_g'),eg=r.get('eA_g'),r_=r.get('A_r'),er=r.get('eA_r'),i=r.get('A_i'),ei=r.get('eA_i'),Gg=r.get('A_G'),eGg=r.get('eA_G'),M=c.M if c is not None else np.nan,eM=c.eM if c is not None else np.nan,lim3=c.lim3 if c is not None else np.nan,Mroche=d.Mroche,ax05=ax(.5) if d.Mroche<.5 else np.nan,ax1=ax(1),ax2=ax(2),ddiam1=2*d.Rp*RJ/1e3*2*ephi(1),K1=K1,tunc27=np.hypot(e.eTc,n27*e.eP)*1440,main=t in main))
X=pd.DataFrame(rows).set_index('tic'); X.to_csv('work/table_final.csv'); pd.set_option('display.width',260); pd.set_option('display.max_columns',80)
print(X[['T','G','P','eP','Tc','eTc','nsec','dist','Teff','Rs','Ms','b','eb','k','ek','Rp','eRp','T14','eT14','depth','edepth','Teq']].round(4).to_string()); print(X[['dil','on','oe','sec','esec','chi','M','eM','lim3','Mroche','ax05','ax1','ax2','ddiam1','K1','tunc27']].round(3).to_string()); print(X[['g','eg','r_','er','i','ei','Gg','eGg']].astype(float).round(2).to_string())
