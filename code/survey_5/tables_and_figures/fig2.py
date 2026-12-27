# Figure 2 of paper V: (a) period and radius of all numbered candidates beside the known transiting giants, (b) predicted stretch at one Jupiter mass against period
import sys; sys.path.insert(0,'/home/claude/v5')
import numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; import mk5 as M
RJ=71492e3; AU=1.495979e11; ax1=lambda R,Ms,P,mp=1.:(lambda e:(1+7/6*e)/(1-5/6*e))(1.5*(Ms*1047.57/mp)*(R*RJ/((Ms*(P/365.25)**2)**(1/3)*AU))**3)
def draw(panel_letter,check_figure,out='/home/claude/v5/fig2.png'):
    T=M.T; old=pd.read_csv('/home/claude/night/repo/candidates.csv'); old=old[old.period_d.notna()&(old.data_release<5)]; o1=old[[int(str(x).split('-')[1])<=56 for x in old.name]]; o4=old[[int(str(x).split('-')[1])>56 for x in old.name]]
    p=pd.read_csv('/home/claude/data/pscomp.csv'); k=p[(p.discoverymethod=='Transit')&p.pl_orbper.between(.6,10)&p.pl_radj.between(.65,2.2)]
    c=max(abs(ax1(r.planet_radius_rjup,r.star_mass_msun,r.period_d)-r.axis_ratio_at_1_mjup) for r in old.itertuples()); assert c<.004,c
    new=T.loc[M.ORDER]; OR='#C2410C'; BL='#1D4ED8'; TE='#0F766E'; GR='#BDBDBD'
    fig,ax=plt.subplots(1,2,figsize=(7.2,3.35)); a,b=ax
    a.scatter(k.pl_orbper,k.pl_radj,s=8,color=GR,lw=0,label='Known transiting planets',zorder=1)
    S=((o1.period_d,o1.planet_radius_rjup,dict(s=18,facecolor='white',edgecolor=BL,lw=1.,marker='o'),'Ogiebo Surveys I to III'),(o4.period_d,o4.planet_radius_rjup,dict(s=20,facecolor='white',edgecolor=TE,lw=1.,marker='^'),'Ogiebo Survey IV'),(new.P,new.Rp,dict(s=24,color=OR,marker='D',edgecolor='white',lw=.4),'Ogiebo Survey V'))
    for i,(x,y,q,l) in enumerate(S): a.scatter(x,y,label=l,zorder=3+i,**q)
    st=lambda R,Ms,P:np.array([(ax1(r,m,q)-1)*100 for r,m,q in zip(R,Ms,P)]); sn=st(new.Rp,new.Ms,new.P)
    for (x,_,q,l),y in zip(S,((o1.axis_ratio_at_1_mjup-1)*100,(o4.axis_ratio_at_1_mjup-1)*100,sn)): b.scatter(x,y,zorder=3,**q)
    for z in ax: z.set_xscale('log'); z.set_xticks([.7,1,2,3,5,7,10]); z.set_xticklabels(['0.7','1','2','3','5','7','10']); z.minorticks_off(); z.set_xlim(.62,10.6); z.set_xlabel('Period (days)')
    a.set_ylim(.6,2.2); a.set_ylabel('Planet radius (Jupiter radii)'); b.set_yscale('log'); b.set_yticks([.02,.05,.1,.2,.5,1,2,5,10,20]); b.set_yticklabels(['0.02','0.05','0.1','0.2','0.5','1','2','5','10','20']); b.minorticks_off(); b.set_ylim(min(.05,.7*sn.min()),30); b.set_ylabel('Stretch at 1 Jupiter mass (%)')
    b.axhline(6.9,color='#999999',lw=.8,ls='--',zorder=0); b.text(10.2,7.4,'Jupiter, flattened by its spin',fontsize=7,color='#666666',ha='right',va='bottom')
    h,l=a.get_legend_handles_labels(); fig.subplots_adjust(left=.075,right=.99,top=.80,bottom=.14,wspace=.25); fig.legend(h,l,loc='upper center',ncol=2,frameon=False,fontsize=8,bbox_to_anchor=(.53,1.0),handletextpad=.3,columnspacing=1.8)
    for x,t in ((a,'a'),(b,'b')): panel_letter(x,t,dx=-.115,dy=1.045)
    fig.savefig(out,dpi=300); check_figure(fig,out,final_width_in=7.2,min_pt=7,pictures=False); plt.close(fig); return sorted([(round(float(y),2),M.NAME[t]) for t,y in zip(new.index,sn)])[::-1],len(k)
