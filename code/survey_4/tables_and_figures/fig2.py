# Figure 2: (a) period and radius of all numbered candidates beside the known transiting giants, (b) predicted stretch at one Jupiter mass against period
import glob,os,pathlib,sys
_plugins=os.environ.get("HOME","")+"/.claude/plugins/synced/*"
f=[x for x in glob.glob(_plugins+"/claude-science*/skills/sci-core-figure-style/kernel.py")]; exec(open(max(f,key=os.path.getctime)).read()) if f else None
import numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; import mk4 as M
apply_figure_style(sizes=(9,8,7))
T=M.T; old=pd.read_csv('/home/claude/merge/pkg_v2/data/candidates.csv'); p=pd.read_csv('/home/claude/data/pscomp.csv'); k=p[(p.discoverymethod=='Transit')&p.pl_orbper.between(.6,10)&p.pl_radj.between(.75,2.2)]
RJ=71492e3; AU=1.495979e11; ax1=lambda R,Ms,P,mp=1.:(lambda e:(1+7/6*e)/(1-5/6*e))(1.5*(Ms*1047.57/mp)*(R*RJ/((Ms*(P/365.25)**2)**(1/3)*AU))**3)
chk=max(abs(ax1(r.planet_radius_rjup,r.star_mass_msun,r.period_d)-r.axis_ratio_at_1_mjup) for r in old.itertuples()); print('formula against the released table, largest difference',round(chk,4)); assert chk<.004
new=T.loc[M.ORDER]; OR='#C2410C'; BL='#1D4ED8'; GR='#B8B8B8'
fig,ax=plt.subplots(1,2,figsize=(7.2,3.25)); a,b=ax
a.scatter(k.pl_orbper,k.pl_radj,s=9,color=GR,lw=0,label='Known transiting planets',zorder=1); a.scatter(old.period_d,old.planet_radius_rjup,s=20,facecolor='white',edgecolor=BL,lw=1.,label='Ogiebo Surveys I to III',zorder=3); a.scatter(new.P,new.Rp,s=24,color=OR,marker='D',edgecolor='white',lw=.4,label='Ogiebo Survey IV',zorder=4)
a.set_xscale('log'); a.set_xticks([.7,1,2,3,5,7,10]); a.set_xticklabels(['0.7','1','2','3','5','7','10']); a.minorticks_off(); a.set_xlim(.62,10.6); a.set_ylim(.72,2.2); a.set_xlabel('Period (days)'); a.set_ylabel('Planet radius (Jupiter radii)')
so=[(x-1)*100 for x in old.axis_ratio_at_1_mjup]; sn=[(ax1(r.Rp,r.Ms,r.P)-1)*100 for r in new.itertuples()]; b.scatter(old.period_d,so,s=20,facecolor='white',edgecolor=BL,lw=1.,zorder=3); b.scatter(new.P,sn,s=24,color=OR,marker='D',edgecolor='white',lw=.4,zorder=4)
b.set_xscale('log'); b.set_yscale('log'); b.set_xticks([.7,1,2,3,5,7,10]); b.set_xticklabels(['0.7','1','2','3','5','7','10']); b.set_yticks([.1,.2,.5,1,2,5,10,20]); b.set_yticklabels(['0.1','0.2','0.5','1','2','5','10','20']); b.minorticks_off(); b.set_xlim(.62,10.6); b.set_ylim(.08,30); b.set_xlabel('Period (days)'); b.set_ylabel('Stretch at 1 Jupiter mass (%)')
nm={r.name:(r.period_d,(r.axis_ratio_at_1_mjup-1)*100) for r in old.itertuples() if False}
O=old.set_index('name'); pts={'Ogiebo-1':(O.period_d['Ogiebo-1'],(O.axis_ratio_at_1_mjup['Ogiebo-1']-1)*100,(6,3)),'Ogiebo-41':(O.period_d['Ogiebo-41'],(O.axis_ratio_at_1_mjup['Ogiebo-41']-1)*100,(-10,-12.5)),'Ogiebo-57':(new.P[378293255],(ax1(new.Rp[378293255],new.Ms[378293255],new.P[378293255])-1)*100,(7,-2)),'Ogiebo-75':(new.P[358825071],(ax1(new.Rp[358825071],new.Ms[358825071],new.P[358825071])-1)*100,(-52,-3))}
for n,(x,y,d) in pts.items(): b.annotate(n,(x,y),xytext=d,textcoords='offset points',fontsize=8,color='#333333',ha='left')
b.axhline(6.9,color='#999999',lw=.8,ls='--',zorder=0); b.text(10.2,7.4,'Jupiter, flattened by its spin',fontsize=7,color='#666666',ha='right',va='bottom')
h,l=a.get_legend_handles_labels(); fig.subplots_adjust(left=.075,right=.99,top=.84,bottom=.145,wspace=.23); fig.legend(h,l,loc='upper center',ncol=3,frameon=False,fontsize=8,bbox_to_anchor=(.53,1.0),handletextpad=.3,columnspacing=1.6)
for x,t in ((a,'a'),(b,'b')): panel_letter(x,t,dx=-.115,dy=1.045)
fig.savefig('fig2.png',dpi=300); check_figure(fig,'fig2.png',final_width_in=7.2,min_pt=7,pictures=False); print(sorted([(round(y,2),M.NAME[t]) for t,y in zip(new.index,sn)])[-6:],sorted([(round(y,2),M.NAME[t]) for t,y in zip(new.index,sn)])[:4],len(k)); plt.close(fig)
