# Figure 1 of paper VII: (a) sky searched by the survey, once and again, and all numbered candidates, (b) period and radius of all candidates beside the known transiting giants
import sys; sys.path.insert(0,'/home/claude/p7')
import numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, mk5 as M
from matplotlib.colors import ListedColormap
def cover():
    a,b=np.load('/home/claude/p7/cover1_14.npz'),np.load('/home/claude/p7/cover1_15.npz'); one=(a['C']|b['C'])>0; two=np.zeros(one.shape,bool)
    import json,os
    for l in open('/home/claude/p7/pass2rows.txt'):
        if l.strip():
            s,k=map(int,json.loads(l)['f'].split('-')); p=f'/home/claude/p7/cover7_{s}.npz'
            if os.path.exists(p): two|=(np.load(p)['C']&(1<<(k-1)))>0
    return a['D'],a['A'],np.where(one&two,3,np.where(two,2,np.where(one,1,0)))
def line(kind,n=721):   # ecliptic or galactic plane in RA, Dec
    from astropy.coordinates import SkyCoord; import astropy.units as u; l=np.linspace(0,360,n)*u.deg
    s=SkyCoord(l,0*u.deg,frame='galactic').icrs if kind=='gal' else SkyCoord(l,0*u.deg,frame='barycentrictrueecliptic').icrs; return s.ra.deg,s.dec.deg
wrap=lambda ra:-np.radians((np.asarray(ra)+180)%360-180)
def draw(panel_letter,check_figure,out='/home/claude/p7/fig2.png'):
    T=M.T; new=T.loc[M.ORDER]; old=pd.read_csv('/home/claude/night/repo/candidates.csv'); old=old[old.period_d.notna()&(old.data_release<7)]; assert len(old)==120,len(old)
    p=pd.read_csv('/home/claude/data/pscomp.csv'); k=p[(p.discoverymethod=='Transit')&p.pl_orbper.between(.6,10.5)&p.pl_radj.between(.65,2.2)]; OR='#C2410C'; BL='#1D4ED8'; GR='#BDBDBD'
    fig=plt.figure(figsize=(7.2,3.2)); a=fig.add_axes([.005,.09,.60,.74],projection='mollweide'); b=fig.add_axes([.685,.145,.305,.64])
    D,A,C=cover(); xe=np.radians(np.arange(-180,181,1.)); ra_c=(-np.degrees((xe[:-1]+xe[1:])/2))%360; j=np.floor(ra_c).astype(int)%360; ye=np.radians(np.r_[D-.5,D[-1]+.5])
    a.pcolormesh(xe,ye,np.ma.masked_equal(C[:,j],0),cmap=ListedColormap(['#E3EAF6','#F7D3BC','#B9CBE8']),vmin=1,vmax=3,shading='flat',zorder=0,rasterized=True)
    for kind,ls,lab,at in (('ecl','--','Ecliptic',None),('gal',':','Galactic plane',None)):
        x,y=line(kind); X=wrap(x); o=np.argsort(X); a.plot(X[o],np.radians(y)[o],ls=ls,lw=.9,color='#6B6B6B',zorder=1,label=lab)
    a.scatter(wrap(old.ra_deg),np.radians(old.dec_deg),s=11,facecolor='white',edgecolor=BL,lw=.9,zorder=3,label='Ogiebo Surveys I to VI'); a.scatter(wrap(new.ra),np.radians(new.dec),s=26,color=OR,marker='D',edgecolor='white',lw=.5,zorder=4,label='Ogiebo Survey VII')
    a.set_xticks(np.radians([-120,-60,0,60,120])); a.set_xticklabels(['8h','4h','0h','20h','16h']); a.set_yticks(np.radians([-60,-30,0,30,60])); a.set_yticklabels(['−60°','−30°','0°','+30°','+60°']); a.grid(True,color='#E5E5E5',lw=.5,zorder=-1); a.tick_params(labelsize=7,length=0)
    b.scatter(k.pl_orbper,k.pl_radj,s=6,color=GR,lw=0,zorder=1,label='Known transiting planets'); b.scatter(old.period_d,old.planet_radius_rjup,s=11,facecolor='white',edgecolor=BL,lw=.9,zorder=3); b.scatter(new.P,new.Rp,s=26,color=OR,marker='D',edgecolor='white',lw=.5,zorder=4)
    b.set_xscale('log'); b.set_xticks([.5,1,2,3,5,10]); b.set_xticklabels(['0.5','1','2','3','5','10']); b.minorticks_off(); b.set_xlim(.42,11.5); b.set_ylim(.6,2.2); b.set_xlabel('Period (days)'); b.set_ylabel('Planet radius (Jupiter radii)')
    from matplotlib.patches import Patch; h,l=a.get_legend_handles_labels(); hb,lb=b.get_legend_handles_labels(); d=dict(zip(l,h)); H=[d['Ogiebo Surveys I to VI'],d['Ogiebo Survey VII'],hb[0],Patch(color='#E3EAF6'),Patch(color='#B9CBE8'),Patch(color='#F7D3BC'),d['Ecliptic'],d['Galactic plane']]; L=['Ogiebo Surveys I to VI','Ogiebo Survey VII','Known transiting planets','Searched once','Searched again','New in this part','Ecliptic','Galactic plane']
    fig.legend(H,L,loc='upper center',ncol=4,frameon=False,fontsize=7.5,bbox_to_anchor=(.5,1.01),handletextpad=.4,columnspacing=1.4)
    fig.text(.012,.80,'a',fontsize=11,fontweight='bold'); panel_letter(b,'b',dx=-.2,dy=1.03)
    fig.savefig(out,dpi=300); check_figure(fig,out,final_width_in=7.2,min_pt=7,pictures=False); plt.close(fig); return len(k),len(old),len(new)
