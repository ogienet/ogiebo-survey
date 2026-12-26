# Figure 3: DESI velocities of Ogiebo-61 and Ogiebo-63 against orbital phase
import glob,os,sys
_plugins=os.environ.get("HOME","")+"/.claude/plugins/synced/*"
f=[x for x in glob.glob(_plugins+"/claude-science*/skills/sci-core-figure-style/kernel.py")]; exec(open(max(f,key=os.path.getctime)).read()) if f else None
sys.path.insert(0,'/home/claude/s4/desi'); from desi4 import *; import json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
apply_figure_style(sizes=(9,8,7)); OUT={}
for t,(tid,E) in S.items():
    base=go(t,tid,E,.35,show=False); p,pe,a=table(tid,E,.35); i0=int(np.where(p.index.values==tid)[0][0]); R=loo(p,a,tid,'fibers 15'); V=np.c_[np.zeros(len(R)),R]; ph=np.array(base['ph']); x=-np.sin(2*np.pi*ph); dx=x-x.mean(); Sx=(dx**2).sum(); K=((V-V.mean(1,keepdims=True))*dx).sum(1)/Sx; o=np.arange(len(K))!=i0; sK=1.4826*np.median(np.abs(K[o]-np.median(K[o]))); OUT[t]=dict(name=M.NAME[t],tic=t,ph=ph.tolist(),bjd=base['bjd'],raw=base['raw'],ev=base['ev'],v=V[i0].tolist(),K=float(K[i0]),sK=float(sK),kmj=base['kmj'],sv=float(sK*np.sqrt(Sx)),n=int(o.sum()),x=x.tolist())
    q=OUT[t]; print(q['name'],'controls',q['n'],'K %.2f +- %.2f'%(q['K'],q['sK']),'mass %.1f +- %.1f'%(q['K']/q['kmj'],q['sK']/q['kmj']),'limit %.1f'%((max(q['K'],0)+3*q['sK'])/q['kmj']),'one velocity %.2f'%q['sv'],'swing for 13 MJ %.2f, 80 MJ %.1f'%(13*q['kmj'],80*q['kmj']), 'phases',np.round(ph,3))
json.dump(OUT,open('desi_final.json','w'))
fig,ax=plt.subplots(1,2,figsize=(7.05,2.9),sharey=True)
for A,(t,q) in zip(ax,OUT.items()):
    v=np.array(q['v']); x=np.array(q['x']); ph=np.array(q['ph']); xx=np.linspace(.36,1.06,300); sx=-np.sin(2*np.pi*xx); v0=v-v.mean()
    for m,c,ls in ((40,'#C2410C','-'),(13,'#1D4ED8','--')):
        K=m*q['kmj']; g=(v0-K*x).mean(); A.plot(xx,g+K*sx,color=c,ls=ls,lw=1.5,zorder=2,label=f'{m} Jupiter masses')
    A.axhline(0,color='#999999',lw=1,zorder=1,label='No motion'); A.errorbar(ph,v0,q['sv'],fmt='o',ms=6,color='#191919',ecolor='#191919',elinewidth=1.2,mec='white',mew=.6,zorder=4,label='DESI'); A.set_xlim(.38,1.04); A.set_xlabel('Orbital phase (transit at 0)'); A.set_title(q['name'],loc='left'); A.set_ylim(-5.4,6.4); A.set_xticks([.4,.5,.6,.7,.8,.9,1.0])
ax[0].set_ylabel('Velocity (km/s)'); h,l=ax[0].get_legend_handles_labels(); o=[l.index(z) for z in ('DESI','No motion','13 Jupiter masses','40 Jupiter masses')]; fig.subplots_adjust(left=.075,right=.99,top=.80,bottom=.16,wspace=.08); fig.legend([h[i] for i in o],[l[i] for i in o],loc='upper center',ncol=4,frameon=False,fontsize=8,bbox_to_anchor=(.53,1.0))
fig.savefig('/home/claude/s4/fig3.png',dpi=300); check_figure(fig,'/home/claude/s4/fig3.png',final_width_in=7.2,min_pt=7,pictures=False); plt.close(fig)
