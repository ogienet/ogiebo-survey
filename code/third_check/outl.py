import sys; sys.path.insert(0,'/home/claude/skeptic3/code'); from lc import *
print('BP/RP outliers brighter or fainter than 4.5 robust sigma: in-dip versus outside'); tin=tout=nin=nout=0
for tic in EP:
    P,T0,D=EP[tic]; g=pd.read_csv(f'/home/claude/skeptic2/gaia/{tic}_EPOCH_PHOTOMETRY.dat'); line=f"{tic}: "
    for b in ('g','bp','rp'):
        c=[f'{b}_obs_time',f'{b}_flux',f'{b}_flux_error']+[x for x in g.columns if x.startswith(b+'_') and 'reject' in x.lower() or x in (f'{b}_flags',f'{b}_noisy_flag')]; x=g[c].dropna(subset=c[:3]); t=x.iloc[:,0].values.astype(float)+2455197.5-2457000; y=x.iloc[:,1].values.astype(float); y=100*(y/np.median(y)-1); s=1.4826*np.median(np.abs(y)); i=np.abs(phase(t,P,T0))<.5*D/24; hi=(y>4.5*s); lo=(y<-4.5*s); line+=f" {b}: n={len(y)} s={s:.2f}% bright-out {int((hi&~i).sum())} faint-out {int((lo&~i).sum())} bright-in-dip {int((hi&i).sum())}/{int(i.sum())} |"
        if b!='g': tin+=int((hi&i).sum()); nin+=int(i.sum()); tout+=int((hi&~i).sum()); nout+=int((~i).sum())
    print(line)
print(f"BP+RP: bright outliers in dip {tin}/{nin}, outside {tout}/{nout}={tout/nout:.3f}"); from scipy.stats import binom; print('chance of that many in dip:',binom.sf(tin-1,nin,(tin+tout)/(nin+nout)))
g=pd.read_csv('/home/claude/skeptic2/gaia/113955503_EPOCH_PHOTOMETRY.dat'); print(list(g.columns))
P,T0,D=EP[113955503]; t=g.g_obs_time+2455197.5-2457000; ph=phase(t.values,P,T0+P/2); k=np.abs(ph)<.06; q=g[k].copy(); q['btjd']=t[k]; q['h']=24*ph[k]; print((q[['btjd','h','g_flux','bp_flux','rp_flux']]).assign(g=lambda d:100*(d.g_flux/g.g_flux.median()-1),bp=lambda d:100*(d.bp_flux/g.bp_flux.median()-1),rp=lambda d:100*(d.rp_flux/g.rp_flux.median()-1)).round(2).to_string())
o=np.argsort(np.abs(t.values-q.btjd.values[np.argmin(q.g_flux.values)]))[:9]; z=g.iloc[np.sort(o)]; print('G around that epoch:',[(round(float(a),2),round(100*(float(b)/g.g_flux.median()-1),2)) for a,b in zip(t.values[np.sort(o)],z.g_flux)])
