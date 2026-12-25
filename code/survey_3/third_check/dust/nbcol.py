# close neighbours without a Gaia colour: colour from the absolute magnitude (same distance as the target, Gaia's own dust), main sequence of field dwarfs
import sys, os; sys.path.insert(0,'/home/claude/skeptic5b/code'); from cfg16 import *
MS=np.array([(4.0,.70),(4.5,.80),(5.0,.88),(5.65,.98),(6.0,1.04),(6.5,1.18),(7.0,1.35),(7.5,1.50),(8.0,1.75),(8.9,2.10),(9.9,2.35),(10.9,2.60),(12.0,2.95),(13.5,3.4)]); o=[]
for t in ORD:
    g=GR.loc[t]; a=AP[TG[t][2]]; q=NB[(NB.tic==t)&(NB.sep>0.05)&(NB.sep<20)&~np.isfinite(NB.bp_rp.astype(float))&(NB.phot_g_mean_mag<g.phot_g_mean_mag+6)]
    for r in q.itertuples():
        MG=r.phot_g_mean_mag+5*np.log10(g.parallax/100)-float(a.ag_gspphot); c=np.interp(MG,MS[:,0],MS[:,1])+float(a.ebpminrp_gspphot); o.append(dict(source_id=int(r.source_id),bp_rp=round(float(c),2),tic=t,sep=round(r.sep,2),G=round(r.phot_g_mean_mag,2),MG0=round(MG,2))); print(o[-1])
pd.DataFrame(o,columns=['source_id','bp_rp','tic','sep','G','MG0']).to_csv(O+'nbcolour.csv',index=False)
