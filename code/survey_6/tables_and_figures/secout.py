# sectors whose dip differs by more than 4 sigma from the star's other sectors (second check, dprf +- edprf)
import pandas as pd,numpy as np,sys,glob,os
for a in sys.argv[1:]:
    for f in sorted(glob.glob(f'/home/claude/{a}/out/*_sectors.csv')):
        t=int(os.path.basename(f).split('_')[0]); d=pd.read_csv(f); v=d.dprf.values.astype(float); w=1/d.edprf.values.astype(float)**2; ok=np.isfinite(v)&np.isfinite(w)&(w>0); o=[]
        for i in np.where(ok)[0]:
            j=ok.copy(); j[i]=False
            if j.sum()<1: continue
            m=(w[j]*v[j]).sum()/w[j].sum(); chi=max(1,((v[j]-m)**2*w[j]).sum()/max(1,j.sum()-1)); z=(v[i]-m)/np.sqrt(1/w[i]+chi/w[j].sum()); o.append((int(d.sec[i]),round(v[i],2),round(z,1)))
        print(t,'sectors',ok.sum(),'mean %.2f'%((w[ok]*v[ok]).sum()/w[ok].sum()),'worst',sorted(o,key=lambda x:-abs(x[2]))[:4])
