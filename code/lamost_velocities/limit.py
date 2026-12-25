# upper limit on the companion mass that does not lean on the fitted error bars: scatter of K at random clocks used as the error
from null import quick,B,R
import numpy as np
rng=np.random.default_rng(11)
for sn in (0.0,0.2,0.5,1.0,1.5,2.0):
    k=quick([B,R],0,sn); K=np.array([quick([B,R],s,sn)[0] for s in rng.uniform(0.0,1.0,600)]); s=max(k[1],K.std())
    print('night drift %.1f: K=%.2f  formal err %.2f  random-clock scatter %.2f  -> 3-sigma ceiling %.1f Mjup (formal) %.1f Mjup (larger of the two)  chi2 %.0f/%d'%(sn,k[0],k[1],K.std(),(max(k[0],0)+3*k[1])/0.205,(max(k[0],0)+3*s)/0.205,k[2],k[3]))
