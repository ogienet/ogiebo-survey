from orbit import *
for nm,V in (('both arms, shared night offset',[data('abs','B',5),data('abs','R',5)]),('blue',[data('abs','B',5)]),('red',[data('abs','R',5)])):
    c=fit(V); s=np.exp(c[:,-1]); K=c[:,0]; print(nm,'night drift median %.2f, 95%% below %.2f, 99.7%% below %.2f km/s; K %.2f+-%.2f; 13 MJ (K=%.2f) excluded by %.1f sigma; P(K>2.67)=%.5f'%(np.median(s),np.percentile(s,95),np.percentile(s,99.7),np.median(K),K.std(),13*kj(Ms),(13*kj(Ms)-np.median(K))/K.std(),np.mean(K>13*kj(Ms))))
