import sys; sys.path.insert(0,'/home/claude/skeptic2/code')
import numpy as np, pandas as pd, warnings, json; warnings.filterwarnings('ignore')
from astropy.timeseries import LombScargle
B='/home/claude/skeptic2/'; T=pd.read_csv(B+'targets_ref.csv')
for tic in [355786219,14826370,252953399,165223755]:
    t=T[T.tic==tic].iloc[0]; P,T0,D=t.period_d,t.epoch_btjd,t.duration_h/24; R=pd.read_csv(f'{B}out/{tic}_sectors.csv')
    print('\n#####',tic); print(R[['sec','dap','dprf','edprf','dfix','cf','ftar','fitrms','offE','eE','offN','eN','wE','wN','wcs_dx','wcs_dy','chi','npx']].to_string(index=False,float_format=lambda x:f'{x:.2f}'))
    for s in R.sec[:2 if tic!=14826370 else 1]:
        z=np.load(f'{B}out/{tic}_s{s}_img.npz'); print(' sector',s,'target px',round(float(z['X0']),2),round(float(z['Y0']),2),'image (rows top=high y)'); 
        y0,x0=int(round(float(z['Y0']))),int(round(float(z['X0'])))
        for y in range(y0+3,y0-4,-1): print('  ',' '.join(f"{z['img'][y,x]:7.0f}" for x in range(x0-3,x0+4)),'  |  ',' '.join(f"{z['DI'][y,x]:6.2f}" for x in range(x0-3,x0+4)),'  | snr ',' '.join(f"{z['DI'][y,x]/z['DE'][y,x]:5.1f}" for x in range(x0-3,x0+4)))
    # rotation search in ZTF r / Gaia
    for nm in ('zr','Gg'):
        a=np.load(f'{B}out/{tic}_{nm}.npy'); k=np.abs(((a[:,0]-T0+P/2)%P)-P/2)>0.6*D; q=a[k]; q=q[np.abs(q[:,1]-1)<0.1]
        if len(q)<40: continue
        f=np.linspace(0.02,2.2,60000); p=LombScargle(q[:,0],q[:,1],q[:,2]).power(f); i=np.argsort(p)[::-1]; pk=[]
        for j in i:
            if all(abs(f[j]-g)>0.01 for g in pk): pk.append(f[j])
            if len(pk)==4: break
        amp=[2*0+float(np.sqrt((LombScargle(q[:,0],q[:,1],q[:,2]).model_parameters(g)[1:]**2).sum())) for g in pk]
        print('  ',nm,'LS peaks (P d, power, semi-amp %):',[(round(1/g,4),round(float(p[np.argmin(np.abs(f-g))]),3),round(100*am,2)) for g,am in zip(pk,amp)],' orbital P',round(P,4),'2P',round(2*P,4))
