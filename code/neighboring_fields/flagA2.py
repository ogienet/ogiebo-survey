# first-survey pass rules on the joint multi-sector measurement; the odd/even cut is looser here because these errors are white-noise only (the strict 3.5 sigma rule with measured noise comes in finaltests.py)
import pandas as pd, numpy as np
a=pd.read_csv('work/stageA2.csv').drop_duplicates('gaia'); a['durh']=a.dur*24
ok=(a.snr>10)&(a.nsec_bad==0)&((a.oe_sig<6)|(abs(a.odd-a.even)<0.15*a.depth))&((a.sec05<4*a.esec)|(a.sec05<0.1*a.depth))&(a.depth>0.002)&(a.depth<0.05)&((abs(a.c2)<0.06*a.depth)|(abs(a.c2)<3*a.ec2))&(a.durh<4)&(a.nsec_ok>=2)
a['okA']=ok; a.to_csv('work/stageA_flag.csv',index=False); print(len(a),'confirm-checked;',ok.sum(),'pass, of which unlisted',(ok&(a.known==0)).sum()); print(a[ok&(a.known==0)].sort_values('P')[['tic','T','bprp','P','depth','durh','snr','nsec_ok','nsec','persec']].to_string(index=False,float_format=lambda x:f'{x:.5g}'))
