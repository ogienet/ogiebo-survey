import pandas as pd, numpy as np, sys
pd.set_option('display.width',300); pd.set_option('display.max_columns',60); pd.set_option('display.max_colwidth',60)
a=pd.read_csv('/home/claude/belt/work/stageA.csv').drop_duplicates('gaia')
a['durh']=a.dur*24; r=a.d_aper/a.d_psf
ok=(a.snr>10)&(a.nsec_bad==0)&((a.oe_sig<3.5)|(abs(a.odd-a.even)<0.1*a.depth))&((a.sec05<4*a.esec)|(a.sec05<0.1*a.depth))&((r.isna())|((r>0.5)&(r<2)))&(a.depth>0.002)&(a.depth<0.05)&((abs(a.c2)<0.06*a.depth)|(abs(a.c2)<3*a.ec2))&(a.durh<4)
a['okA']=ok; print(len(a),'checked;',ok.sum(),'pass;','multi-sector confirmed:',(ok&(a.nsec_ok>=2)).sum())
a.to_csv('/home/claude/belt/work/stageA_flag1.csv',index=False)
b=a[ok].sort_values(['nsec_ok','snr'],ascending=False)
if len(sys.argv)>1: print(b[['tic','known','T','bprp','P','durh','snr','depth','dmid','d_aper','d_psf','persec','oe_sig','sec05','esec','c1','c2','ec2']].to_string(float_format=lambda x:f'{x:.5g}'))
