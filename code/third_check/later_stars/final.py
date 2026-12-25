import pandas as pd, numpy as np
B='/home/claude/skeptic3/'; ORD16=[165157353,393946979,289920797,156784318,400409254,103654754,257063503,252953399,10059391,406537067,137479581,459766716,252905402,14826370,155656686,233500698]; ORD7=[113955503,155011790,88776521,171426934,145752521,149395591,384880905]
NM={t:f'Ogiebo-{i+1}' for i,t in enumerate(ORD16[:14])}; NM.update({t:f'TIC {t}' for t in ORD16[14:]+ORD7})
def hidden(O,ts):
    J=pd.read_csv(O+'joint.csv'); S=pd.read_csv(O+'second_hidden.csv'); J=J.merge(S[['tic','MB','pred','s','es','tot2','Teq']],on=['tic','MB'],how='left'); BF=pd.read_csv(O+'base.csv').set_index('tic'); o=[]
    for t in ts:
        j=J[(J.tic==t)&(J.fT<.5)]; a=j.loc[j.tot.idxmin()]; al=j[j.tot<9]; k=j[j.tot2.notna()]; b=k.loc[k.tot2.idxmin()] if len(k) else None
        o.append(dict(tic=t,dMS=-BF.loc[t].dMS,MB=a.MB,share=a.fT,Rc=a.Rc,tot=a.tot,tot2=(b.tot2 if b is not None else np.nan),MB2=(b.MB if b is not None else np.nan),lo=al.MB.min() if len(al) else np.nan,hi=al.MB.max() if len(al) else np.nan,rlo=al.Rc.min() if len(al) else np.nan,rhi=al.Rc.max() if len(al) else np.nan,teq=al.Teq.max() if len(al) else np.nan,s=b.s if b is not None else np.nan,es=b.es if b is not None else np.nan,pmin=al.pred.min() if len(al) else np.nan,pmax=al.pred.max() if len(al) else np.nan))
    return pd.DataFrame(o)
H=pd.concat([hidden(B+'data16/',ORD16),hidden(B+'data7/',ORD7)]).set_index('tic'); SM=pd.concat([pd.read_csv(B+'data16/small.csv'),pd.read_csv(B+'data7/small.csv')]).set_index('tic'); TD=pd.read_csv(B+'data16/tide.csv').set_index('tic'); S1=pd.read_csv(B+'data16/single2.csv').set_index('tic')
if __name__=='__main__':
    pd.set_option('display.width',250); H['name']=[NM[t] for t in H.index]; print(H[['name','dMS','MB','share','Rc','tot','MB2','tot2','lo','hi','rlo','rhi','teq','pmin','pmax','s','es']].round(2).to_string())
