# what happened to every unlisted repeating signal, first failed test counts; same names for the three parts of the search
import pandas as pd, numpy as np
from collections import Counter, OrderedDict
import sys; sys.path.insert(0,'/home/claude/v2')
NEW=set(int(x) for x in open('/home/claude/v2/final_ids.txt').read().split()); PUB={277673056,264597989,455304361,277673742,9032367,188593930,283770454,387340082,443886092,408816478,287151358,445886244,332506555,233099817,28638278,219775604,255807400,202385191,406537067,620298691}
C1='No dip on this star in Gaia, or data unclear'; C2='Known binary, blended or poorly fitted star'; C3='Too deep or too large for a planet'; C4='Dip not proven to be on this star'; C5='Dip shape does not fit a planet'; C6='Depth changes with color'; C7='Alternate dips differ, or a second eclipse'; C8='Size not pinned down'; C9='Two similar stars, or too heavy'; C10='Passed, but already published'; C11='Passed every test, and new'
out={}
c=pd.read_csv('/home/claude/work/classes.csv'); lab=c.iloc[:,-1]; ids=c.iloc[:,0].astype(int); J=pd.read_csv('/home/claude/work/judged2.csv').set_index('tic'); m={'2':C4,'3':C5,'4 ':C3,'9 ':C11,'9b':C10,'5':C6,'1':C2,'4b':C8,'8':C9}
for t,l in zip(ids,lab):
    if t in NEW: k=C11
    elif t==406537067: k=C10
    elif t in J.index:
        f=J.loc[t]['first']; k=C10 if f.startswith('9b') else C11 if f.startswith('9') else C8 if f.startswith('4b') else {'1':C2,'2':C4,'3':C5,'4':C3,'5':C6,'6':C7,'7':C7,'8':C9}[f[0]]
    elif 'inconsistent' in l or 'not on the star' in l: k=C1
    elif 'binary' in l: k=C2
    elif 'deep' in l: k=C3
    else: k=C1
    out[('first',t)]=k
for b in ('belt','east'):
    p=f'/home/claude/{b}/work/'; B=pd.read_csv(p+'stageB.csv').drop_duplicates('tic').set_index('tic'); F=pd.read_csv(p+'finalists.csv').drop_duplicates('tic').set_index('tic'); g=pd.read_csv(p+'gclass.csv').drop_duplicates('tic').set_index('tic').gclass; Q=pd.read_csv(p+'judgedB.csv').drop_duplicates('tic').set_index('tic'); Q['bad']=Q.bad.fillna(''); tw=pd.read_csv(p+'twin2.csv').drop_duplicates('tic',keep='last').set_index('tic'); f3=pd.read_csv(p+'final.csv').drop_duplicates('tic',keep='last').set_index('tic')
    for t in B.index:
        if t in ((155656686,233500698,113955503) if False else ()): continue
        if t in NEW: k=C11
        elif t in PUB and t in Q.index and Q.loc[t].bad=='': k=C10
        elif t in Q.index:
            x=Q.loc[t].bad.split('; ')[0]
            if x=='':
                if t in tw.index and tw.loc[t].twin_best>0: k=C9
                elif t in f3.index and f3.loc[t].e_k/f3.loc[t].k>0.15: k=C8
                elif t in f3.index and f3.loc[t].Rp>2: k=C3
                else: k='?? '+str(t)
            else: k={'1':C2,'2':C4,'3':C5,'4':C3,'5':C6,'6':C7,'7':C7,'8':C9}[x[0]]
        elif t in g.index and g[t] in ('off-star','variable'): k=C1
        elif t in g.index and g[t]=='stellar eclipse': k=C3
        elif t in F.index:
            f=F.loc[t]; k=C2 if (f.ruwe>1.6 or pd.notna(f.nss) or pd.notna(f.efreq) or pd.isna(f.plx)) else C3
        else: k='no Gaia row'
        out[(b,t)]=k
OV={274928255:C8,1400001899:C8,68898454:C8,236012409:C7,294499043:C6}
for q in list(out):
    if q[1] in OV: out[q]=OV[q[1]]
D=pd.DataFrame([(a,t,k) for (a,t),k in out.items()],columns=['part','tic','fate']); D.to_csv('/home/claude/v2/fates.csv',index=False)
P={C11:0,C10:1}; D['o']=D.fate.map(lambda f:P.get(f,2)); D['p']=D.part.map(dict(first=0,belt=1,east=2)); U=D.sort_values(['o','p']).drop_duplicates('tic').drop(columns=['o','p']); U.to_csv('/home/claude/v2/fates_unique.csv',index=False)
R=U.fate.value_counts(); print(len(D),'rows,',len(U),'different stars'); print(R.to_string()); print('new:',(U.fate==C11).sum(), 'published:',sorted(U[U.fate==C10].tic)); print('not settled:',U[U.fate.str.startswith('??')].values.tolist())
