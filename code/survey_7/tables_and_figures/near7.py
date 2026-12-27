"""fate of the 76 signals just below the bar: near.txt (first odds), the eight tests of the batches np18 to np26, final odds"""
import os,sys,subprocess,pandas as pd,numpy as np; sys.path.insert(0,'/home/claude/p7')
OUT={161716478:'a second star 0.5 arcsec away, about a third as bright: cannot tell which of the two dims',47877428:'RUWE of 2.20 in Gaia DR3',336961287:'RUWE of 1.96 in Gaia DR3',461576834:'RUWE of 2.04 in Gaia DR3',274984401:'RUWE of 5.61 in Gaia DR3',411582424:'RUWE of 5.07 in Gaia DR3',125882845:'RUWE of 1.76 in Gaia DR3',404469072:'the period is among the raw signals of two automatic searches (Crockett 2026; ExoMiner++ 2.0)'}
RUWE3={115469831:1.66,141129484:5.22}      # tested before the new rule, ruled out by it
PUB={440768655:'Tous 2026'}      # at the bar, but someone else posted it first
PART={'52':'Survey III','102':'Survey IV','255':'Survey V','without_p':'Survey VI','last_gap':'Survey VI','second_look':'Survey VI'}
def table():
    N=pd.DataFrame([l.split() for f in ('/home/claude/lam/near.txt','/home/claude/nb2/near2.txt','/home/claude/nb3/near3.txt') for l in open(f) if l.strip()],columns=['tic','P','T','o1','c1','src']).astype(dict(tic=int,P=float,T=float,o1=float,c1=float)); W=[]
    b=[f'np{n}' for n in range(18,40) if os.path.exists(f'/home/claude/np{n}/work/final3.csv') and os.path.exists(f'/home/claude/np{n}/work/finaltests.csv')]
    subprocess.run(['python3','tests6.py',*b],cwd='/home/claude/v6s',stdout=subprocess.DEVNULL); X=pd.read_csv('/home/claude/v6s/tests6.csv').drop_duplicates('tic',keep='last').set_index('tic'); od=pd.read_csv('/home/claude/p7/odds_all.csv').set_index('tic')
    for r in N.itertuples():
        t=r.tic; q=dict(tic=t,part=PART[r.src],P=r.P,T=r.T,first=r.o1,first_c=r.c1,base='',fail='',odds=np.nan,odds_c=np.nan,why=OUT.get(t,''))
        if t in X.index:
            f=X.loc[t].FAIL; q.update(base=X.loc[t].base,fail='' if f!=f else f,P=float(pd.read_csv(f'/home/claude/{X.loc[t].base}/work/final3.csv').drop_duplicates('tic',keep='last').set_index('tic').P[t]))
        if t in od.index: q.update(odds=100*od.planet[t],odds_c=100*od.cautious[t])
        q['fate']=('left out' if t in OUT else 'waiting' if not q['base'] else 'failed' if q['fail'] else 'RUWE' if t in RUWE3 else 'no odds yet' if q['odds']!=q['odds'] else ('published' if t in PUB else 'candidate') if q['odds']>=89.5 and q['odds_c']>=69.5 else 'below')
        W.append(q)
    return pd.DataFrame(W)
if __name__=='__main__':
    d=table(); d.to_csv('/home/claude/p7/near7.csv',index=False); print(d.fate.value_counts().to_dict()); print(d[d.base!=''][['tic','part','P','first','first_c','base','fail','odds','odds_c','fate']].round(1).to_string())
