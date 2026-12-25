# what became of every star that the first cuts flagged in the northern fields, in the form of the paper's data package. usage: mkfates.py folder out_prefix field ...
import sys, os, re, numpy as np, pandas as pd
def fates(N,fl):
    C1='No dip on this star in Gaia, or data unclear'; C2='Known binary, blended or poorly fitted star'; C3='Too deep or too large for a planet'; C4='Dip not proven to be on this star'; C5='Dip shape does not fit a planet'; C6='Depth changes with color'; C7='Alternate dips differ, or a second eclipse'; C9='Two similar stars, or too heavy'; CE='Test could not be run'
    M={'0':C1,'1':C2,'2':C4,'3':C5,'4':C3,'5':C6,'6':C7,'7':C7,'8':C9}; S=[]; D=[]
    for f in fl:
        rd=lambda p:pd.read_csv(f'{N}/{p}_{f}.csv') if os.path.getsize(f'{N}/{p}_{f}.csv')>5 else pd.DataFrame(columns=['tic','gaia'])
        a,g,b,c,k=[rd(p) for p in 'AGBCK']; s,cam=re.match(r's0*(\d+)-cam(\d)',f).groups(); part=f'sector {s} camera {cam}'
        ok=b[b.okB.astype(bool)].drop_duplicates('gaia').set_index('gaia'); cc=c.drop_duplicates('gaia').set_index('gaia'); gg=g.drop_duplicates('gaia').set_index('gaia'); kk=set(k.gaia); bb=set(b.gaia)
        for r in a.itertuples():
            if r.gaia in kk: res,why='already on a list of planets or candidates',''
            elif r.gaia in ok.index:
                q=ok.loc[r.gaia]
                if r.gaia not in cc.index: w=C1
                else:
                    e=cc.loc[r.gaia]; x=e.bad
                    w=('passed the automatic tests' if not isinstance(x,str) or x=='' else M.get(x.strip()[0],CE)) if not ('err' in cc.columns and isinstance(e.get('err'),str)) else CE
                res,why='unlisted signal, tested with Gaia and ZTF',w
                S.append(dict(tic=int(q.tic),ra_deg=round(q.ra,5),dec_deg=round(q.dec,5),tess_mag=round(q['T'],2),period_d=round(q.P,6),epoch_btjd=round(q.t0,4),depth_ppm=round(1e6*q.depth,-1),part=part,first_failed_test_or_result=w))
            elif r.gaia in bb: res,why='dip did not hold in all sectors together',''
            elif r.gaia in gg.index: res,why='dropped by Gaia values',re.sub(r'\s+',' ',str(gg.loc[r.gaia].why)) if isinstance(gg.loc[r.gaia].why,str) else ''
            elif bool(r.okA): res,why='already checked in an earlier field, or a double entry',''
            elif r.nsec_ok>=2: res,why='dip returned, dropped by the automatic cuts',''
            else: res,why='dip did not return in two sectors, or cuts failed',''
            D.append(dict(tic=int(r.tic),gaia_dr3_source_id=int(r.gaia),ra_deg=round(r.ra,5),dec_deg=round(r.dec,5),tess_mag=round(r.T,2),period_d=round(r.P,6) if np.isfinite(r.P) else np.nan,depth_ppm=round(1e6*r.depth) if np.isfinite(r.depth) else np.nan,sectors_with_dip=int(r.nsec_ok) if np.isfinite(r.nsec_ok) else -1,sectors_measured=int(r.nsec) if np.isfinite(r.nsec) else -1,on_input_list=int(r.known) if np.isfinite(r.known) else 0,part=part,result=res,detail=why))
    return pd.DataFrame(S),pd.DataFrame(D)
if __name__=='__main__':
    S,D=fates(sys.argv[1],sys.argv[3:]); S.to_csv(sys.argv[2]+'_signals.csv',index=False); D.to_csv(sys.argv[2]+'_stars.csv',index=False)
    print(len(S),S.tic.nunique(),len(D)); print(S.first_failed_test_or_result.value_counts().to_string()); print(D.result.value_counts().to_string())
