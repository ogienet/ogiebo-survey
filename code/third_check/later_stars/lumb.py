# brightness budget: (1) how far above the main sequence each star is; (2) for every hidden star B, where does the remaining star A land?
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from blend import *
ms_=pd.read_csv('/home/claude/skeptic2/gaia/ctl_ms.csv'); ms_['MG']=ms_.phot_g_mean_mag+5*np.log10(ms_.parallax/100); ms_['MRP']=ms_.phot_rp_mean_mag+5*np.log10(ms_.parallax/100); print('control stars',len(ms_),'parallax min/median',ms_.parallax.min().round(1),ms_.parallax.median().round(1))
def ridge(c):
    k=ms_[(np.abs(ms_.bp_rp-c)<.04)]
    if len(k)<25: return np.nan,np.full(4,np.nan),k
    m=np.median(k.MG); k=k[(k.MG>m-1.6)&(k.MG<m+1.2)]; m=np.median(k.MG); return m,np.percentile(k.MG,[5,16,84,95])-m,k
B_=pd.read_csv(O+'none.csv') if __import__('os').path.exists(O+'none.csv') else None
rows=[]
for tic in EP:
    g=GR.loc[tic]; E=EBV[tic]; x0=g.bp_rp-1.25*E; M0=g.phot_g_mean_mag+5*np.log10(g.parallax/100)-2.45*E; m,p,k=ridge(x0); d=M0-m; m2,p2,k2=ridge(g.bp_rp); d2=M0+2.45*E-m2; mh=k.mh.astype(float); bright=k[(k.MG-m)<d+.1] if d<0 else k; hi=k[(k.MG-m)>-.1]
    fr=np.mean((k.MG-m)<d); 
    print(f"TIC {tic}: E(B-V) {E:.3f} M_G0 {M0:.2f} (BP-RP)0 {x0:.2f} | above main sequence {-d:+.2f} mag (no dust: {-d2:+.2f}); controls 5-95% {p[0]:+.2f}..{p[3]:+.2f}, fraction this bright {fr:.2f} | extra-light share if a double: {1-10**(.4*d):.2f} | GSP-Phot [M/H] {g.mh:+.2f}")
    # metallicity trend in controls at this colour
    q=k[np.isfinite(k.mh)&(np.abs(k.MG-m)<.6)]; s=np.polyfit(q.mh,q.MG-m,1) if len(q)>10 else np.array([np.nan,np.nan]); print(f"      control stars: slope dM_G/d[M/H] = {s[0]:+.2f} mag/dex; predicted offset at GSP-Phot [M/H]={g.mh:.2f}: {np.polyval(s,g.mh):+.2f}")
    tot=bands(g.phot_g_mean_mag,g.bp_rp)
    for MB in (1.0,.9,.8,.7,.6,.5,.4,.3):
        RB,TB,GB,xB=ms(MB); mu=-5*np.log10(g.parallax/100); ap=dict(G=GB+mu+2.45*E,BP=None); bB=bands(GB,xB); bB={b:bB[b]+mu+AB[b]*E for b in AB}
        f=lambda b: 10**(-.4*bB[b])
        # observed Gaia G,BP,RP of the total
        G_=10**(-.4*g.phot_g_mean_mag)-f('Gg'); BPB=GB+np.interp(xB,[.5,.8,1.,1.4,1.7,2.,2.4,2.8,3.3,3.9],[.21,.33,.44,.65,.80,1.05,1.40,1.85,2.45,3.1])+mu+3.1*E; RPB=BPB-xB-1.25*E; b_=10**(-.4*g.phot_bp_mean_mag)-10**(-.4*BPB); r_=10**(-.4*g.phot_rp_mean_mag)-10**(-.4*RPB)
        if min(G_,b_,r_)<=0: rows.append((tic,MB,np.nan,np.nan)); continue
        GA=-2.5*np.log10(G_); xA=-2.5*np.log10(b_/r_); MA=GA-mu-2.45*E; cA=xA-1.25*E
        if cA<.3: rows.append((tic,MB,np.nan,np.nan)); continue
        mA,pA,_=ridge(cA)
        rows.append((tic,MB,MA-mA,cA))
R=pd.DataFrame(rows,columns=['tic','MB','dA','cA']); R.to_csv(O+'lumA.csv',index=False)
print('\noffset of the remaining star A from the main sequence (mag, + = too faint) after taking B out'); print(R.pivot(index='tic',columns='MB',values='dA').round(2).to_string())
