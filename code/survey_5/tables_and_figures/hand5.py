# the hand-written parts of paper V, with every number taken from the result files. Writes hand.json, tables.json and counts.json for paper5.py
import sys,json,re,os; sys.path.insert(0,'/home/claude/v5')
import numpy as np,pandas as pd, facts5 as FA; from facts5 import X,M,T,W,S,HP,lst,word
AX='https://arxiv.org/abs/'; cap=lambda s:s[0].upper()+s[1:]; num=lambda n:word(n) if n<=12 else str(n); MN='−'
TN=['','','twenty','thirty','forty','fifty','sixty','seventy','eighty','ninety']; ww=lambda n:word(n) if n<=20 else TN[n//10]+(f'-{word(n%10)}' if n%10 else '') if n<100 else str(n); Cn=lambda n:cap(ww(n))   # a number that opens a sentence is written out
bynum=lambda L:sorted(L,key=M.NUM.get)
def sg(v,n=0): r=f'{abs(v):.{n}f}'; return (MN if v<0 and float(r)!=0 else '')+r
R=json.load(open('/home/claude/v5/round.json')); N=X['N']; solid=[t for t in M.ORDER if t not in W]; weak=[t for t in M.ORDER if t in W]
t2=pd.read_csv('/home/claude/v5/tests5.csv').drop_duplicates('tic',keep='last').set_index('tic'); D2=pd.read_csv('/home/claude/v5/second.csv').drop_duplicates('tic',keep='last').set_index('tic')
E=json.load(open('/home/claude/v5/edit.json'))   # wording decided by hand after looking at each star: notes, set-aside signals, credits, references
H={}
# ---- abstract
H['abs_credit']=E['abs_credit']; H['abs_best']=E.get('abs_best','')
c=np.array([M.ODDS[t] for t in M.ORDER]); nb,nc=(1-c[:,0]/100).sum(),(1-c[:,1]/100).sum(); ab=lambda x:(num(max(1,int(round(x)))) if abs(x-int(x)-.5)>.15 else f'{num(int(x))} or {num(int(x)+1)}'); H['notplanets']=ab(nc)
H['fields']='cameras 1 to 3 of sectors 20 to 23, all four cameras of sectors 42 and 46, camera 1 of sectors 17 and 18, cameras 1 to 3 of sectors 24 and 25 and all four cameras of sector 26 (Surveys I and II), and camera 1 of sectors 14, 15, 16 and 19, camera 2 of sectors 14 and 16 to 19, and camera 3 of sector 18 (Survey III)'
H['toi_note']=E['toi_note']; H['odds_missing']=E.get('odds_missing',''); H['steps_result']=E['steps_result']; H['round_note']=E.get('round_note','')
# ---- second and third check
o=D2.loc[M.ORDER]; dp=o.dP_sig.abs().sort_values(ascending=False); big=[t for t in o.index if abs(o.ratio[t]-1)>.06]; worst=[t for t in dp.index if dp[t]>2.35]
H['second']=(f"Its periods agree with ours to within {np.floor(dp[~dp.index.isin(worst)].max()*10+.999)/10:.1f}σ"+(f", except for {lst(worst)}, where they differ by {' and '.join(f'{dp[t]:.1f}' for t in worst)}σ" if worst else '')+'. '
  +f"Its planet sizes agree with Table 3 to within {int(np.ceil(100*(o.ratio.drop(big)-1).abs().max()))}%"+(f", except for {lst(big)}, where they are {' and '.join(f'{100*abs(o.ratio[t]-1):.0f}% '+('larger' if o.ratio[t]>1 else 'smaller') for t in big)}" if big else '')+'.')
f=X['fewdips']; r3=dict(X['ratio3']); big3=[t for t,v in r3.items() if abs(v-1)>.0605]; rest=max(abs(v-1) for t,v in r3.items() if t not in big3) if len(big3)<len(r3) else .06
few={}
for n,t in f:
    if n<=15: few.setdefault(n,[]).append(t)
nf=sum(map(len,few.values())); fw=[f"{num(n)}{' each' if len(L)>1 else ''} for {lst(bynum(L))}" for n,L in sorted(few.items())]
H['third']=(f"{Cn(nf)} candidates rest on few single dips: "+(', '.join(fw[:-1])+' and '+fw[-1] if len(fw)>1 else fw[0])+'. ' if few else '')+f"Its planet sizes come from its own photometry and agree with Table 3 to within {int(np.ceil(100*rest))}%"+(f", except for {lst(big3)}, where they are {(' and '.join(f'{100*abs(r3[t]-1):.0f}%' for t in big3)+(' larger' if r3[big3[0]]>1 else ' smaller')) if len({r3[t]>1 for t in big3})==1 else ' and '.join(f'{100*abs(r3[t]-1):.0f}% '+('larger' if r3[t]>1 else 'smaller') for t in big3)}" if big3 else '')+'.'
H['second']=re.sub(r'(except for @353778520@, where they are \d+% smaller)',r'\1, because its own fit still includes sector 84',H['second']); H['lastlook']=E['lastlook']; H['badsec']=E['badsec']; H['versions']=E['versions']; H['hot']=E.get('hot',''); tt=X['two_thirds']
H['twothirds']='The star that dims could also be the brighter one of a close pair. If it may give up to two thirds of the light, '+((f"the margin falls below 9 for {lst([t for t,_ in tt])} too. The body would then circle the brighter star, so the mass tests apply to it, and it would be "+E['twothirds_size']+' larger than in Table 3.') if tt else 'the margin still stays above 9 for every solid candidate.')
H['earlier']=E['earlier']; H['kostov']=E['kostov']; H['t2_note']=E['t2_note']; H['notes']='\n'.join('- '+n for n in E['notes'])
# ---- masses
b80=X['below80']; b80s=X['below80solid']; H['b80']=('all of them solid' if len(b80)==len(b80s) else f'{num(len(b80s))} of them solid')
ti=X['tight']; H['tight']=f"The limits are tightest for {lst([t for t,_ in ti[:3]])}, at {ti[0][1]}, {ti[1][1]} and {ti[2][1]} Jupiter masses at 3σ."
z=(T.Mv/T.eMv).dropna(); _a=__import__('pandas').read_csv('/home/claude/night/repo/candidates.csv'); _a=_a[_a.data_release<5]; za=np.r_[(_a.companion_mass_spectra_mjup/_a.companion_mass_spectra_err).dropna().values,z.values]; BI=abs(za.mean()); H['bias']=f'{BI:.2f} ± {za.std()/np.sqrt(len(za)):.2f}'; em=T.eM; Mc=T.M+BI*T.eMv*(em**2/T.eMv**2).where(T.eMv.notna(),0); lim=np.maximum(Mc,0)+3*em; up=[t for t in b80 if lim[t]>=80]
X['bias']=(float(z.mean()),float(z.std()/np.sqrt(len(z)))); H['bias2']=((lambda t:f'With a correction all {num(len(b80))} limits below 80 would stay there, that of @{t}@ only just, at {lim[t]:.1f}.')(max(b80,key=lambda t:lim[t])) if not up else f"A correction would lift the {'limit' if len(up)==1 else 'limits'} of {lst(up)} above 80.")
lows=[t for t in M.ORDER if S[t]<2]; s3=X['star3']; H['small']=f"By this measure a planet fits better than a small star for every candidate, by {min(S[t] for t in M.ORDER):.1f}σ or more. The third check made its own estimate from the second eclipse and the Gaia spectra. "+(f"It prefers a planet in every case too, by {min(v for _,v in s3):.1f}σ or more." if min(v for _,v in s3)>0 else E['small3'])
bs=X['big_solid']; bw=X['big_within_error']; H['big']=f"Size adds a further argument. Most known transiting brown dwarfs are close to Jupiter in size ([Carmichael 2023]({AX}2212.02502)). {Cn(len(bs))} solid candidates, {lst(bs)}, are larger than 1.2 Jupiter radii with errors of 8% or less. That is common for hot giant planets and harder to explain with a brown dwarf."+(f" For {lst(bw)} the excess is no larger than its error, so the argument is weak there." if bw else '')+' It is weak for @138874463@ too, because most known brown dwarfs that large circle hot stars, and it does not help against a very small star, which can be just as large.'
_low=[t for t in bynum(M.ORDER) if not(M.ODDS[t][0]>=89.5 and M.ODDS[t][1]>=69.5)]; H['odds']=f"The odds are {int(c[:,0].min()+.5)}% or more for all {N} candidates, and the cautious odds {int(c[:,1].min()+.5)}% or more. With the final masses, {num(len(_low))} candidates miss the 90% or the cautious 70% that a signal needed for the full tests: {lst(_low)}. They stay on the list, because they pass the eight tests, but they are less certain than the others. Added up, the odds make about {num(max(1,int(round(nb))))} of the {N} something other than a planet of the star we see, and the cautious odds about {ab(nc)}. "+E['odds_check']
a1=X['ax1']; H['shape']=f"The one with the largest predicted stretch is @{a1[0][0]}@. If it weighs as much as Jupiter, it is about {a1[0][1]:.0f}% longer along the line to its star than from pole to pole. All others would be less than {np.ceil(a1[1][1]*10)/10:.1f}% out of round."
ns=[t for t in M.ORDER if T.lim3[t]>=80]; hp=X['HPlow']; near=[(t,v) for t,v in hp if v<15]
H['wrong']='\n'.join(['- **A brown dwarf.** The mass limits allow one for every candidate.',f"- **A very small star.** For {num(len(ns))} candidates the 3σ mass limit lies above 80 Jupiter masses.{E.get('small_star','')}",
  f"- **An eclipsing pair hidden in the light of a brighter star.** The third check disfavors it for {num(X['solid'])} candidates and leaves it open for the {num(X['weak'])} weak ones. Among the {num(X['solid'])} the margin is smallest for {lst(bynum([t for t,_ in near]))}, at Δχ² of {near[0][1]:.0f} to {near[-1][1]:.0f}. High-resolution images are needed to be sure.",
  '- **A planet that circles a hidden star.** '+E['hidden_planet']])
_wt=[t for t in M.ORDER if T.eMt.get(t,np.nan)>350]; H['weak_tides']=f"For {lst(_wt)} the tides are too weak to say much." if _wt else ''
_nw=[t for t in b80 if t in W]; H['tight_weak']=f"{num(len(_nw))} of them weak, " if _nw else ''
_o=M.T.M.copy(); M.T.loc[Mc.index,'M']=Mc; S_c=M.small(); M.T['M']=_o; S_0=M.small(); _dn=sorted([t for t in M.ORDER if S_c[t]<2],key=lambda t:S_c[t]); H['bias3']='' if not _dn else f"Corrected masses would bring it down to {' and '.join(f'{S_c[t]:.1f}σ for @{t}@' for t in _dn)}."; X['corrected_small']=[(int(t),round(S_0[t],1),round(S_c[t],1)) for t in _dn]
H['odds_notes']="For @71214894@ they are high although a hidden pair fits better, because such pairs are rare."
H['wrong2']=f"By the cautious odds in Table 4 about {ab(nc)} of the {N} are not planets of the star we see, and the real number may be higher."
H['tunc']=E.get('tunc') or f"{int(np.ceil(X['tunc']))} minutes"; H['firsttargets']=E['firsttargets']; H['relation']=E['relation']; H['conclusions']=E['conclusions']; H['release']=E['release']; H['appendix']=E['appendix']; H['refs']='\n'.join('- '+r for r in sorted(E['refs'],key=lambda r:re.sub(r'[^a-z0-9 ]','',r.lower())))
json.dump(H,open('/home/claude/v5/hand.json','w'),ensure_ascii=False,indent=1)
r3_,r4_,r5_,_=M.tables(HP); json.dump(dict(t3=r3_,t4=r4_,t5=r5_),open('/home/claude/v5/tables.json','w'),ensure_ascii=False)
import counts5 as C5; toi=C5.toi(); al=[t for t,v in R['W'].items()]; new=[t for t,v in R['W'].items() if v=='']
json.dump(dict(lc=C5.A['searched'],nf_lap=C5.G['Survey III']['fields'],nf_cloud=C5.G['Survey I']['fields']+C5.G['Survey II']['fields'],toi_stars=toi[0],toi_found=toi[1],toi_passed=toi[2],round_all=len(al),round_new=len(new),good=len(R['good']),table1=C5.table(C5.cands())),open('/home/claude/v5/counts.json','w'),ensure_ascii=False)
json.dump({},open('/home/claude/v5/credits.json','w'))
if __name__=='__main__':
    for k,v in H.items():
        if k not in ('refs','notes','appendix','relation'): print(k,':',v[:700])
    print('bias',X['bias'],'corrected limits above 80:',up); print(json.load(open('/home/claude/v5/counts.json')))
