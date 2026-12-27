# version 6 of the Survey IV paper: the posted text of version 5 with the corrected size of Ogiebo-79 and the planet odds with the final mass limits
import sys,re,subprocess,docx,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/s4'); from docx.shared import Inches; import mk4 as M, mk4_v5 as M5
s=open('/home/claude/v5/review/paper_iv_posted.md').read(); s='\n'.join(l.replace('\u00a0',' ') if l.startswith('|') else l for l in s.split('\n')); W='zero one two three four five six seven eight nine ten eleven twelve'.split(); num=lambda n:W[n] if n<13 else str(n)
def r(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:90]); s=s.replace(a,b)
HP=M.hidden(); A=M5.tables(HP); B=M.tables(HP); ch=[0,0,0]
for i in range(3):
    for x,y in zip(A[i].split('\n'),B[i].split('\n')):
        if x!=y:
            q=[l for l in s.split('\n') if l.startswith('|') and l.replace('\\*','').replace('*','')==x]; assert len(q)==1,(len(q),x); r(q[0],'|'+q[0].split('|')[1]+'|'+'|'.join(y.split('|')[2:])); ch[i]+=1
print('rows changed in Tables 2, 3 and 4:',ch)
c=np.array([M.ODDS[t] for t in M.ORDER]); nb,nc=(1-c[:,0]/100).sum(),(1-c[:,1]/100).sum(); ab=lambda x:(num(int(round(x))) if abs(x-int(x)-.5)>.15 else f'{num(int(x))} or {num(int(x)+1)}'); low=[M.NAME[t] for t in M.ORDER if not(M.ODDS[t][0]>=89.5 and M.ODDS[t][1]>=69.5)]; low=sorted(low,key=lambda n:int(n[7:])); lst=lambda L:', '.join(L[:-1])+' and '+L[-1]
print('not planets',round(nb,2),round(nc,2),'smallest odds',c[:,0].min(),c[:,1].min(),'below the bar',low)
r('December 25, 2026, version 5 (first posted December 24)','December 26, 2026, version 6 (first posted December 24)')
r('Its planet sizes agree with Table 3 to within 6%, except for Ogiebo-79, where they are 9% smaller (Section 4).','Its planet sizes agree with Table 3 to within 6%. For Ogiebo-79 this holds once it leaves out the same bad TESS sector as we do (Section 4).')
r('They agree with Table 3 to within 6%, except for Ogiebo-58, Ogiebo-59 and Ogiebo-79, where they are 8% to 13% larger.','They agree with Table 3 to within 6%, except for Ogiebo-58 and Ogiebo-59, where they are 13% and 10% larger.')
i=s.index('- **Ogiebo-79** gives 29%'); j=s.index('\n',i)
s=s[:i]+"- **Ogiebo-79** gives 29% of the light in its TESS pixels. In sector 17 its dip has only 40% of the depth that the other seven sectors show in the second check's photometry, 0.29 ± 0.04% instead of 0.72 ± 0.03%. We left this sector out of the size. Without it, the second and the third check find a dip 1.03 and 1.05 times as deep as our model, and Gaia one 1.05 ± 0.13 times as deep. The two colors from ZTF differ, at 1.3 ± 0.3 and 0.5 ± 0.3 times."+s[j:]
r('The column from Gaia spectra lies too low by about three quarters of its error on average, and we have not corrected it.','The column from Gaia spectra lies too low by about three quarters of its error on average, and we have not corrected it here.')
r('are too weak or the star\'s share of the light too small to say much.','are too weak or the star\'s share of the light too small to say much. The planet odds use the combined masses with the Gaia spectra raised by 0.6 of their error, the offset over all 114 candidates that the survey has so far.')
r('and the weak candidate Ogiebo-79 from 2.4σ to 1.8σ.','and the weak candidate Ogiebo-79 from 2.5σ to 1.8σ.')
r('The cautious odds assume fewer planets, more pairs of stars and larger errors.\n','The cautious odds assume fewer planets, more pairs of stars and larger errors. The choice of the signals for the full tests (Section 3) used mass limits from the automatic round. The odds in Table 4 use the final masses, as its note says.\n')
i=s.index('The odds are 92% or more for all 26 candidates'); j=s.index('That is a smaller share than in the first paper',i)
s=s[:i]+f"The odds are {int(c[:,0].min())}% or more for all 26 candidates, and the cautious odds {int(c[:,1].min()+.5)}% or more. With the final masses, {num(len(low))} candidates miss the 90% or the cautious 70% that a signal needed for the full tests: {lst(low)}. They stay on the list, because they pass the eight tests, but they are less certain than the others. Added up, the odds make about {num(max(1,int(round(nb))))} of the 26 something other than a planet of the star we see, and the cautious odds about {ab(nc)}. "+s[j:]
r('So four is a better guess than one.',f"So {ab(nc)} is a better guess than {num(max(1,int(round(nb))))}.")
if ab(nc)!='four': r('about four of the 26 are not planets of the star we see',f'about {ab(nc)} of the 26 are not planets of the star we see',3)
r('This fifth version, of the same day, says that one of the 102 signals was known and corrects the light shares of six stars. No measurement has changed.','The fifth, of the same day, said that one of the 102 signals was known and corrected the light shares of six stars. This sixth version, of December 26, corrects the size of Ogiebo-79, 1.38 instead of 1.32 Jupiter radii, and the values that follow from it. Its fit had used one bad TESS sector. The planet odds in Table 4 now use the final masses, corrected for the offset of the Gaia spectra. Most of them are lower than before.')
alt={'Transit curves of the first sixteen candidates':'fig1a.png','Transit curves of the other candidates':'fig1b.png','Velocities of two stars from DESI':'fig3.png','Period and radius, and the predicted stretch, of all candidates':'fig2.png'}
for k,b in alt.items(): r(f'*Image: {k}*',f'![{k}](/home/claude/s4/{b})')
s='\n'.join(re.sub(r' ± ','\u00a0±\u00a0',l) if l.startswith('|') else l for l in s.split('\n')); open('/home/claude/s4/v6/full.md','w').write(s)
f='/home/claude/s4/v6/Ogiebo Survey IV.docx'; subprocess.run(['pandoc','-f','gfm','-t','docx','/home/claude/s4/v6/full.md','-o',f],check=True); d=docx.Document(f)
for x in d.inline_shapes: q=x.height/x.width; x.width=Inches(6.95); x.height=int(Inches(6.95)*q)
d.save(f); print(len(d.paragraphs),'paragraphs',len(d.tables),'tables',len(d.inline_shapes),'pictures',len(s.split()),'words')
