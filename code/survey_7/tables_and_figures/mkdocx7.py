# text of paper VII -> Word file (pictures at full width, numbers with their errors kept on one line) for the import into the Claude Doc. usage: mkdocx7.py "December 27, 2026"
import re,subprocess,docx,json,sys; sys.path.insert(0,'/home/claude/p7')
from docx.shared import Inches
import facts5 as FA; from facts5 import X,M,word
D='/home/claude/p7/'; s=open(D+'doc/paper7.md').read(); N=X['N']; num=lambda n:word(n) if n<=12 else str(n); DAY=sys.argv[1]
TITLE=f"The Ogiebo Survey VII: {num(N)} giant planet candidates from signals just below the bar and a second search"; open(D+'doc/title.txt','w').write(TITLE)
a=[M.NAME[t] for t in M.ORDER]
c1=(f"Figure 1. (a) The sky that the survey has searched, in a map of the whole sky (Mollweide projection, right ascension grows to the left), and all {120+N} numbered candidates. Searched again are the fields that the second search has covered so far, and new in this part is sky that the first round had not reached. The fields come from the pointing model tess-point (Burke et al. 2020). (b) Period and radius of the candidates. Gray points are transiting planets from the NASA Exoplanet Archive.")
c2=("Figure 2. Brightness of each star around the predicted transit, with all observed orbits folded together. TESS depths are corrected for the light of neighboring stars. TESS and ZTF points are averages. The noisiest points and the ZTF i band are left out, and a few points lie outside the panels. The black line is one transit model fitted to all the data.")
n=len(M.ORDER); c=n if n<=20 else 16 if n<=32 else 20; wk=[M.NAME[t] for t in M.ORDER if t in M.W]
f2=f'![Transit curves of {a[0]} to {a[c-1]}]({D}fig1a.png)\n\n{c2}'
if n>c: f2+=f'\n\n![Transit curves of {a[c]} to {a[-1]}]({D}fig1b.png)\n\nFigure 2, continued. {a[c]} to {a[-1]}.'+(f" The candidates from {wk[0]} on are weak." if len(wk)>1 and a.index(wk[0])>=c else '')
assert s.count('{{FIG1}}')==1 and s.count('{{FIG2}}')==1; s=s.replace('{{FIG1}}',f'![Map of the sky searched and all candidates, and their periods and sizes]({D}fig2.png)\n\n{c1}').replace('{{FIG2}}',f2)
s='\n'.join(re.sub(r' ± ','\u00a0±\u00a0',l) if l.startswith('|') else l for l in s.split('\n'))
open(D+'doc/full.md','w').write(f'# {TITLE}\n\n{DAY} · Jason Peyton\n\nOgiebo Survey, Long Beach, California · ogiebo@gmail.com · [ORCID 0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)\n\n'+s)
f=D+'doc/Ogiebo Survey VII.docx'; subprocess.run(['pandoc','-f','gfm','-t','docx',D+'doc/full.md','-o',f],check=True)
d=docx.Document(f)
for x in d.inline_shapes: r=x.height/x.width; x.width=Inches(6.95); x.height=int(Inches(6.95)*r)
d.save(f); print(TITLE); print(len(d.paragraphs),'paragraphs',len(d.tables),'tables',len(d.inline_shapes),'pictures'); print(len(s.split()),'words')
