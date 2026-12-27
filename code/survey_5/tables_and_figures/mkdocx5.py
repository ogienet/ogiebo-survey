# text of paper V -> Word file (pictures at full width, numbers with their errors kept on one line) for the import into the Claude Doc
import re,subprocess,docx,json,sys; sys.path.insert(0,'/home/claude/v5')
from docx.shared import Inches
import facts5 as FA; from facts5 import X,M,word
D='/home/claude/v5/'; s=open(D+'doc/paper5.md').read(); N=X['N']; num=lambda n:word(n) if n<=12 else str(n)
TITLE=f"The Ogiebo Survey V: {N} giant planet candidates with years of two to {num(int(-(-X['Pmax']//1)))} days"; open(D+'doc/title.txt','w').write(TITLE)
n=len(M.ORDER); c=n if n<=20 else 16 if n<=32 else 20; a=[M.NAME[t] for t in M.ORDER]; wk=[M.NAME[t] for t in M.ORDER if t in M.W]
cap=("Figure 1. Brightness of each star around the predicted transit, with all observed orbits folded together. TESS depths are corrected for the light of neighboring stars. TESS and ZTF points are averages. The noisiest points and the ZTF i band are left out, and a few points lie outside the panels. The black line is one transit model fitted to all the data.")
f1=f'![Transit curves of {a[0]} to {a[c-1]}]({D}fig1a.png)\n\n{cap}'
if n>c: f1+=f'\n\n![Transit curves of {a[c]} to {a[-1]}]({D}fig1b.png)\n\nFigure 1, continued. {a[c]} to {a[-1]}.'+(f" The candidates from {wk[0]} on are weak." if len(wk)>1 and a.index(wk[0])>=c else '')
assert s.count('{{FIG1}}')==1 and s.count('{{FIG2}}')==1; s=s.replace('{{FIG1}}',f1).replace('{{FIG2}}',f'![Period and radius, and the predicted stretch, of all candidates]({D}fig2.png)')
s='\n'.join(re.sub(r' ± ','\u00a0±\u00a0',l) if l.startswith('|') else l for l in s.split('\n'))
open(D+'doc/full.md','w').write(f'# {TITLE}\n\nDecember 26, 2026, version 3 (first posted the same day) · Jason Peyton\n\nOgiebo Survey, Long Beach, California · ogiebo@gmail.com · [ORCID 0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)\n\n'+s)
f=D+'doc/Ogiebo Survey V.docx'; subprocess.run(['pandoc','-f','gfm','-t','docx',D+'doc/full.md','-o',f],check=True)
d=docx.Document(f)
for x in d.inline_shapes: r=x.height/x.width; x.width=Inches(6.95); x.height=int(Inches(6.95)*r)
d.save(f); print(TITLE); print(len(d.paragraphs),'paragraphs',len(d.tables),'tables',len(d.inline_shapes),'pictures'); print(len(s.split()),'words')
