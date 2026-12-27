# version 8 of the first paper: the text of version 7 with the planet odds of Table 5 worked out again with the final masses
import re,subprocess,docx,pandas as pd,json; from docx.shared import Inches
s=open('/home/claude/v8/now.md').read(); G=json.load(open('/home/claude/v8/g55.json')); O=pd.read_csv('/home/claude/v5/odds55_final.csv').set_index('n')
def r(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:90]); s=s.replace(a,b)
od=lambda v:'\\>99' if v>=.995 else str(int(100*v+.4999))
L=s.split('\n'); i0=next(i for i,l in enumerate(L) if l.startswith('| Name') and 'Cautious odds' in l); k=0
for i in range(i0+2,i0+57):
    c=[x.strip() for x in L[i].strip().strip('|').split(' | ')]; assert len(c)==9,(len(c),L[i]); n=int(re.search(r'Ogiebo\D(\d+)',c[0])[1]); new=[od(O.planet[n]),od(O.cautious[n])]; k+=new!=c[7:]; L[i]='| '+' | '.join(c[:7]+new)+' |'
s='\n'.join(L); print('rows changed',k)
r('December 25, 2026, version 7 (first posted December 24) · @Jason Peyton','December 26, 2026, version 8 (first posted December 24) · Jason Peyton')
nb,nc,n90,low=G['nb'],G['nc'],G['n90'],G['low']; W='zero one two three four five six seven eight nine ten'.split(); num=lambda n:W[n] if n<11 else str(n)
r('By our own estimate about 7 to 15 of the 55 are not planets of the star we see.',f'By our own estimate about {round(nb)} to {round(nc)} of the 55 are not planets of the star we see.',2)
r('as explained below. The values for Ogiebo-2','as explained below. They use the combined masses with the Gaia spectra raised by 0.6 of their error, the offset over all 114 candidates that the survey has so far. The values for Ogiebo-2')
i=s.index('The odds are 90% or more for 38 of the 55 candidates'); j=s.index('\n',i); s=s[:i]+G['par']+s[j:]
r('By the odds in Table 5 it would be about seven, and by the cautious odds about 15.',f'By the odds in Table 5 it would be about {num(round(nb))}, and by the cautious odds about {round(nc)}.')
i=s.index('With the rates we assumed, the 38 candidates with odds of 90%'); j=s.index('The odds come from a separate fit',i); s=s[:i]+G['par2']+' '+s[j:]
r('Data Release 3 lists all 52 signals with their periods and odds.','Data Release 3 lists all 52 signals with their periods and odds. The odds here and there come from the automatic round and use its masses.')
r('This seventh version, of the same day, no longer counts','The seventh version, of the same day, no longer counted'); r('It also says that our entry on SkyDex holds 48 of the 55 candidates. No measurement has changed.','It also said that our entry on SkyDex holds 48 of the 55 candidates. This eighth version, of December 26, works out the planet odds again, now with the final masses and corrected for the offset of the Gaia spectra. Most of them are lower than before. No measurement has changed.')
# pictures at full width, numbers with their errors on one line
s=re.sub(r'<img src="\./media/(image\d)\.png" style="[^"]*" alt="([^"]*)" />',lambda m:f'![{m[2].replace("&#39;",chr(39))}](/home/claude/v8/media/{m[1]}.png)',s); assert '<img' not in s
s='\n'.join(re.sub(r' ± ','\u00a0±\u00a0',l) if l.startswith('|') else l for l in s.split('\n')); open('/home/claude/v8/full.md','w').write(s)
f='/home/claude/v8/Ogiebo Survey.docx'; subprocess.run(['pandoc','-f','gfm','-t','docx','/home/claude/v8/full.md','-o',f],check=True); d=docx.Document(f)
for x in d.inline_shapes: q=x.height/x.width; x.width=Inches(6.95); x.height=int(Inches(6.95)*q)
d.save(f); print(len(d.paragraphs),'paragraphs',len(d.tables),'tables',len(d.inline_shapes),'pictures')
