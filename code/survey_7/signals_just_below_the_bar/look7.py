"""who had these signals before? look7.py lines.txt : one short line per star from seen8 (published lists, SkyDex, our tables), seen9 (Zenodo tables since December 1, papers, forums, Knowles) and the T16 planet hunt"""
import subprocess,sys,re,math
f=sys.argv[1]; L=[l.split() for l in open(f) if l.strip()]
a=subprocess.run(['python3','/home/claude/s6/seen8.py',f],capture_output=True,text=True).stdout; b=subprocess.run(['python3','/home/claude/s6/seen9.py',f],capture_output=True,text=True).stdout
A={int(l.split()[0]):l for l in a.split('\n') if re.match(r'^\d+ P ',l)}; B={}; cur=None
for l in b.split('\n'):
    m=re.match(r'^(\d+) P ',l)
    if m: cur=int(m.group(1)); B[cur]=[]
    elif cur and l.startswith('    '): 
        x=l.strip()
        if not x.startswith('papers: /'): B[cur].append(re.sub(r' \| https.*','',x)[:110])
T={}
for l in open('/home/claude/east/lists/t16_t1.txt'):
    try: T[int(l[20:32])]=(float(l[163:175]),float(l[438:458]),float(l[459:479]))
    except Exception: pass
for v in L:
    t,ra,de,P=int(v[0]),float(v[2]),float(v[3]),float(v[5]); s=A.get(t,''); q=[x.strip() for x in s.split('|')]
    own=(q[1]+' ').replace('own ','',1).strip() if len(q)>1 else '?'; st=q[2] if len(q)>2 else '?'; hits=re.findall(r"\('([^']+)', '([^']*)', ([\d.]+)",q[3]) if len(q)>3 else []; oth=q[4][:120] if len(q)>4 else ''; sky=q[5] if len(q)>5 else ''; ecl=q[6] if len(q)>6 else ''
    t16=[(k,p,round(3600*math.hypot((a1-ra)*math.cos(math.radians(de)),d1-de),1)) for k,(p,a1,d1) in T.items() if abs(d1-de)<0.012 and abs(a1-ra)*math.cos(math.radians(de))<0.012]
    print(f"{'FREE ' if st=='nothing known' and not B.get(t) and not t16 and own=='' else '     '}{t} {P:.4f} T {v[4]} {' '.join(v[7:]) if len(v)>7 else ''} | {st} {[h[0][:22]+' '+h[1][:8]+' '+h[2] for h in hits][:3]} | own {own[:90]} | {oth if 'other periods []' not in oth else ''} {'SKYDEX' if 'True' in sky else ''} {'eclipse-flag' if 'True' in ecl else ''} | T16 {t16 if t16 else ''} | {B.get(t,['?'])[:3]}")
