import re,subprocess,sys
pdf=sys.argv[1]; md=open('/home/claude/p7/doc/paper6.md').read()
raw=subprocess.run(['pdftotext','-raw',pdf,'-'],capture_output=True,text=True).stdout
pages=raw.split('\f'); out=[]
for p in pages:
    L=[l for l in p.split('\n') if l.strip()]
    out.append('\n'.join(l for l in L if not re.fullmatch(r'\s*\d{1,2}(\s*(/|of)\s*\d+)?\s*',l)))
norm=lambda s: re.sub(r'\s+','',s.replace('’',"'").replace('‘',"'").replace('“','"').replace('”','"').replace('\u00ad','').replace('ﬁ','fi').replace('ﬂ','fl').replace('−','-').replace('‑','-'))
R=norm(' '.join(out)); R2=norm(raw)
md=re.sub(r'\[([^\]]*)\]\([^)]*\)',r'\1',md); md=md.replace('**','').replace('*',''); miss=[];n=0
for l in md.split('\n'):
    l=l.strip()
    if not l or set(l)<=set('|-: ') or l.startswith('{{'): continue
    l=re.sub(r'^(#+|-|\d+\.)\s+','',l)
    parts=[c.strip() for c in l.strip('|').split('|')] if l.startswith('|') else re.split(r'(?<=[.!?])\s+',l)
    for s in parts:
        if not s: continue
        n+=1
        if norm(s) not in R and norm(s) not in R2: miss.append(s[:200])
print(n,'pieces; missing',len(miss)); print('\n'.join(miss[:30]))
