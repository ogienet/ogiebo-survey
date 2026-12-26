import re,glob,sys
def tables(f):
    """tables of one VizieR answer that hold at least one row: name -> (title, header, rows)"""
    s=open(f,errors='ignore').read().split('\n'); o={}; name=title=None; i=0
    while i<len(s):
        l=s[i]
        if l.startswith('#Table'): name=title=None
        if l.startswith('#Name:'): name=l[6:].strip()
        if l.startswith('#Title:'): title=l[7:].strip()
        if l and not l.startswith('#') and '\t' in l and i+2<len(s) and re.fullmatch(r'[-\t ]+',s[i+2] or 'x') :
            h=l.split('\t'); j=i+3; R=[]
            while j<len(s) and s[j] and not s[j].startswith('#'): R.append(s[j].split('\t')); j+=1
            if R and name: o[name]=(title,h,R)
            i=j; continue
        i+=1
    return o
if __name__=='__main__':
    keep=re.compile(r'planet|transit|eclips|binar|exoplan|variab|velocit|spectr|LAMOST|APOGEE|GALAH|RAVE|DESI|visit|epoch|TESS',re.I); dull=re.compile(r'^(IV/38|IV/39|I/345|I/350|I/355|I/360|I/361|II/|I/3[0-4]|I/2)')
    for f in sys.argv[1:] or sorted(glob.glob('/home/claude/s4/viz/[0-9]*.txt')):
        T=tables(f); print('==',f.split('/')[-1][:-4],len(T),'tables with this star:',' '.join(T)[:1500])
        for n,(t,h,R) in T.items():
            if keep.search(t or '') and not dull.match(n): print('   ',n,'|',(t or '')[:90],'|',len(R),'rows |',dict(list(zip([x.strip() for x in h],[x.strip() for x in R[0]]))[:14]))
