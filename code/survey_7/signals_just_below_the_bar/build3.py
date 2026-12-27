import glob,pandas as pd
N={int(l.split()[0]):l.split() for l in open('/home/claude/nb3/near3.txt')}; R={}
for f in sorted(glob.glob('/home/claude/s5/lap/[a-z].txt')):
    for l in open(f):
        v=l.split()
        if len(v)>=11 and v[0].isdigit() and int(v[0]) in N: R.setdefault(int(v[0]),(v[:12],'lap'))
for l in open('/home/claude/nb/lapnew.txt'):
    v=l.split(); R.setdefault(int(v[0]),(v,'new'))
for f in glob.glob('/home/claude/s6/cu*_rows.txt'):
    for l in open(f):
        v=l.split()
        if v and v[0].isdigit() and int(v[0]) in N: R.setdefault(int(v[0]),([v[0],v[1],v[2],v[3],v[4],v[5],v[6],'%.3f'%(24*float(v[7])),v[-4],'0-0',v[-3],v[-2]],'cu'))
fin=pd.read_csv('/home/claude/np5/work/finalists.csv',dtype={'gaia':'int64','dr4':'int64'})
for r in fin[fin.tic.isin(N)].to_dict('records'):
    R[r['tic']]=(['%d'%r['tic'],'%d'%r['dr4'],'%.6f'%r['ra'],'%.6f'%r['dec'],'%.3f'%r['T'],'%.6f'%r['P'],'%.6f'%r['t0'],'%.3f'%(24*r['dur']),'%.6f'%r['depth'],r['src'][1:5].lstrip('0')+'-'+r['src'][-1],'0','0'],'fin')
R={t:v for t,v in R.items() if t in N}; print(len(N),len(R),[t for t in N if t not in R]); out=[]; bad=[]
for t,(v,s) in R.items():
    P=float(N[t][1]); q=float(v[5]); 
    if abs(P/q-1)>1e-3: bad.append((t,P,q,round(P/q,3),s))
print('period differs',bad)
open('look.txt','w').write('\n'.join('%s %s %s %s %s %s | %s %s/%s %s'%(v[0],v[1],v[2],v[3],v[4],N[t][1],s,N[t][3],N[t][4],N[t][5]) for t,(v,s) in R.items())+'\n')
import json; json.dump({t:[v,s,N[t]] for t,(v,s) in R.items()},open('rows.json','w'))
