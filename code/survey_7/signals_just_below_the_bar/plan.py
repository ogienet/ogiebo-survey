# order of the full tests: best odds first, eight stars per batch
import json
R=json.load(open('/home/claude/nb/rows.json')); T=sorted(R,key=lambda t:-(float(R[t][2][3])+float(R[t][2][4]))); T=[t for t in T if t!='404469072']; print(len(T))
have=[t for t in T if R[t][1] in('lap','fin')]; print('kinds',{k:sum(R[t][1]==k for t in T) for k in ('lap','new','cu','fin')})
B=[T[i:i+8] for i in range(0,len(T),8)]
for i,b in enumerate(B): print(i,' '.join(b)); print('   ',' '.join('%s/%s'%(R[t][2][3],R[t][2][4]) for t in b))
open('/home/claude/s5/lap/l.txt','w').write('\n'.join(' '.join(map(str,R[t][0][:5]+[R[t][2][1] if abs(float(R[t][2][1])/float(R[t][0][5])-1)>1e-3 else R[t][0][5]]+R[t][0][6:12])) for t in T if R[t][1] in('new','cu'))+'\n')
json.dump(B,open('/home/claude/nb/batches.json','w'))
