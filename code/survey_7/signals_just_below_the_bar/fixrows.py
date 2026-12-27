import json,re
F={'440768655':'3360705947984565632','319428649':'3625450583966600448','159346961':'1721184405589729408','68059556':'1486829274564795008'}
p='/home/claude/s5/lap/l.txt'; L=open(p).read().split('\n'); out=[]
for l in L:
    v=l.split()
    if v and v[0] in F: print(v[0],v[1],'->',F[v[0]]); v[1]=F[v[0]]; l=' '.join(v)
    out.append(l)
open(p,'w').write('\n'.join(out))
