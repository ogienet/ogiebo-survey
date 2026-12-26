import json,mk4 as M,numpy as np
HP=M.hidden()
for t in M.ORDER: assert (HP[t]<9)==(t in M.W),(t,HP[t])
a,b,c,S=M.tables(HP); T=M.T
json.dump(dict(t3=a,t4=b,t5=c,S={str(k):v for k,v in S.items()},HP={str(k):float(v) for k,v in HP.items()},NUM={str(k):v for k,v in M.NUM.items()}),open('/home/claude/s4/tables.json','w'))
if __name__=='__main__':
    print(a);print();print(b);print();print(c)
