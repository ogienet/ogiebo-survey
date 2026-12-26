import sys,json,re; sys.path.insert(0,'/home/claude/s4'); import mk4 as M
T=M.T; N=len(M.ORDER); W=[t for t in M.ORDER if t in M.W]; LONG={383674218,188312369,285879503,290082493,325056068,249674160,2047384039,427588058,377977800,358825071,314208677,255875708,427585725,431425445,341873250,198146616,418291693,407572708,428773526,379632242,148932571,147897925}; SHORT={378293255,305859183}; SEC={428776001,404714620}
assert LONG|SHORT|SEC==set(M.ORDER)
ev=lo=0; ex=0.
for d in ('skeptic7','skeptic9'):
    for l in open(f'/home/claude/{d}/data/single2.out'):
        m=re.search(r'TIC (\d+): sectors (\d+); dips with enough clean data (\d+).*?>3s (\d+), 2-3s (\d+), <2s (\d+) \(chance predicts ([\d.]+)\)',l)
        if m and int(m[1]) in M.NUM: ev+=int(m[3]); lo+=int(m[6]); ex+=float(m[7])
# from the laptop's lists (typed): signals that passed the automatic round and had no earlier report, and how their odds split
L=json.load(open('/home/claude/s4/laptop_counts.json'))
word=lambda n:{19:'Nineteen',20:'Twenty',26:'Twenty-six',25:'Twenty-five',2:'two',3:'three'}[n]
X=dict(pub=L['pub'],nshort=len(SHORT),nlong=len(LONG),nsecond=len(SEC),secword=word(len(SEC)),nsecfields=L['nsecfields'],sec_checked=L['sec_checked'],sec_new=L['sec_new'],passed=L['passed'],good=L['good'],goodcap=word(N),dips=ev,lowdips=lo,expdips=round(ex),solid=N-len(W),solidcap=word(N-len(W)),zenfiles=L['zenfiles'],zenrec=L['zenrec'],kostovcap=L['kostovcap'],kostovlist=', '.join(f'@{t}@' for t in L['kostov'][:-1])+f' and @{L["kostov"][-1]}@',nbeyond=int((T.P>2.2).sum()),above80=int((T.lim3>=80).sum()),other=L['other'],hi=L['hi'],hilist=', '.join(map(str,L['hilist'][:-1]))+f' and {L["hilist"][-1]}',mid=L['mid'],lo=L['lo'])
assert X['other']==X['hi']+X['mid']+X['lo'] and X['passed']==X['other']+X['good'] and X['good']==N+5
big=[M.NUM[t] for t in M.ORDER if t not in M.W and T.Rp[t]>1.2 and T.eRp[t]/T.Rp[t]<=.0805]; assert big==[57,60,62,64,65,66,67,68,71,73],big
json.dump(X,open('/home/claude/s4/counts.json','w')); print(X)
