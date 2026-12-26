import sys,pandas as pd,numpy as np; sys.path.insert(0,'/home/claude/known_marion'); from check import known
L={}
for f in ('l2','l3','l4','l5','l6','l7','l8','l9','l10','l11'):
    for l in open(f'/home/claude/newpass/{f}.txt'):
        w=l.split(); L[int(w[0])]=(float(w[1]),float(w[4]),float(w[5]),float(w[3]))
for l in open('/home/claude/newpass/laptop1.txt'):
    w=l.split()
    if len(w)>=10 and w[0].isdigit() and int(w[0]) not in L: L[int(w[0])]=(float(w[1]),float(w[4]),float(w[5]),float(w[3]))
R=[401320412,21015230,288133137,287151358,233008520,198381906,198355020,198392766,459868484,309964948,224608257,258509677,198417417,165311940,356735570,467362681,160551250,198178835,219854818,219799142,160601892,237096618,237100982,219789029,230135119,207501179,233198793,198356466,376847407,236763819,198187999,219775604,229737478,219799534,328999970,198556042]
for t in R:
    P=L.get(t,(None,))[0]
    try: d=known(tic=t,period=P,online=False)
    except Exception as e: print(t,'ERR',repr(e)[:100]); continue
    c=[x for x in ('source','name','period_d','kind','url','link','date','note') if x in d.columns]
    print(t,'P',P,d.attrs.get('verdict'),'|',[tuple(str(v)[:70] for v in r) for r in d[c].itertuples(index=False)][:5],'| mentions',str(d.attrs.get('mentions'))[:200])
