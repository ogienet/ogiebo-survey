"""helpers for the notes on single stars"""
import sys; sys.path.insert(0,'/home/claude/p6'); import numpy as np
def season(ra):   # two and a half months on both sides of the month in which the star is highest at midnight
    import datetime as D
    m=D.date(2027,9,22)+D.timedelta(days=ra/15*365.25/24); a,b=m-D.timedelta(days=75),m+D.timedelta(days=75); return m.strftime('%B'),a.strftime('%B'),b.strftime('%B')
if __name__=='__main__':
    import facts5 as FA; from facts5 import M,T
    for t in M.ORDER: print(M.NAME[t],t,round(T.ra[t]/15,1),'h',round(T.dec[t],1),season(T.ra[t]),'lim',round(T.lim3[t]),'T',round(T['T'][t],1))
