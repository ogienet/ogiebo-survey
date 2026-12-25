# first source_id of the first file of every region -> which region holds a star
from rng import *; import re, concurrent.futures as cf, pandas as pd
S=[l.split('\t') for l in open('/home/claude/gbulk/sizes.txt') if l.startswith('./data')]; S=[(a[2:],int(b)) for a,b in S]
D={}
for f,s in S: D.setdefault(re.search(r'region=(\w+)/',f)[1],[]).append((f,s))
def first(fs):
    f,s=fs; r=RF(B+f,s,tail=40000); m=pq.ParquetFile(r).metadata; st=m.row_group(0).column(1).statistics; e=m.row_group(m.num_row_groups-1).column(1).statistics; return st.min,e.max,m.num_rows
def go(k):
    v=sorted(D[k]); a=first(v[0]); z=first(v[-1]) if len(v)>1 else a; return dict(region=k,n=len(v),lo=a[0],hi=z[1])
if __name__=='__main__':
    with cf.ThreadPoolExecutor(12) as ex: R=pd.DataFrame(list(ex.map(go,sorted(D))))
    R=R.sort_values('lo'); R.to_csv('regions.csv',index=False); print(R.head(6).to_string()); print(R.tail(4).to_string()); print('overlaps',((R.lo.values[1:]-R.hi.values[:-1])<0).sum(),'of',len(R))
