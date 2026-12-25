# east: how many stars are checked / still waiting at each step (read-only)
import pandas as pd, glob, os, time
W='/home/claude/east/work/'; done=[os.path.basename(f)[:-5] for f in glob.glob(W+'*.done')]
p=pd.read_csv(W+'pass1.csv').drop_duplicates('gaia'); s=pd.read_csv(W+'stageA.csv').drop_duplicates('gaia'); f=pd.read_csv(W+'stageA_flag1.csv').drop_duplicates('gaia'); a=pd.read_csv(W+'stageA2.csv'); w=f[f.okA&~f.gaia.isin(a.gaia)]
print(time.strftime('%T'),'first cuts',len(p),'| archive-checked',len(s),'pass',int(f.okA.sum()),'| image-checked',len(a),'| waiting for images',len(w),w.src.value_counts().to_dict(),'median sectors',w.nsec.median())
