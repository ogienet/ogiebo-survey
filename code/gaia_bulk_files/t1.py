from fetch import *; import io
F=pd.read_csv('/home/claude/east/work/finalists.csv'); n=0
for s in F.dr4.astype('int64').values[:60]:
    fn=cachename(s,'/home/claude/east/cache')
    if not os.path.exists(fn): continue
    a=pd.read_csv(fn); t=time.time(); b=grab(s); print(s,len(a),None if b is None else len(b),'%.1fs'%(time.time()-t)); n+=1
    if n==1: print(list(a.columns)); print(list(b.columns)); print(a.iloc[:2].to_string()); print(b.iloc[:2].to_string())
    if b is not None and len(a)==len(b):
        k=b.sort_values('transit_id').reset_index(drop=True); j=a.sort_values('transit_id').reset_index(drop=True) if 'transit_id' in a else a
        for c in ('g_flux','bp_flux','rp_obs_time'): print('   ',c,np.nanmax(np.abs(j[c].values.astype(float)/k[c].values.astype(float)-1)),end='')
        print()
    if n>=4: break
pickle.dump(FT,open(FC,'wb'))
