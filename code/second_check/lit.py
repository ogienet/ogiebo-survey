import sys; sys.path.insert(0,'/home/claude/skeptic2/code')
from gaia_nb import T,B
import urllib.request, json, concurrent.futures as cf, time, re
def g(u,to=40):
    for k in range(2):
        try:
            return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-urllib'}),timeout=to).read().decode('utf8','replace')
        except Exception as e: err='ERR '+str(e)[:80]; time.sleep(1)
    return err
def one(t):
    tic=t['tic']; o={}
    s=g(f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json")
    try:
        j=json.loads(s); o['exofop']={k:j.get(k) for k in ('planet_parameters','planet_disposition','tois','tfops','files','spectroscopy','imaging','observing_notes','confirmed_planets','ctois','community_tois') if k in j}; o['keys']=list(j.keys())
        bi=j.get('basic_info',{}); o['bi']={k:bi.get(k) for k in ('star_names','confirmed_planets','kepler_kics')}
    except Exception: o['exofop']=s[:150]
    v=g(f"https://vsx.aavso.org/index.php?view=api.list&ra={t['ra']}&dec={t['dec']}&radius=0.0125&format=json"); o['vsx']=re.sub(r'\s+',' ',v)[:500]
    return tic,o
T=[t for t in T if t['tic'] in ('406537067','165223755','14826370')]
with cf.ThreadPoolExecutor(3) as ex: R=dict(ex.map(one,T))
json.dump(R,open(B+'out/lit2.json','w'),indent=1)
for k,v in R.items():
    e=v['exofop']
    if isinstance(e,dict): e={a:(b if not isinstance(b,list) else (len(b),b[:1])) for a,b in e.items() if b}
    print(k,'| BI',v.get('bi'),'| EXOFOP',str(e)[:600],'| VSX',v['vsx'][:300])
print(R[T[0]['tic']].get('keys'))
