# small downloads for batch 3, into my own folder only: Gaia per-epoch spectra table (times) and dust for the two stars missing from the coordinator's list
import sys, urllib.request, os, time, re, json; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import *; from cfg16 import _T,_want
for t in _want:
    f=f'{O}{t}_EPOCH_PARAMETERS_RVS_SINGLE.dat'
    if os.path.exists(f) and os.path.getsize(f)>500: print(t,'have'); continue
    s=int(_T[t].gaia_dr4); u=f"https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE&ID=Gaia+DR4+{s}&RELEASE=Gaia+DR4&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_STANDARD"
    for k in range(3):
        try: b=urllib.request.urlopen(u,timeout=90).read(); open(f,'wb').write(b); print(t,len(b),'bytes; rows',b.count(b'\n')-1,flush=True); break
        except Exception as e: print(t,str(e)[:100],flush=True); time.sleep(3)
X=json.load(open(O+'ebv_extra.json')) if os.path.exists(O+'ebv_extra.json') else {}
for t in _want:
    if t in EBV or str(t) in X: continue
    r=_T[t]
    try: b=urllib.request.urlopen(f"https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr={r.ra:.4f}+{r.dec:+.4f}+equ+j2000",timeout=60).read().decode(); m=re.findall(r'<meanValueSandF>\s*([\d.]+)',b); X[str(t)]=float(m[0]); print(t,'E(B-V) whole sightline',X[str(t)],flush=True)
    except Exception as e: print(t,'dust ERR',str(e)[:120])
json.dump(X,open(O+'ebv_extra.json','w'))
