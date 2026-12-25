import urllib.request, os, sys, time
sys.path.insert(0,'/home/claude/skeptic3/code')
O='/home/claude/skeptic3/data/'
ids={113955503:64672487968175616,155011790:632918617100823680,88776521:91653506880644096,171426934:681693743184163456,145752521:2596966754509542784,149395591:687481568096635008,384880905:2784574014079749632}
for t,s in ids.items():
    for typ in ('EPOCH_PARAMETERS_RVS_SINGLE',):
        f=f'{O}{t}_{typ}.dat'
        if os.path.exists(f): continue
        u=f"https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE={typ}&ID=Gaia+DR4+{s}&RELEASE=Gaia+DR4&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_STANDARD"
        for k in range(3):
            try: b=urllib.request.urlopen(u,timeout=120).read(); open(f,'wb').write(b); print(t,typ,len(b),flush=True); break
            except Exception as e: print(t,typ,str(e)[:100]); time.sleep(3)
