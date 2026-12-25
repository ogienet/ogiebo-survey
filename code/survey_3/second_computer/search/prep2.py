
"""For each star that passed every rule: 13 x 13 pixel TESS images from up to 10 sectors, and every Gaia DR4 star within 3 arcminutes. Input .cache/fpp2/list.csv"""
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from vet2 import *
O='.cache/fpp2/'
def get(a):
    tic,ra,dec,s=a; out=f'{O}cut/{tic}_{s}.npz'
    if os.path.exists(out): return 1
    for k in range(5):
        try:
            b=urllib.request.urlopen(f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={dec}&y=13&x=13&units=px&sector={s}',timeout=250).read(); z=zipfile.ZipFile(io.BytesIO(b)); n=[x for x in z.namelist() if x.endswith('.fits')][0]
            h=fits.open(io.BytesIO(z.read(n))); d=h[1].data; H=h[1].header
            np.savez_compressed(out+'.tmp.npz',t=np.array(d['TIME'],float),q=np.array(d['QUALITY']),F=np.array(d['FLUX'],np.float32),w=h[2].header.tostring(),c0=int(H['1CRV4P']),r0=int(H['2CRV4P']),cam=int(h[0].header['CAMERA']),ccd=int(h[0].header['CCD'])); os.replace(out+'.tmp.npz',out); return 1
        except Exception as e: err=repr(e)[:150]; time.sleep(3+4*k)
    print('cutout failed',tic,s,err,flush=True); return 0
def near(a):
    tic,ra,dec=a; q=f"SELECT TOP 30000 source_id,ra,dec,phot_g_mean_mag AS g,phot_bp_mean_mag AS bp,phot_rp_mean_mag AS rp,bp_rp,parallax,parallax_error,ruwe,DISTANCE(POINT({ra},{dec}),POINT(ra,dec))*3600 AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},0.05))"
    d=tap(q); d['tic']=tic; return d
if __name__=='__main__':
    os.nice(5); L=pd.read_csv(O+'list.csv').drop_duplicates('tic'); t=time.time(); f=O+'neighbours.csv'; H=pd.read_csv(f,dtype={'source_id':'int64'}) if os.path.exists(f) else pd.DataFrame(columns=['tic']); new=L[~L.tic.isin(H.tic)]
    def job(r):
        S=secs(r['ra'],r['dec']); return int(r['tic']),choose(S,S[0] if S else 0,10),S
    with cf.ThreadPoolExecutor(6) as ex: SS=list(ex.map(job,L.to_dict('records')))
    J=json.load(open(O+'sectors.json')) if os.path.exists(O+'sectors.json') else {}; J.update({str(a):b for a,b,_ in SS}); json.dump(J,open(O+'sectors.json','w')); print('sectors',{a:(len(b),len(c)) for a,b,c in SS},flush=True)
    with cf.ThreadPoolExecutor(3) as ex: Q=list(ex.map(near,[(int(r.tic),r.ra,r.dec) for r in new.itertuples()]))
    if Q: H=pd.concat(([H] if len(H) else [])+Q,ignore_index=True); H.to_csv(f,index=False)
    print('neighbours',H.groupby('tic').size().to_dict(),f'{time.time()-t:.0f} s',flush=True)
    W=[(int(r.tic),r.ra,r.dec,s) for r in L.itertuples() for s in J[str(int(r.tic))]]
    with cf.ThreadPoolExecutor(8) as ex: g=list(ex.map(get,W))
    print('cutouts',sum(g),'of',len(g),f'{time.time()-t:.0f} s',flush=True)
