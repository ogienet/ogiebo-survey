"""Transit search on the NVIDIA card (box least squares).

Checked on Dec 23, 2026 on the NZXT PC: given only the star TOI-700 and a 3 to 45 day range, it found all four
known planets in 37 TESS sectors (16.0511, 9.9772, 37.4234 and 27.8101 days). One pass is about 4 seconds.

    import gpu_transit_search as g
    t, y, s = g.load_star(150428135, 'some/folder')      # time, brightness change, noise
    for p in g.find_planets(t, y, s, pmin=3, pmax=45): print(p)

Your own light curves work too: pass times in days, brightness minus 1 (already flattened) and the noise per point.
"""
import os, re, time, warnings, urllib.request, concurrent.futures as cf
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

def load_nvidia():
    """Load the pip-installed NVIDIA libraries by hand. Needed since gcc was added: CuPy no longer looks in their folder."""
    import sys, glob, ctypes
    for part in ('cuda_runtime/lib/libcudart.so.*', 'nvjitlink/lib/libnvJitLink.so.*', 'cuda_nvrtc/lib/libnvrtc.so.*',
                 'cufft/lib/libcufft.so.*', 'cublas/lib/libcublasLt.so.*', 'cublas/lib/libcublas.so.*'):
        for d in sys.path:
            hit = sorted(glob.glob(os.path.join(d, 'nvidia', part))) if d else []
            if hit: ctypes.CDLL(hit[0], mode=ctypes.RTLD_GLOBAL); break
    for d in sys.path:                                  # CuPy also needs the header files to build its programs
        home = os.path.join(d, 'nvidia', 'cuda_runtime') if d else ''
        if os.path.isdir(os.path.join(home, 'include')): os.environ.setdefault('CUDA_PATH', home); break

load_nvidia()
import cupy as cp

STORE = 'https://stpubdata.s3.amazonaws.com/'
WIDTHS = (2, 3, 4, 6, 8, 12, 16, 24, 36, 54)          # transit lengths tried, in 1/1024 of the period
_ker = None

def _get(url, tries=4):
    for k in range(tries):
        try: return urllib.request.urlopen(url, timeout=60).read()
        except Exception:
            if k == tries - 1: raise
            time.sleep(1 + k)

def list_2min(tic, sectors=range(1, 116)):
    """Names of the star's 2-minute TESS light curves on NASA's bulk store."""
    z = f'{int(tic):016d}'; tid = '/'.join(z[i:i+4] for i in range(0, 16, 4))
    def one(sec):
        x = _get(f'{STORE}?list-type=2&prefix=tess/public/tid/s{sec:04d}/{tid}/').decode()
        return [k for k in re.findall(r'<Key>([^<]+)</Key>', x) if k.endswith('s_lc.fits')]
    with cf.ThreadPoolExecutor(16) as ex: return sorted(sum(ex.map(one, sectors), []))

def download(keys, folder):
    os.makedirs(folder, exist_ok=True)
    def one(k):
        fn = os.path.join(folder, os.path.basename(k))
        if not os.path.exists(fn):
            b = _get(STORE + k); open(fn + '.part', 'wb').write(b); os.replace(fn + '.part', fn)
        return fn
    with cf.ThreadPoolExecutor(16) as ex: return list(ex.map(one, keys))

def clean(path, bin_min=10, window_days=1.0, trim_days=0.2):
    """Good points only, averaged to bin_min, slow drift removed with a running median, gap edges trimmed."""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        with fits.open(path) as h:
            d = h[1].data; t = np.array(d['TIME'], float); f = np.array(d['PDCSAP_FLUX'], float); q = np.array(d['QUALITY'])
    ok = np.isfinite(t) & np.isfinite(f) & (q == 0); t, f = t[ok], f[ok]
    if t.size < 2000: return None
    per = 1440/bin_min; win = int(window_days*per) | 1; cut = int(trim_days*per)
    f = f/np.median(f); u, inv = np.unique(np.floor(t*per).astype(int), return_inverse=True); n = np.bincount(inv)
    tb, fb = np.bincount(inv, t)/n, np.bincount(inv, f)/n; k = n >= 0.6*bin_min/2; tb, fb = tb[k], fb[k]
    out = np.full(tb.size, np.nan); seg = np.r_[0, np.where(np.diff(tb) > 0.3)[0] + 1, tb.size]
    for a, c in zip(seg[:-1], seg[1:]):
        if c - a < win + 2*cut: continue
        v = fb[a:c]/median_filter(fb[a:c], size=win, mode='nearest'); v[:cut] = np.nan; v[-cut:] = np.nan; out[a:c] = v
    g = np.isfinite(out); tb, y = tb[g], out[g] - 1
    if tb.size < 200: return None
    s = 1.4826*np.median(np.abs(y - np.median(y))); g = (y < 3.5*s) & (y > -12*s)
    return tb[g], y[g], np.full(g.sum(), s)

def load_star(tic, folder, **kw):
    parts = [p for p in (clean(f, **kw) for f in download(list_2min(tic), folder)) if p is not None]
    if not parts: raise ValueError(f'no usable 2-minute data for TIC {tic}')
    t, y, s = (np.concatenate([p[i] for p in parts]) for i in range(3)); o = np.argsort(t); return t[o], y[o], s[o]

def _kernel():
    global _ker
    if _ker is None:
        _ker = cp.RawKernel(r"""
#define NB 1024
extern "C" __global__ void bls(const float* __restrict__ t, const float* __restrict__ wy, const float* __restrict__ w, const int N,
  const float* __restrict__ freq, const int nf, const int* __restrict__ wid, const int nw, float* best, int* bi, int* bw) {
  const int j = blockIdx.x*blockDim.x + threadIdx.x; if (j >= nf) return;
  float s[NB], r[NB]; for (int b=0;b<NB;b++){s[b]=0.f;r[b]=0.f;}
  const float f = freq[j];
  for (int i=0;i<N;i++){ float ph=t[i]*f; ph-=floorf(ph); int b=(int)(ph*NB); if(b>=NB)b=NB-1; s[b]+=wy[i]; r[b]+=w[i]; }
  float bst=0.f; int ib=0,iw=0;
  for (int k=0;k<nw;k++){ const int m=wid[k]; float A=0.f,R=0.f; for(int b=0;b<m;b++){A+=s[b];R+=r[b];}
    const float Rmin=0.4f*m/NB;
    for(int b=0;b<NB;b++){ if(A<0.f && R>Rmin){ const float v=A*A/(R*(1.f-R)); if(v>bst){bst=v;ib=b;iw=m;} }
      int e=b+m; if(e>=NB)e-=NB; A+=s[e]-s[b]; R+=r[e]-r[b]; } }
  best[j]=bst; bi[j]=ib; bw[j]=iw; }""", 'bls', options=('-use_fast_math',))
    return _ker

def search(t, y, s, pmin=3.0, pmax=45.0, qmin=0.003, oversample=3, widths=WIDTHS, burst=8e8):
    """One pass. burst keeps each trip to the card well under a second, so Windows never resets it."""
    ker = _kernel(); t0 = t.min(); W = 1/s**2; tot = W.sum(); w = W/tot; yy = y - (w*y).sum()
    tt, ww, wy = (cp.asarray(v, dtype=cp.float32) for v in (t - t0, w, w*yy))
    f = np.arange(1/pmax, 1/pmin, qmin/(oversample*(t.max() - t0))); wid = cp.asarray(widths, dtype=cp.int32)
    best, bi, bw = np.zeros(f.size, 'f4'), np.zeros(f.size, 'i4'), np.zeros(f.size, 'i4')
    chunk = max(128, int(burst/t.size)//128*128)
    for a in range(0, f.size, chunk):
        ff = cp.asarray(f[a:a+chunk], dtype=cp.float32); o = cp.zeros(ff.size, 'f4'), cp.zeros(ff.size, 'i4'), cp.zeros(ff.size, 'i4')
        ker(((ff.size + 127)//128,), (128,), (tt, wy, ww, np.int32(tt.size), ff, np.int32(ff.size), wid, np.int32(wid.size)) + o)
        best[a:a+chunk], bi[a:a+chunk], bw[a:a+chunk] = (v.get() for v in o)
    strength = np.sqrt(best*tot); j = int(strength.argmax()); P = 1/f[j]
    return dict(period=P, t0=(bi[j] + bw[j]/2)/1024*P + t0, duration=bw[j]/1024*P, strength=float(strength[j]), periods=1/f, strengths=strength)

def measure(t, y, s, P, tc, D):
    ph = (t - tc + P/2) % P - P/2; i = np.abs(ph) < D/2; o = (np.abs(ph) > D) & (np.abs(ph) < 4*D); n = np.round((t - tc)/P).astype(int)
    base = np.average(y[o], weights=1/s[o]**2); dep = lambda m: base - np.average(y[m], weights=1/s[m]**2) if m.any() else np.nan
    return dict(depth_ppm=dep(i)*1e6, odd_ppm=dep(i & (n % 2 != 0))*1e6, even_ppm=dep(i & (n % 2 == 0))*1e6, transits=np.unique(n[i]).size)

def find_planets(t, y, s, passes=6, min_strength=7.3, **kw):
    """Repeat: search, record, cut that signal out, search again. Stops below min_strength (a working threshold, not a proof)."""
    out = []
    for _ in range(passes):
        r = search(t, y, s, **kw)
        if r['strength'] < min_strength: break
        P, tc, D = r['period'], r['t0'], r['duration']
        out.append(dict(period=P, t0=tc, duration_h=D*24, strength=r['strength'], **measure(t, y, s, P, tc, D)))
        m = np.abs((t - tc + P/2) % P - P/2) > 0.8*D; t, y, s = t[m], y[m], s[m]
    return out
