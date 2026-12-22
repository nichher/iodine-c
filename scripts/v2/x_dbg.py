"""Why does order identification fail? Per-order match correlation and matched index for each frame (no fit, no velocity)."""
import sys, os, shutil; import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import numpy as np
from astropy.io import fits
from hires2 import extract2 as E
from iodc import harness as H, v2
sys.path.insert(0, H.HIRESRV)
from hiresrv import koa
st, night = sys.argv[1], sys.argv[2]; W = H.ROOT + '/work/x2dbg/'
o = [x for x in H.observations(st, extra=v2.EXTRA[st]) if x.night == night][0]
with fits.open(o.path) as h: ref = h[0].data.astype(float); hdr = h[0].header
ids = [str(hdr[k]).replace('.fits', '') for k in hdr if k.startswith('COADD')]
listing = koa.night_listing(night, H.ROOT + '/work/x2tmp/tap'); pf = np.load(sys.argv[3]).astype(float) if len(sys.argv) > 3 else 1.0
for k in ids:
    koa.download([k], W, listing); sci, var, gpm = E.basic(W + k + '.fits'); os.remove(W + k + '.fits'); sci = sci / pf
    tr = E.trace_orders(sci); F = np.array([E.extract_order(sci, var / pf ** 2 if np.ndim(pf) else var, gpm, c)[0] for c in tr]); idx, cc = E.match_orders(F, ref[0])
    print(k, "bad-pixel frac %.4f max %.0f" % (1 - gpm.mean(), np.nanmax(sci)), "nan frac new", np.round(np.isnan(F[idx]).mean(1), 2).tolist()); print(k, "frame shape", sci.shape, 'traces', len(tr), 'trace centres at mid row', np.round(tr[:, tr.shape[1] // 2]).astype(int).tolist())
    print('  idx', idx.tolist()); print('  cc ', np.round(cc, 2).tolist()); print('  finite frac per ref order', np.round(np.isfinite(ref[0]).mean(1), 2).tolist(), 'median flux new', np.round(np.nanmedian(F[idx], 1)).astype(int).tolist())
