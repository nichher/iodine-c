"""A masked pixel (weight 0) that holds NaN must not spoil the chunk (review of the shared kernel, v3): the fit must give the same bits as
with a finite value under the same mask, on every backend that is built."""
import os, sys, unittest
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common, check_sync
from iodc import core, pipeline as P, data


class NanMask(unittest.TestCase):
    def test_nan_under_zero_weight(self):
        atlas, tem, O, _ = check_sync.load(); o = O[0]; ch = data.Chunks(o, tem); g = np.flatnonzero(ch.ok)[:24]; rng = np.random.default_rng(0)
        m = core.Model(*atlas, ('gauss',), osample=P.DEFAULT['osample']); n = len(g); flux = ch.flux[g].copy(); sw = np.ones_like(flux); k = rng.integers(5, 75, n); sw[np.arange(n), k] = 0
        wv = data.polyfit_rows(ch.pix, ch.wave[g]); p = np.zeros((n, m.np)); p[:, core.VEL] = ch.dv; p[:, core.TEM] = p[:, core.IOD] = 1; p[:, core.W0:core.W2] = wv; p[:, core.C0] = np.median(flux, 1); p[:, core.LSF] = 4.0
        vary = np.ones(p.shape, bool); vary[:, [core.W2, core.C2]] = False; out = {}
        for be in ('cpu', 'emu'):
            for name, val in (('finite', 0.0), ('nan', np.nan)):
                f = flux.copy(); f[np.arange(n), k] = val; cs = core.ChunkSet(m, f, sw.copy(), tem.wave[g], tem.flux[g]); r = cs.fit(p.copy(), vary, maxiter=60, backend=be); out[be, name] = r
            a, b = out[be, 'finite'], out[be, 'nan']
            self.assertTrue((b['status'] == a['status']).all(), be); self.assertTrue(np.isfinite(b['p'][a['status'] == 0]).all(), be)
            self.assertTrue(np.array_equal(a['p'], b['p'], equal_nan=True), f'{be}: parameters differ'); self.assertGreater((a['status'] == 0).sum(), n // 2)


if __name__ == '__main__': unittest.main()
