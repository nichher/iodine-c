"""Regression tests for the bugs found by the outside review (2026-12-22). Each failed before the fix, on synthetic input."""
import resource, unittest
import numpy as np
import common  # noqa: F401
from iodc import core

AW = np.arange(5000, 5040, .0044); AF = 1 - .4 * np.exp(-((AW % .31) - .15) ** 2 / 2e-4)
TW = np.arange(5015, 5025, .0024); TF = 1 - .5 * np.exp(-((TW % .9) - .4) ** 2 / 2e-3); N = 80


def par(m, w=2.0):
    p = np.zeros((1, m.np)); p[0, :10] = 0, 1, 1, 5020, .024, 0, 1e5, 0, 0, w; return p


class Robust(unittest.TestCase):
    def setUp(self):
        self.m = core.Model(AW, AF, ('gauss',)); self.cs = self.m.chunks(np.ones((1, N)), None, TW[None], TF[None]); self.d = self.cs.eval(par(self.m))[0]

    def test_padding_smaller_than_lsf_is_rejected(self):
        for pad, ok in ((12, True), (10, True), (9, False), (0, False)):
            self.assertEqual(self.m.chunks(np.ones((1, N)), None, TW[None], TF[None], pad=pad).eval(par(self.m))[1][0] == 0, ok, pad)

    def test_singular_matrix_is_reported(self):
        cs = self.m.chunks(self.d, None, TW[None], np.ones((1, len(TW)))); v = np.zeros((1, self.m.np), bool); v[0, [0, 3, 6]] = 1
        r = cs.fit(par(self.m), v); self.assertEqual(r['status'][0], 4)

    def test_no_evaluable_step_is_not_convergence(self):
        """Start with the last model sample exactly on the end of the atlas and data that pull it outwards: every trial
        step leaves the atlas, so the fit cannot move although it is far from the minimum."""
        tw = np.arange(AW[-1] - 4, AW[-1] + 4, .0024); tf = 1 - .5 * np.exp(-((tw % .9) - .4) ** 2 / 2e-3); q = par(self.m)
        mk = lambda d: self.m.chunks(d, None, tw[None], tf[None])
        q[0, 3] = AW[-1] - 49.5 * .024 + 1e-10
        while mk(np.ones((1, N))).eval(q)[1][0] != 0: q[0, 3] = np.nextafter(q[0, 3], 0)
        d = mk(np.ones((1, N))).eval(q)[0]; d = np.interp(np.arange(N) + 1.5, np.arange(N), d[0])[None]
        v = np.zeros((1, self.m.np), bool); v[0, 3] = 1; r = mk(d).fit(q, v)
        if np.isfinite(r['p'][0, 3]) and r['p'][0, 3] < q[0, 3]:      # pulled inwards: use the other direction
            d = np.interp(np.arange(N) - 1.5, np.arange(N), mk(np.ones((1, N))).eval(q)[0][0])[None]; r = mk(d).fit(q, v)
        self.assertFalse(abs(r['p'][0, 3] - q[0, 3]) > 1e-6); self.assertNotEqual(r['status'][0], 0)

    def test_no_leak_on_bad_template(self):
        cs = self.m.chunks(self.d, None, TW[None, :3], TF[None, :3]); rss = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
        for _ in range(50): cs.eval(par(self.m))
        a = rss()
        for _ in range(500): cs.eval(par(self.m))
        self.assertLess(rss() - a, 20)

    def test_failure_blanks_covariance(self):
        q = par(self.m); q[0, 3] = 9000; r = self.cs.fit(q, np.ones((1, self.m.np), bool), cov=True)
        self.assertGreaterEqual(r['status'][0], 2); self.assertTrue(np.isnan(r['cov']).all())

    def test_folded_wavelength_grid_is_rejected(self):
        q = par(self.m); q[0, 5] = 4e-4; self.assertNotEqual(self.cs.eval(q)[1][0], 0)


if __name__ == '__main__':
    unittest.main()
