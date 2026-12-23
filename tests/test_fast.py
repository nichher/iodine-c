"""The C code of the extraction (src/ioex.c) against the Python reference, on a small made-up frame, offline. On the machines tried the results are
the same to the last bit (docs/speed_extract.md); the tests allow 1e-12, in case another numpy adds up in another order."""
import os, tempfile, unittest, warnings
import numpy as np
import common  # noqa: F401
from iodc import fast, hires


def same(t, a, b, tol=1e-12):
    a, b = np.asarray(a), np.asarray(b); t.assertEqual(a.shape, b.shape); np.testing.assert_allclose(b, a, rtol=tol, atol=0, equal_nan=True)


def frame(nr=960, nc=150, seed=0):
    """Eight tilted, curved orders with noise, cosmic rays, a dead column and two faint stretches."""
    rng = np.random.default_rng(seed); y = np.arange(nr) / nr; x = np.arange(nc); im = np.full((nr, nc), 20.0)
    cen = np.array([8 + 18 * k + 7 * y + 2 * y ** 2 for k in range(8)])
    for k, c in enumerate(cen): im += (3e4 / (k + 1) * (1 + .3 * np.sin(np.arange(nr) / 9)))[:, None] * np.exp(-.5 * ((x - c[:, None]) / 1.3) ** 2)
    im[400:420] *= .001; im = rng.poisson(im) - 20.0 + rng.normal(0, 3, im.shape); hit = rng.integers(0, nr, 60), rng.integers(0, nc, 60); im[hit] += rng.uniform(100, 6e4, 60); im[:, 77] *= .8; return im, cen


class Fast(unittest.TestCase):
    def setUp(self):
        old = os.environ.get('IODC_EXTRACT'); self.addCleanup(lambda: os.environ.pop('IODC_EXTRACT', None) if old is None else os.environ.update(IODC_EXTRACT=old))
        w = warnings.catch_warnings(); w.__enter__(); self.addCleanup(w.__exit__, None, None, None); warnings.simplefilter('ignore')

    def both(self, f):
        out = []
        for m in ('python', 'c'): os.environ['IODC_EXTRACT'] = m; out.append(f())
        return out

    def test_switch(self):
        os.environ.pop('IODC_EXTRACT', None); self.assertTrue(fast.on()); os.environ['IODC_EXTRACT'] = 'python'; self.assertFalse(fast.on()); os.environ['IODC_EXTRACT'] = 'fortran'; self.assertRaises(ValueError, fast.on)

    def test_orders(self):
        from hires2 import extract2 as E
        im, cen = frame(); a, b = E.trace_orders(im), fast.trace_orders(im); self.assertGreaterEqual(len(a), 7); same(self, a, b); n = 0
        for bad in (False, True):      # with and without pixels that are not finite
            if bad: im[100:103, 30:50] = np.nan; im[200, 28] = np.inf
            g = np.isfinite(im); var = np.clip(im, 0, None) + 9.61
            for c in [*cen, cen[0] - 7, cen[7] + 8]:      # the last two run along the edges of the image
                p, q = E.extract_order(im, var, g, c), fast.extract_order(im, None, None, c); same(self, p[0], q[0]); same(self, p[1], q[1]); self.assertEqual(p[2], q[2]); n += p[2]
            g[:, 60:62] = False; p, q = E.extract_order(im, var, g, cen[3]), fast.extract_order(im, var, g, cen[3]); same(self, p[0], q[0]); same(self, p[1], q[1]); self.assertEqual(p[2], q[2])
        self.assertGreater(n, 20)      # cosmic rays were repaired

    def test_flat_and_medians(self):
        from hires2 import extract2 as E
        from scipy.ndimage import median_filter
        rng = np.random.default_rng(1); y = np.arange(300)[:, None]; x = np.arange(37); S = rng.poisson(5e4 * (1 + np.sin(y / 60) / 2) * np.exp(-.5 * ((x - 15) / 6) ** 2) + 1).astype(float)
        same(self, E.pixel_flat([S])[0], fast.pixel_flat(S))
        for a in (S, S[:, 3], np.round(S / 1e4), S[:20]): np.testing.assert_array_equal(median_filter(a, (41, 1)[:a.ndim], mode='nearest'), fast.median_filter(a, 41))      # also ties, and fewer rows than the window
        for n in (1, 2, 3, 13, 14, 1000, 1001): v = rng.integers(0, 50, n).astype(float); self.assertEqual(np.median(v), fast.median(v))

    def test_raw_frame(self):
        """Reading: overscan, gain, mirror image, flat, saturation, blank pixels, and the sum of quartz frames."""
        from astropy.io import fits
        rng = np.random.default_rng(2); pf = rng.uniform(.8, 1.2, (4076, 683))
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, 'f.fits'); h = fits.Header(); h['CCDGAIN'], h['DETLSIZE'], h['BINNING'] = 'low', 'x', '3,1'; H = fits.HDUList([fits.PrimaryHDU(header=h)])
            for det in ('[4096:2048,1:4096]', '[2048:4096,1:4096]'):
                v = rng.integers(900, 1100, (4096, 713)); v[:, 300] = 60000; v[50, 100] = 0; v[60, 700] = 0; x = fits.ImageHDU((v - 32768).astype('>i2')); x.header['BZERO'], x.header['BLANK'], x.header['DATASEC'], x.header['DETSEC'] = 32768, -32768, '[5:687,1:4096]', det; H.append(x)
            H.writeto(p)
            for ccd in (1, 2):
                im, _, _, sat = hires.read(p, ccd); a, b = self.both(lambda: hires.electrons(p, ccd, pf)); same(self, im / pf, a[0]); same(self, a[0], b[0]); np.testing.assert_array_equal(sat, b[1]); np.testing.assert_array_equal(a[1], b[1]); self.assertEqual(int(np.isnan(b[0]).sum()), 1 + 683)
                a, b = self.both(lambda: hires.electrons(p, ccd, add=hires.electrons(p, ccd, add=0)[0])[0]); same(self, a, b); same(self, 2 * im.astype(np.float32).astype(float), b)

    def test_wavelengths(self):
        from scipy.ndimage import gaussian_filter1d
        rng = np.random.default_rng(3); w = np.arange(4985., 6320., .02); f = 1 - .5 * rng.random(len(w)) ** 8; f = gaussian_filter1d(f, 2)
        S = np.array([gaussian_filter1d(np.interp(a, w, f), 1.7) * 1e4 for a in hires.dispersion(np.array([3.0, .5, -.3, .1, .05]))]); S = rng.poisson(np.vstack([S[:1] * 0 + 1e4, S])).astype(float)
        a, b = self.both(lambda: hires.identify(S, (w, f))); np.testing.assert_array_equal(a[0], b[0]); same(self, a[1], b[1]); same(self, a[2]['coef'], b[2]['coef'], 1e-9); self.assertEqual(a[2]['n_segments'], b[2]['n_segments'])
        im, cen = frame(4076); same(self, *self.both(lambda: hires._side_background(im, np.interp(np.linspace(0, 1, 4076), np.linspace(0, 1, cen.shape[1]), cen[2]))))


if __name__ == '__main__':
    unittest.main()
