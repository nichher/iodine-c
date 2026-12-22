"""The v2 extraction must conserve flux while the trace crosses pixels (the v1 extraction rippled by 1-2% there), and repair a cosmic ray."""
import os, sys, unittest
import numpy as np
from math import erf
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def frame(nr=960, nc=40, cross=6.0, flux=1e5, sigma=1.3, sky=50.0):
    """Tilted trace with a Gaussian profile integrated exactly over each pixel; flux varies slowly along the order."""
    cen = 15.0 + cross * np.arange(nr) / nr; f = flux * (1 + .2 * np.sin(np.arange(nr) / 40.0)); edges = np.arange(nc + 1) - .5
    E = np.vectorize(erf)((edges[None] - cen[:, None]) / (sigma * np.sqrt(2))); img = f[:, None] * (E[:, 1:] - E[:, :-1]) / 2 + sky
    return img, cen, f


class Extract2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            from hires2 import extract2
        except ImportError as e:      # extract2 imports the archive/calibration stack at module level
            raise unittest.SkipTest(f'extract2 needs its optional packages: {e}')
        cls.E = extract2

    def test_flux_is_conserved_across_pixel_crossings(self):
        img, cen, f = frame(); out, err, nrep = self.E.extract_order(img, img.copy(), np.ones(img.shape, bool), cen)
        r = out / f; self.assertLess(np.nanstd(r), 2e-4); self.assertLess(abs(np.nanmean(r) - 1), 2e-3)

    def test_cosmic_ray_is_repaired(self):
        img, cen, f = frame(); img[500, 18] += 5e4; out, err, nrep = self.E.extract_order(img, img.copy(), np.ones(img.shape, bool), cen)
        # the hit adds 50% to the row. Two repair passes leave 0.5 x (profile fraction of the pixel)^2, here 4.4%: a known limit of the
        # frozen v2 extraction (the fit's own pixel rejection deals with what is left). The test guards the repair, not perfection.
        self.assertGreaterEqual(nrep, 1); self.assertLess(abs(out[500] / f[500] - 1), 0.06)


if __name__ == '__main__':
    unittest.main()
