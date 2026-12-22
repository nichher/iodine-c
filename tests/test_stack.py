"""The C template stack equals the Python reference (iodc/template.py: correction_py), with and without left-out epochs."""
import unittest
import numpy as np
from common import need, HP
from iodc import harness as H, pipeline, template as T


class StackTest(unittest.TestCase):
    def test_against_python(self):
        need(HP + '/coadd/9407')
        t = H.template('9407'); O = H.observations('9407')[:9]; F = pipeline.Fitter(H.atlas(), t); R = [F(o) for o in O]; S = T.Stack(H.atlas(), t, R)
        for ex in ((), (3,), (0, 2, 4, 6)):
            a, ra = T.correction_py(H.atlas(), t, R, exclude=set(ex) or None); _, b, rb = S.solve(ex)
            d = np.abs(a - b)[t.ok]; print(f'\nstack, exclude {ex}: rms {ra:.6f} / {rb:.6f}; max |C - Python| {d.max():.1e} of a correction up to {np.abs(a).max():.3f}')
            self.assertLess(d.max(), 1e-9); self.assertAlmostEqual(ra, rb, places=9)


if __name__ == '__main__':
    unittest.main()
