"""Four tests proposed by the design review to stand BESIDE the strict gate 1b (tests/test_fit.py), which stays as written and fails."""
import glob, os, unittest
import numpy as np, pickle
from common import ROOT, HP, need, PYODINE
from iodc import combine, data, harness as H, pipeline
import test_fit


class Extra(unittest.TestCase):
    @classmethod
    def setUpClass(cls): need(PYODINE, HP + '/reference')

    def test_a_recovery(self):
        S = pickle.load(open(HP + '/reference/synth_9407.p', 'rb')); v = np.random.default_rng(11).uniform(-200, 200, len(S)); t = H.template('9407')
        O = [data.Obs.from_arrays(**s) for s in S]; F = pipeline.Fitter(H.atlas(), t); G = pipeline.Fitter(H.atlas(), t, weights='photon'); R = [F(o) for o in O]
        lim = []
        for o in O[:4]:                                  # photon limit: formal errors of a photon-weighted fit, not rescaled by chi2
            r = G(o); e = r['verr'] / np.sqrt(r['chi2'] / (r['nused'] - 17)); e = e[np.isfinite(e) & (e > 0)]; lim.append(np.sum(e ** -2.) ** -.5)
        rv = combine.chunk_series(np.array([r['vel'] - r['dv'] for r in R]), None)[0]; a, b = rv - rv.mean(), v - v.mean(); sl = a @ b / (b @ b); sc = np.std(a - b); lim = np.median(lim)
        print(f'\n(a) recovery: slope {sl:.4f}, night scatter {sc:.2f} m/s = {sc / lim:.2f} x photon limit {lim:.2f}')
        self.assertLess(abs(sl - 1), .01); self.assertLessEqual(sc, 1.3 * lim)

    def test_b_distribution(self):
        q, ph = [], []
        for f in sorted(glob.glob(HP + '/reference/*.pkl')):
            for d in test_fit.compare(f, verbose=False): q.append(d['ratio']); ph.append(d['phys'])
        q, ph = np.concatenate(q), np.concatenate(ph); print(f'\n(b) median chi2 ratio {np.median(q):.4f}; physical chunks worse by >1%: {100 * np.mean(q[ph] > 1.01):.2f}%; worst {100 * (q[ph].max() - 1):.1f}%')
        self.assertLessEqual(np.median(q), 1); self.assertLessEqual(np.mean(q[ph] > 1.01), .01); self.assertLessEqual(q[ph].max(), 1.05)

    def test_c_night_velocities(self):
        import h5py
        for st in ('185144', '9407', '10700'):
            O = H.observations(st); F = pipeline.Fitter(H.atlas(), H.template(st)); R = [F(o) for o in O]; dv = np.array([r['dv'] for r in R]); P = []
            for o in O:
                with h5py.File(f"{HP}/pyodine_fits/{st}/{os.path.basename(o.path)[:-5]}_run1.h5") as h: P.append(h['params/velocity'][()])
            a, e = combine.chunk_series(np.array([r['vel'] for r in R]) - dv[:, None], None)[:2]; b, eb = combine.chunk_series(np.array(P) - dv[:, None], None)[:2]; d = a - b; d -= np.median(d)
            print(f'\n(c) {st}: C - pyodine night velocities rms {d.std():.2f} m/s, max {abs(d).max():.1f}; formal error {np.median(e):.2f} (C), {np.median(eb):.2f} (pyodine)')
            with self.subTest(star=st): self.assertLess(d.std(), np.median(e))

    def test_d_reproducibility(self):
        O = H.observations('9407'); F = pipeline.Fitter(H.atlas(), H.template('9407')); R = [F(o) for o in O]; f0 = [o.flux.copy() for o in O]
        try:
            for o in O: o.flux = o.flux * (1 + 1e-12)
            Q = [F(o) for o in O]
        finally:
            for o, f in zip(O, f0): o.flux = f
        c = lambda X: combine.chunk_series(np.array([r['vel'] - r['dv'] for r in X]), None)[0]
        d = c(Q) - c(R); print(f'\n(d) flux x (1+1e-12): night velocities move by at most {abs(d).max():.3f} m/s'); self.assertLess(abs(d).max(), .1)


if __name__ == '__main__':
    unittest.main()
