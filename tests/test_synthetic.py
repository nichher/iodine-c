"""End to end on invented data, nothing to download: line lists for iodine and star, 10 nights with known velocities, a template that is
wrong by 2%; the pipeline must recover the velocities, and the joint template solve must reduce the error."""
import unittest
import numpy as np
import common  # noqa: F401
from iodc import combine, core, data, inject, pipeline, template
CL = data.CL


def lines(w, rng, per_A, depth, sigma):
    f = np.zeros_like(w); h = w[1] - w[0]; k = int(6 * sigma / h)
    for c, d in zip(rng.uniform(w[0], w[-1], int(per_A * (w[-1] - w[0]))), rng.exponential(depth, int(per_A * (w[-1] - w[0])))):
        i = int((c - w[0]) / h); s = slice(max(i - k, 0), i + k); f[s] += d * np.exp(-.5 * ((w[s] - c) / sigma) ** 2)
    return np.exp(-f)


def fake(nights=10, orders=2, nchunk=20, seed=4):
    """Atlas, true template, observations and injected velocities."""
    rng = np.random.default_rng(seed); aw = np.arange(5000., 5000. + 55 * orders + 10, .0044); atlas = (aw, lines(aw, rng, 12, .25, .012))
    npx, d = 1900, .024; sw = np.arange(aw[0], aw[-1], .0024); star = lines(sw, rng, 3, .5, .045); T = dict(wave=[], flux=[], w0=[], w1=[], order=[], pix0=[])
    W = np.array([5005. + 55 * o + d * np.arange(npx) for o in range(orders)])
    for o in range(orders):
        for c in range(nchunk):
            p = 150 + 80 * c; w0 = W[o, p + 40]; i = np.searchsorted(sw, w0 - 1.35); s = slice(i, i + 1130)
            T['wave'].append(sw[s]); T['flux'].append(star[s]); T['w0'].append(w0); T['w1'].append(d); T['order'].append(o); T['pix0'].append(p)
    tem = data.Template(**{k: np.array(v) for k, v in T.items()}, bvc=0.0, voff=0.0); v = rng.uniform(-80, 80, nights); bvc = np.linspace(-9e3, 9e3, nights)
    m = core.Model(*atlas, ('hermite', 3)); O = []; x = np.arange(80) - 40.
    for n in range(nights):
        F = np.full((orders, npx), 1.0); D = np.sqrt((1 + (v[n] - bvc[n]) / CL) / (1 - (v[n] - bvc[n]) / CL)); P, tw, tf, at = [], [], [], []
        for o in range(orders):
            for s in range(10, npx - 90, 80):
                w0 = W[o, s + 40]; i = np.searchsorted(sw, (w0 - 1.35) / D); q = slice(i, i + 1130)
                P.append(np.r_[v[n] - bvc[n], 1, 1, w0, d, 0, 1, 0, 0, 1.7 + .05 * np.sin(n), .02 * np.cos(n), .01]); tw.append(sw[q]); tf.append(star[q]); at.append((o, s))
        M = core.ChunkSet(m, np.ones((len(P), 80)), None, np.array(tw), np.array(tf)); y = M.eval(np.array(P))[0] * inject.window_mean(atlas, P)[:, None]
        for k, (o, s) in enumerate(at): F[o, s:s + 80] = y[k] * np.mean(tf[k])
        N = F * 1e5; O.append(data.Obs.from_arrays(N + rng.normal(0, 1, N.shape) * np.sqrt(N), np.sqrt(N), W.copy(), 2455000. + n, bvc[n]))
    return atlas, tem, O, v


class Synthetic(unittest.TestCase):
    def test_recovers_velocities_and_repairs_template(self):
        atlas, true, O, v = fake(); rng = np.random.default_rng(8); g = rng.normal(0, 1, true.flux.shape); k = np.exp(-.5 * (np.arange(-20, 21) / 5.) ** 2)
        g = np.array([np.convolve(a, k, 'same') for a in g]); wrong = true.copy(flux=true.flux + .02 * g / g.std())
        def run(t):
            F = pipeline.Fitter(atlas, t); return [F(o) for o in O]
        def err(R):
            rv = combine.chunk_series(np.array([r['vel'] - r['dv'] for r in R]), None)[0]; a, b = rv - rv.mean(), v - v.mean(); return np.std(a - b), a @ b / (b @ b)
        e0, s0 = err(run(true)); R = run(wrong); e1, s1 = err(R); e2, s2 = err(run(template.Stack(atlas, wrong, R).solve()[0]))
        print(f'\nsynthetic: error rms {e0:.2f} m/s (true template, slope {s0:.3f}), {e1:.2f} (2% wrong, {s1:.3f}), {e2:.2f} (after one joint solve, {s2:.3f})')
        self.assertLess(e0, 8); self.assertLess(abs(s0 - 1), .1); self.assertLess(e2, e1)


if __name__ == '__main__':
    unittest.main()
