"""Gate 1a: model equals the fixed pyodine to <= 1e-9 (relative) on >= 500 random parameter sets per LSF model;
analytic derivatives equal finite differences."""
import unittest
import numpy as np
from common import load, need, PYODINE, HP
from iodc import core

NSET = 600


class AgainstPyodine(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        need(PYODINE, HP + '/coadd/75732')
        cls.py, cls.Pars, cls.obs, cls.tem, cls.iod, cls.chunks = load()
        cls.msetup = cls.Pars.model_runs[1]['lsf_setup_dict']

    def sets(self, lsf, seed):
        rng = np.random.default_rng(seed)
        M = self.py.models
        lm = M.lsf.SingleGaussian if lsf == 'gauss' else M.lsf.MultiGaussian
        M.lsf.MultiGaussian.adapt_LSF(self.msetup)
        model = M.spectrum.SimpleModel(lm, M.wave.LinearWaveModel, M.cont.LinearContinuumModel, self.iod,
                                       stellar_template=self.tem, osample_factor=4, conv_width=10.)
        P, F, tw, tf, ref = [], [], [], [], []
        dv = self.tem.bary_vel_corr - self.obs.bary_vel_corr
        for i in rng.integers(0, len(self.chunks), NSET):
            ch = self.chunks[i]; g = model.guess_params(ch)
            g['velocity'] = dv + rng.normal(0, 500)
            g['tem_depth'], g['iod_depth'] = rng.uniform(0.6, 1.4, 2)
            g['wave_intercept'] += rng.normal(0, 0.01); g['wave_slope'] *= 1 + rng.normal(0, 2e-3)
            g['cont_slope'] += rng.normal(0, 1e-3) * g['cont_intercept']
            names = ['lsf_' + n for n in lm.param_names]
            if lsf == 'gauss':
                g['lsf_fwhm'] = rng.uniform(1.6, 7)
            else:
                for n in names: g[n] = g[n] * rng.uniform(0.2, 1.8) - rng.uniform(0, 0.25)
            ref.append(model.eval(ch, g, require='full', chunk_ind=int(i)))
            P.append([g['velocity'], g['tem_depth'], g['iod_depth'], g['wave_intercept'], g['wave_slope'], 0,
                      g['cont_intercept'], g['cont_slope'], 0] + [g[n] for n in names])
            F.append(ch.flux); t = self.tem[int(i)]; tw.append(t.wave); tf.append(t.flux)
        spec = ('gauss',) if lsf == 'gauss' else ('multigauss', self.msetup['positions'], self.msetup['sigmas'])
        return np.array(P), np.array(F), np.array(tw), np.array(tf), np.array(ref), spec

    def run_kind(self, lsf, seed):
        P, F, tw, tf, ref, spec = self.sets(lsf, seed)
        m = core.Model(self.iod.wave, self.iod.flux, spec, compat=True)
        out, st = m.chunks(F, None, tw, tf).eval(P)
        self.assertTrue((st == 0).all())
        rel = np.abs(out / ref - 1).max()
        print(f'\n{lsf}: {len(P)} sets, max relative difference {rel:.2e}')
        self.assertLessEqual(rel, 1e-9)
        # derivatives, smooth mode
        m = core.Model(self.iod.wave, self.iod.flux, spec)
        cs = m.chunks(F[:60], None, tw[:60], tf[:60]); _, J, st = cs.eval(P[:60], jac=True)
        worst = 0
        h = np.array([2., 1e-5, 1e-5, 1e-5, 1e-7, 1e-9, 1, 1e-2, 1e-3] + [1e-6] * m.cfg.nlsf)
        for j in range(m.np):
            a, b = P[:60].copy(), P[:60].copy(); a[:, j] += h[j]; b[:, j] -= h[j]
            num = (cs.eval(a)[0] - cs.eval(b)[0]) / (2 * h[j])
            e = np.sqrt(((num - J[:, :, j]) ** 2).sum(1) / np.maximum((J[:, :, j] ** 2).sum(1), 1e-300))
            worst = max(worst, np.median(e)); self.assertLess(np.median(e), 1e-4, core.COMMON[j] if j < 9 else f'lsf{j-9}')
        print(f'{lsf}: worst median derivative error {worst:.1e}')

    def test_gauss(self): self.run_kind('gauss', 1)
    def test_multigauss(self): self.run_kind('multi', 2)


class Lsf(unittest.TestCase):
    def test_hermite_and_table_derivatives(self):
        m = core.Model(np.arange(5000, 5001, .004), np.ones(250), ('hermite', 4)); p = np.array([1.8, .05, -.02, .01])
        L, dL = m.lsf_eval(p, deriv=True); self.assertAlmostEqual(L.sum(), 1); self.assertLess(abs((L * m.x).sum()), 5e-3)
        for j in range(4):
            a, b = p.copy(), p.copy(); a[j] += 1e-6; b[j] -= 1e-6
            np.testing.assert_allclose((m.lsf_eval(a) - m.lsf_eval(b)) / 2e-6, dL[j], atol=1e-7)


if __name__ == '__main__':
    unittest.main()
