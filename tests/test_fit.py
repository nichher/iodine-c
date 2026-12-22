"""Gate 1b: fitted chi2 no worse than the fixed pyodine's, chunk by chunk, from the same start, bounds and weights.
chi2 of both solutions is computed with the same (compat) model. Needs work/ref/*.pkl (scripts/dump_pyodine.py)."""
import glob, os, pickle, unittest
import numpy as np
from common import ROOT, HP, need, PYODINE
from iodc import core, data

MAP = {'velocity': 0, 'tem_depth': 1, 'iod_depth': 2, 'wave_intercept': 3, 'wave_slope': 4, 'cont_intercept': 6, 'cont_slope': 7}
TOL = 1e-6      # relative, on chi2: convergence round-off only


def compare(path, verbose=True):
    from hiresrv.utilities_hires.pyodine_parameters import _multigauss_setup_dict as MG
    D = pickle.load(open(path, 'rb')); star = os.path.basename(path)[:-4]
    aw, af = data.load_atlas(HP + '/atlas/keck_i2_nso1993_003.h5')
    ch = data.Chunks(data.Obs(D['file']), data.Template(f'{HP}/templates/{star}_template.h5'))
    out = []
    for kind in ('gauss', 'multi'):
        rec = [r for r in D['rec'] if (len(r['names']) > 10) == (kind == 'multi') and np.isfinite(r['p'][0])]
        spec = ('gauss',) if kind == 'gauss' else ('multigauss', MG['positions'], MG['sigmas'])
        nl = 1 if kind == 'gauss' else 10
        names = rec[0]['names']; lsf = [n for n in names if n.startswith('lsf_')]
        col = [MAP.get(n, 9 + lsf.index(n) if n in lsf else None) for n in names]
        I = np.array([r['i'] for r in rec]); w = np.array([r['w'] for r in rec])
        def full(k, fill=0.):
            a = np.full((len(rec), 9 + nl), fill); a[:, col] = np.array([r[k] for r in rec], float); return a
        p0, pf, lo, hi = full('p0'), full('p'), full('lo', -np.inf), full('hi', np.inf)
        cmp_ = core.Model(aw, af, spec, compat=True).chunks(ch.flux[I], np.sqrt(w), ch.tem.wave[I], ch.tem.flux[I])
        def chi(p): return (((cmp_.eval(p)[0] - ch.flux[I]) ** 2) * w).sum(1)
        ref = np.array([r['chi2'] for r in rec]); np.testing.assert_allclose(chi(pf), ref, rtol=1e-6)
        vary = np.zeros(9 + nl, bool); vary[col] = True
        # fit with the differentiable (frozen-window) model, convert exactly to pyodine's convention, and take chi2 there
        ms = core.Model(aw, af, spec, hold=0); cs = ms.chunks(ch.flux[I], np.sqrt(w), ch.tem.wave[I], ch.tem.flux[I])
        r = cs.fit_best(core.mg_starts(p0, lo, hi, 16), vary, lo, hi, top=3); r['p'] = ms.to_compat(r['p'], cs.window); c = chi(r['p'])
        cons = np.nanmax(abs(c / r['chi2'] - 1))   # the two conventions differ only by truncation at the chunk ends; printed, not a gate
        # for the report only: is pyodine's own solution a sensible one? (limits fixed before looking at the C results of other stars)
        phys = (abs(pf[:, 0] - p0[:, 0]) < 5000) & (abs(pf[:, 1] - 1) < .7) & (abs(pf[:, 2] - 1) < .7) & (abs(pf[:, 3] - p0[:, 3]) < .05) & (abs(pf[:, 4] / p0[:, 4] - 1) < .02)
        out.append(dict(phys=phys, star=star, kind=kind, n=len(rec), ratio=c / ref, p=r['p'], pref=pf, I=I, status=r['status'], neval=r['neval']))
        if verbose:
            q = c / ref - 1
            print(f'{star} {kind}: {len(rec)} fits; chi2 lower by >1e-6 in {(q < -TOL).sum()}, equal {(abs(q) <= TOL).sum()}, higher {(q > TOL).sum()}'
                  f' (worst {q.max():+.1e}); median chi2 change {np.median(q):+.1e}; median evals {np.median(r["neval"]):.0f}\n    pyodine solution physical in {phys.sum()}; C worse there: {(phys & (q > TOL)).sum()} (worst {q[phys].max():+.1e}); convention check {cons:.0e}')
    return out


class FitTest(unittest.TestCase):
    def test_chi2(self):
        need(PYODINE, HP + '/reference')
        files = sorted(glob.glob(HP + '/reference/*.pkl')); self.assertTrue(files); print()
        for f in files:
            for d in compare(f):
                with self.subTest(star=d['star'], kind=d['kind']):
                    self.assertEqual(int((d['ratio'] > 1 + TOL).sum()), 0)


if __name__ == '__main__':
    unittest.main()
