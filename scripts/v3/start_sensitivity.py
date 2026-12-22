"""How much does a velocity move when the starting wavelength scale is wrong by what the star itself can cause (identify_checks.py)?
The first 12 nights of a star are fitted twice, with the scale as found and with it shifted; the same template is used.
Usage: start_sensitivity.py STARNAME OUTDIR CACHE"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from iodc import combine, data, pipeline, stages, newtemplate
S = stages.Star(sys.argv[1], sys.argv[2], sys.argv[3], quiet=True); A = stages.atlas(S.cache); T = newtemplate.load(S.path('template.npz'))[0]; O = stages.observations(S)[:12]; F = pipeline.Fitter(A, T, nthreads=1); rng = np.random.default_rng(0)
fits = [F(o) for o in O]; base = [r['vel'] for r in fits]
for o, r in zip(O, fits): o.dv0 = r['dv']
night = lambda V: combine.chunk_series(np.array(V), None)[0]
rv0 = night([b - o.dv0 for o, b in zip(O, base)]); print(f'{S.info["name"]}: {len(O)} nights; change of the night velocity after the usual weighting of the pieces, common offset removed (m/s)')
for name, sh in (('all orders +0.06 px', lambda: np.full(16, .06)), ('all orders -0.06 px', lambda: np.full(16, -.06)), ('every order by its own, sd 0.10 px', lambda: rng.normal(0, .10, 16)), ('all orders +0.2 px', lambda: np.full(16, .2))):
    V = []; far = []
    for o, b in zip(O, base):
        w = o.wave + sh()[:, None] * np.gradient(o.wave, axis=1); n = data.Obs.from_arrays(o.flux.copy(), o.err.copy(), w, o.jd, o.bvc); n.night, n.date = o.night, o.date; x = F(n)['vel']; V.append(x - o.dv0); d = x - b; d = d[np.isfinite(d)]; far.append(np.mean(np.abs(d) > 5))
    D = night(V) - rv0; D -= np.median(D); print(f'  {name}: scatter {np.std(D):.3f}, largest {np.abs(D).max():.3f}; ' + ' '.join(f'{x:+.3f}' for x in D) + f'   pieces that move by more than 5 m/s: {100 * np.mean(far):.1f}%')
