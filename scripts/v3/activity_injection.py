"""Are the chromatic index and the line width measured on the right scale? Known changes are multiplied into real spectra (model with / model without),
the full method is run again, and the recovered change is compared with the one put in.
Usage: activity_injection.py "STAR" OUTDIR CACHE   (a star folder made by iodine-c)"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from scipy.ndimage import gaussian_filter1d
from iodc import activity as AC, core, data, fit, nights, pipeline, stages
S = stages.Star(sys.argv[1], sys.argv[2], sys.argv[3], quiet=True); A = stages.atlas(S.cache); O, R0, tem, T, prof = stages.do_fit(S); base = fit.velocities(R0, O, tem, S.info); rng = np.random.default_rng(5); m = core.Model(*A, pipeline.DEFAULT['lsf'])
crx0 = AC.chromatic(base['V'], tem.w0)[0]; dlw0 = AC.combine_width(R0)[0]; F = pipeline.Fitter(A, T, nthreads=1); fits = [F(o) for o in O]
x = np.log(tem.w0 / np.median(tem.w0)); d2 = np.gradient(np.gradient(gaussian_filter1d(T.flux, 5, axis=1, mode='nearest'), axis=1), axis=1) / np.median(np.diff(T.wave, axis=1), 1)[:, None] ** 2 * T.wave ** 2
def modified(o, r, beta, width):
    ch = data.Chunks(o, T); g = np.flatnonzero(np.isfinite(r['p'][:, 0])); p = r['p'][g].copy(); a = core.ChunkSet(m, ch.flux[g], None, T.wave[g], T.flux[g]); a._freeze(p); M = a.eval(p)[0]; b = core.ChunkSet(m, ch.flux[g], None, T.wave[g], T.flux[g] + width / data.CL ** 2 * d2[g]); b.set_window(a.window); p[:, 0] += beta * x[g]; N = b.eval(p)[0]; f = o.flux.copy()
    for k, c in enumerate(g):
        q = N[k] / M[k]
        if np.isfinite(q).all() and (abs(q - 1) < .5).all(): f[ch.order[c], ch.idx[c]] *= q
    n = data.Obs.from_arrays(f, o.err.copy(), o.wave.copy(), o.jd, o.bvc); n.night, n.date = o.night, o.date; return n
def slope(u, y): u = u - u.mean(); y = y - y.mean(); s = u @ y / (u @ u); r = y - s * u; return s, np.sqrt(r @ r / (len(u) - 2) / (u @ u)), np.std(r)
for name, amp in (('chromatic index', 100.0), ('line width', 20000.0)):
    v = amp * rng.uniform(-1, 1, len(O)); X = [modified(o, r, *((q, 0) if name[0] == 'c' else (0, q))) for o, r, q in zip(O, fits, v)]; R, _ = fit.chain(X, tem, A, log=lambda t: None); w = fit.velocities(R, X, tem, S.info)
    rec = (AC.chromatic(w['V'], tem.w0)[0] - crx0) if name[0] == 'c' else (AC.combine_width(R)[0] - dlw0); s = slope(v, rec); unit = 'm/s per ln(wavelength)' if name[0] == 'c' else 'm^2/s^2'; dv = w['rv'] - base['rv']; k = slope(v, dv)
    print(f"{S.info['name']} {name}: {len(O)} nights, put in +-{amp:g} {unit}; recovered / put in = {s[0]:.3f} +- {s[1]:.3f}, scatter of the recovery {s[2]:.3g}; night-to-night scatter without injection {np.std(crx0 if name[0] == 'c' else dlw0):.3g}; false velocity caused {k[0] * amp:+.2f} +- {k[1] * amp:.2f} m/s for the full amount", flush=True)
