"""A small invented star, made and analysed offline in under a minute: `iodine-c example`. Nothing here is a real observation.

Iodine and stellar lines are random line lists. 24 nights follow a planet of 60 m/s and 14.65 days; the starting template is wrong by 2%, as real
ones are. The files have the same format as those of a real star, so every command works on the folder."""
import json, os, shutil, time
import numpy as np
from . import core, data, inject, newtemplate

PLANET = dict(P=14.65, K=60.0); NIGHTS, ORDERS, PIECES, SEED = 24, 4, 25, 11
STAR = dict(name='Example star', aliases=['Example star'], ra=133.15, dec=28.33, pmra=0.0, pmdec=0.0, parallax=0.0, rv0=0.0, sptype='', source='invented for the example', invented=True)


def _lines(w, rng, per_A, depth, sigma):
    f = np.zeros_like(w); h = w[1] - w[0]; k = int(6 * sigma / h); n = int(per_A * (w[-1] - w[0]))
    for c, d in zip(rng.uniform(w[0], w[-1], n), rng.exponential(depth, n)): i = int((c - w[0]) / h); s = slice(max(i - k, 0), i + k); f[s] += d * np.exp(-.5 * ((w[s] - c) / sigma) ** 2)
    return np.exp(-f)


def make(nights=NIGHTS, orders=ORDERS, pieces=PIECES, seed=SEED):
    """Iodine reference, slightly wrong template, list of observations, true velocities."""
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation
    import astropy.units as u
    rng = np.random.default_rng(seed); npx, d = 80 * pieces + 300, .024; gap = d * npx + 8; aw = np.arange(5000., 5000. + gap * orders + 10, .0044); atlas = (aw, _lines(aw, rng, 12, .25, .012)); sw = np.arange(aw[0], aw[-1], .0024); star = _lines(sw, rng, 4, .5, .045)
    W = np.array([5005. + gap * o + d * np.arange(npx) for o in range(orders)]); T = dict(wave=[], flux=[], w0=[], w1=[], order=[], pix0=[])
    for o in range(orders):
        for c in range(pieces): p = 150 + 80 * c; w0 = W[o, p + 40]; i = np.searchsorted(sw, w0 - 1.35); s = slice(i, i + 1130); T['wave'].append(sw[s]); T['flux'].append(star[s]); T['w0'].append(w0); T['w1'].append(d); T['order'].append(o); T['pix0'].append(p)
    T = {k: np.array(v) for k, v in T.items()}; k = np.exp(-.5 * (np.arange(-20, 21) / 5.) ** 2); g = np.array([np.convolve(a, k, 'same') for a in rng.normal(0, 1, T['flux'].shape)]); T['flux'] = T['flux'] + .02 * g / g.std(); tem = data.Template(**T, bvc=0.0, voff=0.0)
    jd = 2455150.9 + np.sort(rng.choice(200, nights, replace=False)) + rng.uniform(-.08, .08, nights); keck = EarthLocation.from_geodetic(-155.4717 * u.deg, 19.8263 * u.deg, 4145 * u.m)
    bvc = SkyCoord(STAR['ra'] * u.deg, STAR['dec'] * u.deg).radial_velocity_correction('barycentric', obstime=Time(jd, format='jd', scale='utc'), location=keck).to(u.m / u.s).value; v = PLANET['K'] * np.sin(2 * np.pi * jd / PLANET['P']); m = core.Model(*atlas, ('hermite', 3)); O = []
    for n in range(nights):
        F = np.full((orders, npx), 1.0); z = (1 + v[n] / data.CL) / (1 + bvc[n] / data.CL); dv = data.CL * (z * z - 1) / (z * z + 1); P, tw, tf, at = [], [], [], []
        for o in range(orders):
            for s in range(10, npx - 90, 80): w0 = W[o, s + 40]; i = np.searchsorted(sw, (w0 - 1.35) / z); q = slice(i, i + 1130); P.append(np.r_[dv, 1, 1, w0, d, 0, 1, 0, 0, 1.7 + .05 * np.sin(n), .02 * np.cos(n), .01]); tw.append(sw[q]); tf.append(star[q]); at.append((o, s))
        y = core.ChunkSet(m, np.ones((len(P), 80)), None, np.array(tw), np.array(tf)).eval(np.array(P))[0] * inject.window_mean(atlas, P)[:, None]
        for k, (o, s) in enumerate(at): F[o, s:s + 80] = y[k] * np.mean(tf[k])
        N = F * 4e4; o = data.Obs.from_arrays(N + rng.normal(0, 1, N.shape) * np.sqrt(N), np.sqrt(N), W.copy(), jd[n], bvc[n]); o.night = time.strftime('%Y%m%d', time.gmtime((jd[n] - 2440587.5) * 86400)); O.append(o)
    return atlas, tem, O, v


def write(out):
    """The invented star as a star folder."""
    from . import stages
    os.makedirs(os.path.join(out, 'cache'), exist_ok=True); json.dump(STAR, open(os.path.join(out, 'star.json'), 'w')); S = stages.Star('Example star', out, os.path.join(out, 'cache'), os.path.join(out, 'star.json')); os.makedirs(S.path('nights'), exist_ok=True); atlas, tem, O, v = make()
    np.savez(os.path.join(S.cache, 'keck_i2_930317R0.003.npz'), wave=atlas[0], flux=atlas[1]); newtemplate.save(S.path('template.npz'), tem, note='invented'); json.dump(dict(star=STAR, nights={}, nights_public=0, template_nights={}, rejected={}), open(S.path('plan.json'), 'w'))
    for o in O:
        q = dict(koaid='INVENTED.' + o.night, exptime=0.0, snr=200.0, flags=[], jd=o.jd, bvc=o.bvc); np.savez_compressed(S.path('nights', o.night + '_0.npz'), flux=o.flux.astype(np.float32), err=o.err.astype(np.float32), wave=o.wave, jd=o.jd, bvc=o.bvc, ids=np.array([q['koaid']]), frames=json.dumps([q]), star='Example star', flat='')
    return S, v


def run(out):
    from . import report, stages
    t = time.time(); S, v = write(out); stages.do_combine(S); stages.do_planets(S); f = report.make(S); N = stages.read_csv(S.path('night.csv')); d = N['rv_ms'] - v; d -= d.mean(); shutil.rmtree(S.path('fits'), ignore_errors=True)
    print(f"put in: period {PLANET['P']} d, amplitude {PLANET['K']} m/s. Night velocities (barycentric: the Earth's motion of up to {np.ptp([json.loads(str(np.load(S.path('nights', f))['frames']))[0]['bvc'] for f in os.listdir(S.path('nights'))]) / 1000:.0f} km/s is removed) are right to {np.std(d):.1f} m/s (typical error given: {np.median(N['err_ms']):.1f}).\nreport: {f}   ({time.time() - t:.0f} s)"); return S, d
