"""Signs of stellar activity from the same exposures: starspots and faculae change line shapes, line depths and colours; a planet does not.

  chromatic index   slope of velocity against ln(wavelength), m/s per unit of ln(wavelength) (Zechmeister et al. 2018, SERVAL)
  dLW               differential line width, m^2/s^2 (same paper), fitted together with the instrument profile, which is free in every piece
  H-alpha           flux in 1.6 A at 6562.808 A over two side bands (Gomes da Silva et al. 2011; bands of Butler et al. 2017)
  S index           Ca II H & K emission on the Mount Wilson scale (Duncan et al. 1991; Wright et al. 2004)
Na I D (5890, 5896 A) lies inside the iodine region, so it is not measured. What is reliable is written in docs/activity.md."""
import json, os
import numpy as np
CL = 299792458.0
HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------- from the velocity fit
def line_width(r, tem, atlas, opt=None):
    """Change of the stellar line width of every piece against the template: the fit residuals are projected on the change of the model
    when the template lines are broadened, after removing everything the free parameters (velocity, depths, wavelengths, continuum,
    instrument profile) can imitate. Returns dict(dlw, dlw_err) in m^2/s^2."""
    from . import core, pipeline
    o = {**pipeline.DEFAULT, **(opt or {})}; n = len(tem.w0); out = dict(dlw=np.full(n, np.nan), dlw_err=np.full(n, np.nan)); g = np.flatnonzero(np.isfinite(r['p']).all(1) & (r['sw'] > 0).any(1))
    if not len(g): return out
    from scipy.ndimage import gaussian_filter1d
    step = np.median(np.diff(tem.wave[g], axis=1), 1)[:, None]; T = gaussian_filter1d(tem.flux[g], 5, axis=1, mode='nearest'); d2 = np.gradient(np.gradient(T, axis=1), axis=1) / step ** 2 * tem.wave[g] ** 2
    m = core.Model(*atlas, tuple(o['lsf']), osample=o['osample']); a = core.ChunkSet(m, r['flux'][g].astype(float), None, tem.wave[g], tem.flux[g]); p = r['p'][g].copy(); a._freeze(p)
    M, J, _ = a.eval(p, jac=True); eps = 1e-10; b = core.ChunkSet(m, r['flux'][g].astype(float), None, tem.wave[g], tem.flux[g] + eps * d2); b.set_window(a.window); G = (b.eval(p)[0] - M) / eps
    use = [k for k in range(p.shape[1]) if k not in (core.W2, core.C2)]; w = np.nan_to_num(r['sw'][g].astype(float)); res = r['flux'][g] - r['model'][g]
    for i, c in enumerate(g):
        A = J[i][:, use] * w[i][:, None]; A = A / (np.linalg.norm(A, axis=0) + 1e-300); q, _ = np.linalg.qr(A)
        if not np.isfinite(q).all() or not np.isfinite(G[i]).all(): continue
        h = G[i] * w[i]; h = h - q @ (q.T @ h); y = res[i] * w[i]; y = y - q @ (q.T @ y); s = h @ h
        if s <= 0: continue
        k = (h @ y) / s; dof = max((w[i] > 0).sum() - len(use) - 1, 1); e = np.sqrt(((y - k * h) ** 2).sum() / dof / s); out['dlw'][c], out['dlw_err'][c] = k * CL ** 2, e * CL ** 2
    return out


def chromatic(V, lam, rounds=8):
    """Slope of the velocities of the pieces against ln(wavelength), one per night (median removed), with errors from resampled pieces.
    The slopes, the night velocities and the offsets and weights of the pieces are found together: weights made without the slopes would
    take a real colour change for noise and lose a third of it (scripts/v3/activity_injection.py)."""
    from .combine import chunk_series
    ok = np.isfinite(V).sum(1) >= 60; S = np.full(len(V), np.nan); E = S.copy()
    if ok.sum() < 3: return S, E
    x = np.log(lam / np.median(lam)); V = V[ok]; B = np.zeros(len(V)); rng = np.random.default_rng(0)
    def slope(v, w): w = np.where(np.isfinite(v), w, 0); v = np.nan_to_num(v); t = w.sum(); xm, vm = w @ x / t, w @ v / t; return (w * (x - xm)) @ (v - vm) / (w @ (x - xm) ** 2)
    for _ in range(rounds):
        U = V - B[:, None] * x; _, _, off, _, W = chunk_series(U, None); off = np.nan_to_num(off); W = np.where(np.isfinite(U), W, 0); d = np.array([slope(u - off, w) for u, w in zip(U, W)]); d -= d.mean(); B += d
        if np.abs(d).max() < 0.05: break
    e = [np.std([slope(u - off, w * rng.poisson(1.0, len(w))) for _ in range(100)]) for u, w in zip(V - B[:, None] * x, W)]; S[ok], E[ok] = B - np.median(B), e; return S, E


def combine_width(R):
    """dLW per night: every piece's own median over the nights is removed, then a robust weighted mean."""
    D = np.array([r['dlw'] for r in R]); E = np.array([r['dlw_err'] for r in R])
    with np.errstate(all='ignore'):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore'); D = D - np.nanmedian(D, 0); s = np.maximum(1.4826 * np.nanmedian(np.abs(D), 0), np.nanmedian(E, 0))
        W = 1 / (s ** 2 * (1 + (np.abs(D) / s / 3) ** 4)); W[~np.isfinite(D) | ~np.isfinite(W)] = 0; D = np.nan_to_num(D); m = (W * D).sum(1) / W.sum(1); return m, np.sqrt((W ** 2 * (D - m[:, None]) ** 2).sum(1)) / W.sum(1)


# ---------------------------------------------------------------- from the blue and red detectors
HA, HA_HALF, HA_SIDE = 6562.808, 0.8, ((6545.495, 6556.245), (6575.935, 6584.685))      # Butler et al. (2017)
CAK, CAH = 3933.664, 3968.470; TRIANGLE = 1.09; BAND_V, BAND_R = (3891.0, 3911.0), (3991.0, 4011.0)


def _band(w, f, e, lo, hi, tri=None):
    """Mean flux and error between lo and hi (A) with fractional edge pixels; tri = centre of a triangular band of FWHM TRIANGLE."""
    d = np.gradient(w); u = np.clip(np.minimum(w + d / 2, hi) - np.maximum(w - d / 2, lo), 0, None)
    if tri is not None: u = u * np.clip(1 - np.abs(w - tri) / TRIANGLE, 0, None)
    ok = np.isfinite(f) & np.isfinite(e); full = u.sum(); u = np.where(ok, u, 0)
    if full <= 0 or u.sum() < 0.95 * full: return np.nan, np.nan
    return float(u @ np.nan_to_num(f) / u.sum()), float(np.sqrt(u ** 2 @ np.nan_to_num(e) ** 2) / u.sum())


def _recentre(w, f, lam, half=6.0, step=0.005, line=None):
    """Shift (A) that centres a symmetric deep line: the lag at which the line and its mirror image agree best."""
    x = np.arange(-half, half + step, step); y = np.interp(lam + x, w, np.nan_to_num(f)); lags = np.arange(-60, 61); c = [np.sum((y[100 + k:len(y) - 100 + k] - y[::-1][100 - k:len(y) - 100 - k]) ** 2) for k in lags]; return float(lags[int(np.argmin(c))] * step)


def indices(flux, err, wave, order, v, saturated=None):
    """H-alpha index, and the four Ca II bands, of one exposure. wave [order, n/16] or [order, n] in the observer's frame; v: velocity of the star against the observer (m/s)."""
    n = flux.shape[1]; k = {int(m): i for i, m in enumerate(order)}; D = np.sqrt((1 + v / CL) / (1 - v / CL)); out = {}
    def get(m):
        from scipy.interpolate import CubicSpline
        w = wave[k[m]]; w = w if len(w) == n else CubicSpline(np.arange(0, n, 16), w)(np.arange(n))      # stored at every 16th pixel
        return w / D, flux[k[m]].astype(float), err[k[m]].astype(float)
    w, f, e = get(54); w = w - _recentre(w, f, HA, 3.0); a, ea = _band(w, f, e, HA - HA_HALF, HA + HA_HALF); s = [_band(w, f, e, *b) for b in HA_SIDE]; L = [b - a_ for a_, b in HA_SIDE]
    den = s[0][0] * L[0] + s[1][0] * L[1]; out['halpha'] = a * 2 * HA_HALF / den; out['halpha_err'] = out['halpha'] * np.hypot(ea / a, np.hypot(s[0][1] * L[0], s[1][1] * L[1]) / den)
    if saturated is not None and saturated[k[54]] > 0: out['halpha_saturated'] = float(saturated[k[54]])
    w, f, e = get(91); d = _recentre(w, f, CAK, 1.0); w = w - d; out['K'], out['K_err'] = _band(w, f, e, CAK - 1.09, CAK + 1.09, CAK); out['V'], out['V_err'] = _band(w, f, e, *BAND_V)
    w, f, e = get(90); d2 = _recentre(w, f, CAH, 1.2); w = w - d2; out['H'], out['H_err'] = _band(w, f, e, CAH - 1.09, CAH + 1.09, CAH); w, f, e = get(89); out['R'], out['R_err'] = _band(w - d, f, e, *BAND_R)
    return out


# ---------------------------------------------------------------- per night
def s_index(q, a=None):
    """S on the Mount Wilson scale from the bands of `indices`: S = a (H / Rh + K / Rk), where Rh and Rk are the continuum at the two lines,
    interpolated (in the logarithm) between the side bands V and R. The usual (H + K) / (R + V) moves when blue light is lost at the slit;
    this form does not (docs/activity.md). a: iodc/ref/s_index.json, one constant fitted to published values (scripts/v3/s_calibration.py)."""
    a = a or json.load(open(os.path.join(HERE, 'ref', 's_index.json')))['a']; lr, lv = np.log(q['R']), np.log(q['V']); x = lambda lam: (lam - 3901.0) / 100.0
    h, k = q['H'] / np.exp(x(CAH) * lr + (1 - x(CAH)) * lv), q['K'] / np.exp(x(CAK) * lr + (1 - x(CAK)) * lv); s = a * (h + k)
    c = np.hypot(q['R_err'] / q['R'], q['V_err'] / q['V']); return s, a * np.sqrt((h * q['H_err'] / q['H']) ** 2 + (k * q['K_err'] / q['K']) ** 2 + ((h + k) * c * 0.7) ** 2)


def nightly(O, R, v, tem, star):
    """Columns of activity.csv, one value and error per night. Exposures of a night are averaged; the error is the larger of the
    photon error and the scatter between the exposures."""
    n = len(O); out = {}; crx, ce = chromatic(np.where(v['ok'][:, None], v['V'], np.nan), tem.w0); out['crx_ms'], out['crx_err_ms'] = crx, ce; out['dlw_m2s2'], out['dlw_err_m2s2'] = combine_width(R)
    X = {k: np.full((n, 2), np.nan) for k in ('halpha', 's_index')}; mean = lambda a, e: (np.nan, np.nan) if not np.isfinite(a).any() else (np.nanmean(a), max(np.sqrt(np.nansum(e ** 2)), np.nanstd(a, ddof=1) * np.sqrt(np.isfinite(a).sum()) if np.isfinite(a).sum() > 1 else 0) / np.isfinite(a).sum())
    from .fit import moved
    far = moved(R, O, tem)      # a close binary: the lines are looked for where they are
    for i, o in enumerate(O):
        z = o.meta
        if 'act_flux' not in z.files: continue
        q = [indices(f, e, w, z['act_order'], star['rv0'] - b + far[i], s) for f, e, w, b, s in zip(*(z[a][o.index] for a in ('act_flux', 'act_err', 'act_wave', 'act_bvc', 'act_saturated')))]
        q = [x for x in q if x['R'] > 0.25 * max(y['R'] for y in q)]      # an exposure cut short or through cloud has no usable blue light
        a = np.array([[x['halpha'], x['halpha_err']] if x.get('halpha_saturated', 0) < 0.002 else [np.nan, np.nan] for x in q]); X['halpha'][i] = mean(a[:, 0], a[:, 1]); s = np.array([s_index(x) for x in q]); X['s_index'][i] = mean(s[:, 0], s[:, 1])
    for k, a in X.items(): out[k], out[k + '_err'] = a.T
    return out


NAMES = dict(crx_ms='chromatic index', dlw_m2s2='line width', halpha='H-alpha index', s_index='S index (Ca II)')


def table(A):
    """{name: (values, errors)} from the columns of activity.csv."""
    e = dict(crx_ms='crx_err_ms', dlw_m2s2='dlw_err_m2s2', halpha='halpha_err', s_index='s_index_err'); return {NAMES[k]: (np.asarray(A[k], float), np.asarray(A[e[k]], float)) for k in e if k in A and np.isfinite(np.asarray(A[k], float)).sum() > 2}
