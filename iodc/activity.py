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


def chromatic(V, off, W, lam):
    """Slope of the velocities of the pieces against ln(wavelength), one per night, with errors from random halves of the orders' pieces."""
    x = np.log(lam); S = np.full(len(V), np.nan); E = S.copy(); rng = np.random.default_rng(0)
    def slope(v, w):
        w = np.where(np.isfinite(v), w, 0); v = np.nan_to_num(v); t = w.sum(); xm, vm = w @ x / t, w @ v / t; return (w * (x - xm)) @ (v - vm) / (w @ (x - xm) ** 2)
    for i in range(len(V)):
        v = V[i] - off; w = np.where(np.isfinite(v), W[i], 0)
        if (w > 0).sum() < 100: continue
        S[i] = slope(v, w); E[i] = np.std([slope(v, w * rng.poisson(1.0, len(w))) for _ in range(100)])
    return S - np.nanmedian(S), E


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
    w, f, e = get(91); d = _recentre(w, f, CAK, 8.0); w = w - d; out['K'], out['K_err'] = _band(w, f, e, CAK - 1.09, CAK + 1.09, CAK); out['V'], out['V_err'] = _band(w, f, e, *BAND_V)
    w, f, e = get(90); d2 = _recentre(w, f, CAH, 1.2); w = w - d; out['H'], out['H_err'] = _band(w, f, e, CAH - 1.09, CAH + 1.09, CAH); w, f, e = get(89); out['R'], out['R_err'] = _band(w - d, f, e, *BAND_R)
    return out
