"""Readers and chunk set-up. Chunk placement, starting values and the Chauvenet rule follow pyodine (MIT, see NOTICE)."""
import numpy as np
from math import sqrt
CL = 299792458.0


def _continuum(f, win=301, q=95):
    from scipy.ndimage import percentile_filter, uniform_filter1d
    return np.clip(uniform_filter1d(percentile_filter(f, q, size=win, mode='nearest'), win // 2, mode='nearest'), 1e-3, None)


class Obs:
    """An extracted hiresrv spectrum: planes flux, err, continuum, wavelength (air), orders by pixels."""

    def __init__(self, path):
        from astropy.io import fits
        with fits.open(path) as h:
            d = h[0].data.astype(float); self.header = dict(h[0].header)
        self.path = path
        self.set(d[0], d[1], d[3], self.header.get('JDMID', np.nan), self.header.get('BVC', 0.0))

    @classmethod
    def from_arrays(cls, flux, err, wave, jd=np.nan, bvc=0.0, header=None):
        o = cls.__new__(cls); o.path = None; o.header = header or {}
        o.set(np.array(flux, float), np.array(err, float), np.array(wave, float), jd, bvc)
        return o

    def set(self, flux, err, wave, jd, bvc):
        x = np.arange(flux.shape[1]); good = np.ones(flux.shape, bool); cont = np.zeros_like(flux)
        for o in range(flux.shape[0]):
            b = ~np.isfinite(wave[o])
            if b.any():
                wave[o][b] = np.polyval(np.polyfit(x[~b], wave[o][~b], 5), x[b])
            bad = ~np.isfinite(flux[o]) | ~np.isfinite(err[o]) | (err[o] <= 0) | (flux[o] <= 0)
            med = np.nanmedian(flux[o][~bad]) if (~bad).any() else 1.0
            bad |= flux[o] < 0.02 * med
            if bad.any() and (~bad).sum() > 10:
                flux[o][bad] = np.interp(x[bad], x[~bad], flux[o][~bad]); good[o] = ~bad
            cont[o] = _continuum(flux[o])
        self.flux, self.err, self.wave, self.cont, self.good = np.clip(flux, 1.0, None), err, wave, cont, good
        self.jd, self.bvc = float(jd), float(bvc)


class Template:
    """Deconvolved, chunked stellar template (pyodine HDF5 layout)."""

    def __init__(self, path=None, **kw):
        if path is None:
            self.__dict__.update(kw)
        else:
            import h5py
            with h5py.File(path, 'r') as h:
                self.w0, self.w1, self.order, self.pix0 = (h[k][()] for k in ('w0', 'w1', 'orders', 'pix0'))
                self.bvc, self.voff = float(h['bary_vel_corr'][()]), float(h['velocity_offset'][()])
                n = len(self.w0)
                self.wave = np.array([h[f'chunks/{i}/wave'][()] for i in range(n)])
                self.flux = np.array([h[f'chunks/{i}/flux'][()] for i in range(n)])
        self.ok = np.isfinite(self.flux).all(1)

    def copy(self, **kw):
        d = {k: (v.copy() if hasattr(v, 'copy') else v) for k, v in self.__dict__.items() if k != 'ok'}
        d.update(kw)
        return Template(**d)


def load_atlas(path):
    import h5py
    with h5py.File(path, 'r') as h:
        return h['wavelength_air'][()], h['flux_normalized'][()]


def order_correction(obs, tem):
    """Shift between template and observation order numbers (best coverage of the first template order)."""
    i = np.flatnonzero(tem.order == tem.order[0]); a, b = tem.w0[i[0]], tem.w0[i[-1]]
    lo, hi = obs.wave[:, 0], obs.wave[:, -1]
    return int(np.argmax(np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0, None))) - int(tem.order[0])


class Chunks:
    """Chunks of an observation that co-move with the template chunks. dv: velocity used for the placement."""

    def __init__(self, obs, tem, width=80, pad=10, dv=None):
        self.obs, self.tem, self.width, self.pad = obs, tem, width, pad
        self.dv = dv = (tem.bvc - obs.bvc) if dv is None else dv
        oc = order_correction(obs, tem); n = len(tem.w0)
        self.order = tem.order.astype(int) + oc
        self.start = np.zeros(n, int); self.ok = tem.ok.copy()
        for o in np.unique(self.order):
            s = np.flatnonzero(self.order == o)
            if not 0 <= o < len(obs.wave):
                self.ok[s] = False; continue
            w = obs.wave[o]; t = tem.w0[s] * (1 + dv / CL)
            k = np.clip(np.searchsorted(w, t), 1, len(w) - 1); k -= (np.abs(w[k - 1] - t) <= np.abs(w[k] - t))
            self.start[s] = k - width // 2
        fits = (self.start - pad >= 0) & (self.start + width + pad <= obs.wave.shape[1])
        self.ok &= fits; self.start[~fits] = pad
        self.idx = np.clip(self.start[:, None] + np.arange(width), 0, obs.wave.shape[1] - 1)
        O = np.clip(self.order, 0, len(obs.wave) - 1)[:, None]
        self.flux, self.err, self.wave, self.cont, self.good = (getattr(obs, k)[O, self.idx] for k in ('flux', 'err', 'wave', 'cont', 'good'))
        self.pix = np.arange(-(width // 2), width - width // 2).astype(float)
        self.n = n; self.mid = self.start + width / 2


def polyfit_rows(x, Y, deg=1):
    """Least-squares polynomial of every row; returns [n, deg+1], lowest order first."""
    return np.linalg.lstsq(np.vander(x, deg + 1, increasing=True), Y.T, rcond=None)[0].T


def smooth_over_orders(val, order, x, deg=3, ok=None):
    out = np.array(val, float); ok = np.isfinite(out) if ok is None else ok & np.isfinite(out)
    for o in np.unique(order):
        s = np.flatnonzero(order == o); g = s[ok[s]]
        if len(g) > deg + 1:
            m, h = x[s].mean(), np.ptp(x[s]) / 2 + 1e-9
            out[s] = np.polyval(np.polyfit((x[g] - m) / h, out[g], deg), (x[s] - m) / h)
    return out


def chauvenet(res):
    """Iterated Chauvenet criterion per row; True = keep."""
    from scipy.special import erfinv
    keep = np.isfinite(res)
    while True:
        n = keep.sum(1); r = np.where(keep, res, np.nan)
        with np.errstate(all='ignore'):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                mu, sd = np.nanmean(r, 1), np.nanstd(r, 1)
            new = keep & (np.abs(res - mu[:, None]) < sqrt(2) * sd[:, None] * erfinv(1 - 0.5 / np.maximum(n, 1))[:, None])
        new[n < 2] = keep[n < 2]
        if (new == keep).all():
            return keep
        keep = new
