"""Keck/HIRES raw frames (three-CCD mosaic, August 2004 onwards) to one-dimensional spectra, without PypeIt.

  read()       raw FITS -> image in electrons (overscan, trim, orientation, gain); same numbers as PypeIt (tests/test_hires.py)
  identify()   which echelle order each trace is, and the wavelength scale, from the iodine lines of the frame itself
The extraction is the version 2 one (hires2/extract2.py), unchanged.

Why no arc lamps: the velocity fit re-derives the wavelengths of every 80-pixel piece from the iodine lines and needs only a
starting value good to a fraction of a pixel. The iodine lines give that directly, so the 15 minutes and 2.5 GB per night
that a full arc and flat calibration costs are not needed. The dispersion curve comes from one reference night
(iodc/ref/hires_wave.npz) and is moved to the frame with a low-order polynomial."""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GAIN = {'low': (1.9, 2.1, 2.1), 'high': (0.78, 0.86, 0.84)}      # e-/ADU of CCD 1 (blue), 2 (green), 3 (red); Keck's HIRES page, as in PypeIt
LINEAR_ADU = 0.7 * 65535      # above this the CCD response is no longer linear (PypeIt's limit)
SIGMA_PX = 1.7                # Gaussian width of the instrument profile, for matching only


class FrameError(RuntimeError):
    """A raw frame that this code cannot use; the message says why."""


def check(h0):
    """Raise FrameError unless the primary header belongs to the supported set-up."""
    if 'CCDGAIN' not in h0 or 'DETLSIZE' not in h0:
        raise FrameError('not a HIRES mosaic frame (frames before August 2004 come from another detector and are not supported)')
    if str(h0.get('BINNING', '')).replace(' ', '') != '3,1':
        raise FrameError(f"binning {h0.get('BINNING')} is not supported (only 3,1)")


def read(path, det=2):
    """One CCD of a raw frame. Returns image [row, column] in e- (wavelength increases with the row), its variance,
    good-pixel mask, and the mask of pixels above the linear range."""
    from astropy.io import fits
    with fits.open(path) as h:
        check(h[0].header); raw = np.asarray(h[det].data, float); gain = GAIN[h[0].header['CCDGAIN'].strip()][det - 1]
        x0, x1 = (int(v) for v in h[det].header['DATASEC'].strip('[]').split(',')[0].split(':')); d0, d1 = (int(v) for v in h[det].header['DETSEC'].strip('[]').split(',')[0].split(':'))
    raw = raw[:4076]; im = raw[:, x0 - 1:x1]; over = np.median(raw[:, x1 + 1:], 1, keepdims=True); sat = im > LINEAR_ADU; im = (im - over) * gain
    if d0 > d1: im, sat = im[:, ::-1], sat[:, ::-1]
    return im, np.clip(im, 0, None) + 3.1 ** 2, np.isfinite(im), sat


# ---------------------------------------------------------------- orders and wavelengths from the iodine lines
_ref = {}


def reference():
    """Dispersion curve of the reference night: wavelength (air, A) of 16 orders by 4076 rows, echelle order numbers, trace positions."""
    if not _ref:
        z = np.load(os.path.join(HERE, 'ref', 'hires_wave.npz')); x = np.linspace(-1, 1, int(z['nrow']))
        _ref.update(wave=np.array([np.polynomial.legendre.legval(x, c) for c in z['coef']]), order=z['order'], trace=z['trace'])
    return _ref


def _highpass(y, win=151):
    from scipy.ndimage import median_filter
    y = np.nan_to_num(np.asarray(y, float)); c = median_filter(y, win, mode='nearest'); z = np.where(c > 0, y / np.where(c > 0, c, 1) - 1, 0.0)
    z = np.clip(z, -0.8, 0.8); z -= z.mean(); return z


def iodine_expected(atlas):
    """The iodine absorption as this instrument would see it, high-passed, on the reference grid; rows without iodine are zero."""
    from scipy.ndimage import gaussian_filter1d
    aw, af = atlas; R = reference(); out = []
    cum = np.concatenate([[0], np.cumsum(0.5 * (af[1:] + af[:-1]) * np.diff(aw))])
    for w in R['wave']:
        e = np.concatenate([[w[0] - (w[1] - w[0]) / 2], 0.5 * (w[1:] + w[:-1]), [w[-1] + (w[-1] - w[-2]) / 2]]); inside = (e[:-1] > aw[0]) & (e[1:] < aw[-1])
        f = np.where(inside, np.diff(np.interp(e, aw, cum)) / np.diff(e), 1.0); out.append(np.where(inside, _highpass(gaussian_filter1d(f, SIGMA_PX)), 0.0))
    return np.array(out)


def _xcorr(a, b, lag):
    """Normalised correlation of a(x) with b(x - s) for s in -lag..lag."""
    n = len(a); F = np.fft.rfft(a, 2 * n) * np.conj(np.fft.rfft(b, 2 * n)); c = np.fft.irfft(F, 2 * n)
    return np.concatenate([c[-lag:], c[:lag + 1]]) / np.sqrt((a @ a) * (b @ b) + 1e-30)


def _peak(c):
    k = int(np.argmax(c))
    if not 0 < k < len(c) - 1: return float(k), float(c[k])
    d = c[k - 1] - 2 * c[k] + c[k + 1]; return k + 0.5 * (c[k - 1] - c[k + 1]) / d, float(c[k])


def identify(spec, atlas, lag=60, nseg=6, min_corr=0.15):
    """spec: [ntrace, nrow] extracted spectra in detector order, taken through the iodine cell.
    Returns index of the trace that is reference order k (k = 0..15), wavelength [16, nrow], and a dict of quality numbers.
    Raises FrameError when the iodine lines are not found (no cell in the beam, too faint, or another set-up)."""
    R = reference(); X = iodine_expected(atlas); S = np.array([_highpass(y) for y in spec]); nt, no = len(S), len(X); strong = [k for k in range(no) if X[k].std() > 0.02]
    C = np.full((nt, no), np.nan)
    for i in range(nt):
        for k in strong: C[i, k] = _peak(_xcorr(S[i], X[k], lag))[1]
    best = max(range(-3, nt - no + 4), key=lambda s: np.nanmean([C[k + s, k] if 0 <= k + s < nt else 0 for k in strong])); used = [k for k in strong if 0 <= k + best < nt]
    corr = np.array([C[k + best, k] for k in used])
    if len(used) < 4 or np.median(corr) < min_corr:
        raise FrameError(f'iodine lines not recognised (median correlation {np.median(corr) if len(used) else 0:.2f}): cell out, too little light, or another grating angle')
    if best < 0 or best + no > nt: raise FrameError(f'only part of the 16 orders is on the detector or traced ({nt} traces, first wanted order at trace {best})')
    n = S.shape[1]; L = n // nseg; P = []
    for k in used:
        for j in range(nseg):
            a, b = j * L, (j + 1) * L; x = X[k, a:b]
            if x.std() < 0.02: continue
            s, c = _peak(_xcorr(S[k + best, a:b], x, lag)); P.append(((a + b) / n - 1, (k - 7.5) / 7.5, s - lag, c))
    P = np.array(P); u, v, s, c = P.T; good = c > 0.1; A = np.stack([np.ones_like(u), u, u ** 2, v, u * v], 1)
    good &= np.abs(s - np.median(s[good])) < 15
    for _ in range(6):
        q = np.linalg.lstsq(A[good] * c[good, None], s[good] * c[good], rcond=None)[0]; r = s - A @ q; sd = 1.4826 * np.median(np.abs(r[good])) + 0.02; good = np.abs(r) < 4 * sd
    x = np.arange(n); wave = []
    for k in range(no):
        uu = 2 * x / n - 1; vv = (k - 7.5) / 7.5; sh = q[0] + q[1] * uu + q[2] * uu ** 2 + q[3] * vv + q[4] * uu * vv
        co = np.polynomial.legendre.legfit(np.linspace(-1, 1, n), R['wave'][k], 7); wave.append(np.polynomial.legendre.legval(2 * (x - sh) / (n - 1) - 1, co))
    return np.arange(no) + best, np.array(wave), dict(corr=float(np.median(corr)), shift_px=float(q[0]), shift_scatter_px=float(sd), n_segments=int(good.sum()), coef=q)
