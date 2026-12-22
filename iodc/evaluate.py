"""Scores against the published per-exposure velocities of the same frames (same photons, so stellar signals cancel)."""
import numpy as np
from . import published
_pub = {}


def night_truth(star, koaids):
    """Published velocity of a co-add: mean over its exposures. NaN if none is in the catalogue."""
    if star not in _pub:
        r = published.rvs('HD' + star); _pub[star] = {k.replace('.fits', ''): (v, w) for k, v, w in zip(r['koaid'], r['rvcor'], r['rv'])}
    x = [_pub[star][k][0] for k in koaids if k in _pub[star]]
    return (np.mean(x), len(x)) if x else (np.nan, 0)


def score(rv, truth):
    """rms of rv, rms and robust sd of rv - truth, and the slope d(rv)/d(truth)."""
    m = np.isfinite(rv) & np.isfinite(truth); a, b = rv[m] - rv[m].mean(), truth[m] - truth[m].mean(); d = a - b
    sl = (a @ b) / (b @ b) if m.sum() > 2 else np.nan; r = a - sl * b
    return dict(n=int(m.sum()), rms=float(np.std(rv[np.isfinite(rv)])), truth_rms=float(np.std(b)), diff_rms=float(np.std(d)),
                diff_mad=float(1.4826 * np.median(abs(d - np.median(d)))), slope=float(sl),
                slope_err=float(np.sqrt((r @ r) / max(m.sum() - 2, 1) / (b @ b))) if m.sum() > 2 else np.nan)
