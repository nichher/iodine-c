"""Planet search in a series of night velocities: periodogram with false-alarm levels, window function, Keplerian fits,
detection limits from injected signals, and warnings about signals that activity or the calendar could make.

The periodogram is astropy's generalised Lomb-Scargle (floating mean; Zechmeister & Kuerster 2009). Works on any night.csv."""
import warnings
import numpy as np
from astropy.timeseries import LombScargle

YEAR, MONTH, SIDEREAL_DAY = 365.25, 29.530589, 0.99726957


MIN_CYCLES = 1.5      # a period counts as measured only if the data cover it at least this many times


def covered(P, t): return bool(np.ptp(t) >= MIN_CYCLES * P)


def jitter(v, e):
    """Extra scatter that makes the reduced chi-square about a constant equal to 1."""
    lo, hi = 0.0, 10 * np.std(v) + 1e-9; dof = max(len(v) - 1, 1)
    def c(s): w = 1 / (e ** 2 + s ** 2); return (w * (v - w @ v / w.sum()) ** 2).sum() / dof
    if c(0) <= 1: return 0.0
    for _ in range(60): m = (lo + hi) / 2; lo, hi = (m, hi) if c(m) > 1 else (lo, m)
    return hi


def grid(t, pmin=1.1, pmax=None, over=10):
    T = np.ptp(t); fmin = 1 / (pmax or 1.5 * T); return np.arange(fmin, 1 / pmin, 1 / (over * T))


def periodogram(t, v, e, pmin=1.1, pmax=None, nboot=300, seed=0):
    """GLS power, its best period, false-alarm probability of the best peak, and the power needed for 10, 1 and 0.1% (nights shuffled nboot times)."""
    f = grid(t, pmin, pmax); s = np.hypot(e, jitter(v, e)); p = LombScargle(t, v, s).power(f, assume_regular_frequency=True); rng = np.random.default_rng(seed); step = f[::2]; m = np.empty(nboot)      # every other frequency: 5 per resolution element, enough for the height of the highest peak
    for i in range(nboot): k = rng.integers(0, len(t), len(t)); m[i] = LombScargle(t, v[k], s[k]).power(step, assume_regular_frequency=True).max() if np.ptp(v[k]) > 0 else 0
    j = int(np.argmax(p)); fap = (np.sum(m >= p[j]) + 1) / (nboot + 1); return dict(freq=f, power=p, period=1 / f[j], peak=float(p[j]), fap=float(fap), levels={q: float(np.quantile(m, 1 - q)) for q in (0.1, 0.01, 0.001) if q * nboot >= 0.5})


def window(t, f):
    """|spectral window| at frequencies f: peaks show the false periods that the observing dates alone can make."""
    return np.abs(np.array([np.exp(-2j * np.pi * g * (t - t[0])).mean() for g in f])) if len(f) < 2000 else np.concatenate([np.abs(np.exp(-2j * np.pi * np.outer(c, t - t[0])).mean(1)) for c in np.array_split(f, len(f) // 2000 + 1)])


# ---------------------------------------------------------------- Keplerian orbits
def true_anomaly(M, e):
    M = np.mod(M + np.pi, 2 * np.pi) - np.pi; E = M + e * np.sin(M)
    for _ in range(50):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E)); E = E - d
        if np.max(np.abs(d)) < 1e-12: break
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))


def orbit(t, P, K, h, k, Tc):
    """Velocity of one planet. h = sqrt(e) sin w, k = sqrt(e) cos w; Tc: time of inferior conjunction (transit)."""
    e = h * h + k * k; w = np.arctan2(h, k); f = np.pi / 2 - w; E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2)); nu = true_anomaly(2 * np.pi * (t - Tc) / P + E - e * np.sin(E), e); return K * (np.cos(nu + w) + e * np.cos(w))


def model(t, p, n, trend, t0): return sum((orbit(t, *p[5 * i:5 * i + 5]) for i in range(n)), np.zeros_like(t)) + p[5 * n] + (p[5 * n + 1] * (t - t0) / YEAR if trend else 0)


def fit(t, v, e, periods, eccentric=False, trend=False, fixed_period=False, iters=6):
    """Joint least-squares fit of len(periods) orbits, an offset, optionally a linear trend (m/s per year), and extra scatter (jitter).
    Returns planets (P, K, e, w, Tc with errors), jitter, rms, BIC."""
    from scipy.optimize import least_squares
    t, v, e = map(np.asarray, (t, v, e)); n = len(periods); t0 = float(np.median(t)); T = np.ptp(t); X = np.stack([g(2 * np.pi * (t - t0) / P) for P in periods for g in (np.sin, np.cos)] + [np.ones_like(t)] + ([(t - t0) / YEAR] if trend else []), 1)
    s = np.hypot(e, jitter(v, e)); c = np.linalg.lstsq(X / s[:, None], v / s, rcond=None)[0]; p0 = []
    for i, P in enumerate(periods):      # A sin + B cos = K cos(2 pi (t - Tc)/P + pi/2): inferior conjunction where the velocity falls through zero
        A, B = c[2 * i:2 * i + 2]; K = np.hypot(A, B); p0 += [P, K, 0.0, 0.0, t0 + (np.mod(np.arctan2(A, B) + np.pi / 2, 2 * np.pi)) * P / (2 * np.pi)]
    p0 = np.r_[p0, c[2 * n:]]; free = np.ones(len(p0), bool)
    for i in range(n):
        free[5 * i + 2:5 * i + 4] = eccentric; free[5 * i] = not fixed_period
    if len(t) <= free.sum() + 1: raise ValueError(f'{len(t)} nights are too few for {free.sum()} free numbers')
    lo, hi = np.full(len(p0), -np.inf), np.full(len(p0), np.inf)
    for i, P in enumerate(periods): dP = min(P ** 2 / T, 0.5 * P); lo[5 * i], hi[5 * i] = P - dP, P + dP; lo[5 * i + 2:5 * i + 4], hi[5 * i + 2:5 * i + 4] = -0.67, 0.67; lo[5 * i + 1] = 0
    scale = np.ones(len(p0)); best = None
    for i, P in enumerate(periods): scale[5 * i:5 * i + 5] = [P ** 2 / T / 10, max(p0[5 * i + 1], 1), .3, .3, P / 10]
    def run(q0, sj):
        def r(x): q = q0.copy(); q[free] = x; return (v - model(t, q, n, trend, t0)) / np.hypot(e, sj)
        z = least_squares(r, np.clip(q0[free], lo[free] + 1e-9, hi[free] - 1e-9), bounds=(lo[free], hi[free]), x_scale=scale[free]); q = q0.copy(); q[free] = z.x; return q, z
    starts = [p0]
    if eccentric:
        for w in np.arange(0, 2 * np.pi, np.pi / 2):
            for i in range(n): q = p0.copy(); q[5 * i + 2:5 * i + 4] = .5 * np.sin(w), .5 * np.cos(w); starts.append(q)
    for q0 in starts:
        q = q0; sj = 0.0
        for _ in range(iters):
            q, z = run(q, sj); r = v - model(t, q, n, trend, t0); new = jitter(r * np.sqrt((len(t) - 1) / max(len(t) - free.sum(), 1)), e); done = abs(new - sj) < 0.01; sj = new
            if done: break
        L = -0.5 * np.sum(r ** 2 / (e ** 2 + sj ** 2) + np.log(2 * np.pi * (e ** 2 + sj ** 2)))
        if best is None or L > best[0]: best = (L, q, z, sj, r)
    L, q, z, sj, r = best; C = np.full((len(q), len(q)), 0.0); C[np.ix_(free, free)] = np.linalg.pinv(z.jac.T @ z.jac); sd = np.sqrt(np.diag(C)); out = []
    for i in range(n):
        P, K, h, k, Tc = q[5 * i:5 * i + 5]; sP, sK, sh, sk, sT = sd[5 * i:5 * i + 5]; ec = h * h + k * k
        out.append(dict(P=P, P_err=sP, K=K, K_err=sK, e=ec, e_err=2 * np.hypot(h * sh, k * sk), w_deg=float(np.degrees(np.arctan2(h, k)) % 360) if ec > 0 else 90.0, Tc=Tc, Tc_err=sT))
    return dict(planets=out, offset=q[5 * n], trend=float(q[5 * n + 1]) if trend else 0.0, trend_err=float(sd[5 * n + 1]) if trend else 0.0, jitter=sj, rms=float(np.std(r)), lnL=float(L), bic=float((free.sum() + 1) * np.log(len(t)) - 2 * L), resid=r, params=q, n=n, t0=t0)


def msini(P, K, e, mstar):
    """Minimum mass in Earth masses for a star of mstar solar masses."""
    return K / 0.08946 * np.sqrt(1 - e * e) * mstar ** (2 / 3) * (P / YEAR) ** (1 / 3)


def search(t, v, e, nmax=2, fap=0.01, pmin=1.1, nboot=300):
    """Add one orbit at a time while the strongest peak of the residuals has a false-alarm probability below `fap`. After every addition the
    orbits are also tried eccentric, and kept so if the BIC drops by more than 10; without this step the harmonic of an eccentric orbit
    (half its period) would pass for a second planet."""
    P = []; steps = []; r = np.asarray(v, float); F = None; ecc = False
    while True:
        g = periodogram(t, r, e, pmin, nboot=nboot); steps.append(g)
        if len(P) == nmax or g['fap'] > fap or len(t) < 5 * (len(P) + 1) + 3: break
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore'); C = [fit(t, v, e, P + [g['period']], eccentric=ecc)]
                if not ecc and len(t) > 5 * len(P) + 10: C.append(fit(t, v, e, P + [g['period']], eccentric=True))
        except ValueError: break
        new = C[1] if len(C) > 1 and C[1]['bic'] < C[0]['bic'] - 10 else C[0]; q = new['planets'][-1]
        if F is not None and new['bic'] > F['bic'] or not q['K'] > 2 * q['K_err']: break      # the extra orbit is not needed
        ecc = ecc or new is not C[0]; F = new; P = [q['P'] for q in F['planets']]; r = F['resid']
    return dict(fit=F, steps=steps, note='eccentric orbits are preferred (BIC lower by more than 10)' if ecc else '')


# ---------------------------------------------------------------- limits
def limits(t, v, e, periods=None, nphase=12, fap=0.01, detect=0.9, nboot=200, seed=0):
    """Smallest amplitude found in `detect` of the phases at every period: sine waves are added to the real night velocities (known planets removed first)
    and count as found when the periodogram at that period passes the 1% false-alarm level."""
    periods = np.geomspace(1.5, 2 * np.ptp(t), 30) if periods is None else np.asarray(periods); rng = np.random.default_rng(seed); s = np.hypot(e, jitter(v, e)); f = grid(t); f = f[::max(1, len(f) // 20000)]
    lev = np.quantile([LombScargle(t, v[k], s[k]).power(f, assume_regular_frequency=True).max() for k in (rng.integers(0, len(t), len(t)) for _ in range(nboot))], 1 - fap); out = []; ph = np.arange(nphase) / nphase * 2 * np.pi; T = np.ptp(t)
    def found(P, K):
        g = 1 / P + np.linspace(-.5, .5, 11) / T; g = g[g > 0]; n = 0
        for a in ph:
            y = v + K * np.sin(2 * np.pi * t / P + a); n += LombScargle(t, y, np.hypot(e, jitter(y, e))).power(g).max() > lev
        return n / nphase
    for P in periods:
        lo, hi = 0.0, 4 * np.std(v) + 1
        while found(P, hi) < detect and hi < 1e4: lo, hi = hi, hi * 2
        for _ in range(9): m = (lo + hi) / 2; lo, hi = (lo, m) if found(P, m) >= detect else (m, hi)
        out.append(hi if hi < 1e4 else np.nan)
    return periods, np.array(out), float(lev)


# ---------------------------------------------------------------- warnings
def aliases(P):
    """Periods that the daily, monthly and yearly rhythm of observing can turn P into (and the other way round)."""
    out = {}
    for name, D in (('1 day', 1.0), ('1 sidereal day', SIDEREAL_DAY), ('1 month', MONTH), ('1 year', YEAR)):
        for s in (1, -1):
            f = abs(1 / P + s / D)
            if f > 0: out[f'{name} {"+" if s > 0 else "-"}'] = 1 / f
    return out


def cautions(P, t, v, others, known=(), rotation=None):
    """Reasons to doubt that a signal of period P is a planet. others: {name: (values, errors)} activity indicators on the same nights."""
    from scipy.stats import spearmanr
    T = np.ptp(t); near = lambda a, b: abs(1 / a - 1 / b) < 1 / T; out = []
    for name, D in (('one day', 1.0), ('one sidereal day', SIDEREAL_DAY), ('half a year', YEAR / 2), ('one year', YEAR), ('the lunar month', MONTH)):
        if near(P, D): out.append(f'the period is that of {name}: calendar effects and errors of the barycentric correction or template have it too')
    if not covered(P, t): out.insert(0, f'the data cover this period only {T / P:.1f} times: period, amplitude and mass are not measured and must not be used')
    for q in known:
        for name, a in aliases(q).items():
            if near(P, a) and not near(P, q): out.append(f'the period is an alias ({name}) of the {q:.4g}-day signal')
    if rotation:
        for m in (1, 2, 3):
            if abs(P * m / rotation - 1) < 0.1: out.append(f'the period is {"" if m == 1 else f"1/{m} of "}the likely rotation period ({rotation:.0f} d)')
    for name, (x, s) in others.items():
        k = np.isfinite(x) & np.isfinite(s) & np.isfinite(v)
        if k.sum() < 8: continue
        r, p = spearmanr(x[k], v[k])
        if p < 0.01: out.append(f'the velocities go with the {name} (rank correlation {r:+.2f}, chance {100 * p:.1g}%)')
        g = np.array([1 / P]); s = np.hypot(s[k], jitter(x[k], s[k])); q = float(LombScargle(t[k], x[k], s).power(g)[0]); fp = (1 - q) ** ((k.sum() - 3) / 2)
        if fp < 0.01: out.append(f'the {name} varies with the same period (chance {100 * fp:.1g}% for this one period)')
    return out


def rotation_hint(t, series, pmin=2.0, pmax=100.0, nboot=300):
    """Best period of the emission indicators between pmin and pmax days, after taking out the median of every observing season (activity cycles
    of years would otherwise leak into short periods). Returns (period, false-alarm probability, indicator) or None."""
    best = None; cut = np.cumsum(np.diff(t, prepend=t[:1]) > 90) if np.all(np.diff(t) >= 0) else np.zeros(len(t), int)
    for name, (x, s) in series.items():
        k = np.isfinite(x) & np.isfinite(s)
        if k.sum() < 12 or np.ptp(t[k]) < 2 * pmin: continue
        x = np.array(x, float)
        for c in np.unique(cut): i = (cut == c) & k; x[i] -= np.median(x[i]) if i.any() else 0; k = k & ~(i & (i.sum() < 3))      # a season with fewer than 3 nights says nothing
        if k.sum() < 12: continue
        g = periodogram(t[k], x[k], s[k], pmin, min(pmax, np.ptp(t[k])), nboot)
        if best is None or g['fap'] < best[1]: best = (float(g['period']), g['fap'], name)
    return best
