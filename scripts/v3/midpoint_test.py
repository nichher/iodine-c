"""Does the header card EXM0FWMP hold the flux-weighted middle of the exposure in seconds from its start? Test fixed before any velocity
existed (docs/midpoint.md): one velocity per exposure with GEOMETRIC times. If the meter is right, an exposure whose true middle lies later by
d seconds has a velocity that is wrong by -(change of the barycentric correction in d seconds): y = -b x with b = 1. If the card means nothing, b = 0.
Usage: midpoint_test.py OUTDIR CACHE HEADERS.json STAR [STAR ...]   (folders made with --per-exposure; HEADERS: {koaid: [exptime, exm0fwmp, exm0ssum]})"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from iodc import fit, hires, rules, stages; rules.use('next')
H = json.load(open(sys.argv[3])); rows = []
for name in sys.argv[4:]:
    S = stages.Star(name, sys.argv[1], sys.argv[2], quiet=True); O, R, tem, T, prof = stages.do_fit(S, per_exposure=True); Q = [next(q for q in o.frames if q['koaid'] == o.ids[0]) for o in O]
    jd = np.array([q['jd'] for q in Q]); v0 = fit.velocities(R, O, tem, S.info); e, ok = v0['err'], v0['ok']; fitted = np.where(ok, np.nansum(v0['W'] * (v0['V'] - np.nan_to_num(v0['off'])), 1) / v0['W'].sum(1), 0) + v0['dv']      # velocity against the template: does not depend on the time
    y = fit._bary(jd, fitted, tem.voff, S.info)[0]; acc = (fit._bary(jd + 60 / 86400, fitted, tem.voff, S.info)[0] - y) / 60      # m/s per second
    for i, q in enumerate(Q):
        if not ok[i] or q['koaid'] not in H: continue
        t, m, n = H[q['koaid']]
        if not (n and n > 0) or not 0 <= m < t: continue
        d = m + .5 - t / 2; a = acc[i]; rows.append((name, q['koaid'], t, m, d * a, y[i], e[i], hires.midpoint(dict(EXPTIME=t, EXM0FWMP=m, EXM0SSUM=n))[1] == 'flux-weighted', q['snr'], ' '.join(q['flags'])))
def solve(k, tell=True):
    A = [rows[i] for i in k]; g = np.array([r[0] + r[1][3:11] for r in A]); x, y, w = (np.array([r[j] for r in A], float) for j in (4, 5, 6)); w = 1 / w ** 2; use = np.array([np.sum(g == a) > 1 for a in g])
    if use.sum() < 3: return np.nan, np.nan, 0, 0
    g, x, y, w = g[use], x[use].copy(), y[use].copy(), w[use]
    for a in np.unique(g): i = g == a; x[i] -= w[i] @ x[i] / w[i].sum(); y[i] -= w[i] @ y[i] / w[i].sum()
    b = -(w * x) @ y / ((w * x) @ x); r = y + b * x; dof = len(x) - len(np.unique(g)) - 1; s = max(1, np.sqrt((w * r) @ r / dof)); return b, s / np.sqrt((w * x) @ x), len(x), len(np.unique(g))
main = [i for i, r in enumerate(rows) if r[7]]; ref = [i for i, r in enumerate(rows) if not r[7]]; nights = sorted({r[0] + r[1][3:11] for r in rows}); rng = np.random.default_rng(0)
b, sb, n, m = solve(main); B = [solve([i for a in rng.choice(nights, len(nights)) for i in main if rows[i][0] + rows[i][1][3:11] == a])[0] for _ in range(1000)]
print(f'accepted readings: b = {b:.2f} +- {sb:.2f} ({n} exposures, {m} nights); nights drawn again: {np.nanpercentile(B, 16):.2f} to {np.nanpercentile(B, 84):.2f}')
near = lambda v: abs(b - v) / sb; print('decision by the rule:', 'meter supported' if near(1) < 2 and near(0) > 3 else 'geometric' if near(0) < 2 and near(1) > 3 else 'undecided')
b2, s2, n2, m2 = solve(main + ref); print(f'with the refused readings that lie inside the exposure: b = {b2:.2f} +- {s2:.2f} ({n2} exposures, {m2} nights)')
S50 = [i for i in main if rows[i][8] >= 100]; b3, s3, n3, m3 = solve(S50); print(f'NOT planned beforehand: only exposures of S/N 100 or more: b = {b3:.2f} +- {s3:.2f} ({n3} exposures, {m3} nights)')
print('largest expected effects (star, exposure, length s, meter s, effect m/s, velocity, error, accepted, S/N, flags)')
for r in sorted(rows, key=lambda r: -abs(r[4]))[:14]: print('  %-8s %s %6.0f %6.0f %+6.2f %10.2f %5.2f %s %4.0f %s' % r)
