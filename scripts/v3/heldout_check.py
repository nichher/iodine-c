"""The accuracy numbers of version 3, computed again from the night velocities in out/v3_heldout_nights.csv (default) by the scoring rule of
docs/v3_freeze.md. Difference d = ours - published, mean of the star removed, rms with N - 1; pooled = sqrt(sum d^2 / sum (N - 1)).
Second looks are marked; they were made after the score was known."""
import collections, csv, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); G = collections.OrderedDict()
for r in csv.DictReader(open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, 'out', 'v3_heldout_nights.csv'))): G.setdefault((r['group'], r['star']), []).append(r)
f = lambda R, k: np.array([float(r[k]) if r[k] else np.nan for r in R]); HOST = ('HD 143761', 'HD 210277', 'HD 186427')
def score(R, corrected=False, dof=1):
    v = f(R, 'rv_ms') + (f(R, 'change_with_corrected_time_ms') if corrected else 0); d = v - f(R, 'published_ms'); m = np.isfinite(d); d = d[m] - d[m].mean(); return d, f(R, 'err_ms')[m]
def rms(d, dof=1): return np.sqrt(d @ d / (len(d) - dof))
def pooled(L, dof=1): n = sum(len(d) - dof for d in L); r = np.sqrt(sum(d @ d for d in L) / n); return r, r / np.sqrt(2 * n), sum(map(len, L))
P = collections.defaultdict(list); Z = []
for (g, s), R in G.items():
    d, e = score(R); z = d / e; print(f"{g} | {s}: {len(d)} nights, d {rms(d):.2f} +- {rms(d) / np.sqrt(2 * (len(d) - 1)):.2f} m/s, z {np.sqrt(z @ z / (len(z) - 1)):.2f}", end='')
    if g == 'held-out' and s not in HOST: P['steady'].append(d); P['corrected'].append(score(R, True)[0]); Z.append(z)
    if g == 'tuning': P['tuning'].append(d); P['tuning steady'].append(d) if s != 'HD 75732' else None
    if g == 'held-out': print(f"; second look, exposure length corrected: {rms(score(R, True)[0]):.2f}", end='')
    if s == 'HD 186427': c = score([r for r in R if r['other_star_exposures'] == '0'])[0]; print(f"; second look, {len(c)} nights without exposures of 16 Cyg A: {rms(c):.2f} +- {rms(c) / np.sqrt(2 * (len(c) - 1)):.2f}", end='')
    print()
for k, t in (('steady', 'held-out, six steady stars'), ('corrected', 'the same, second look, exposure length corrected'), ('tuning', 'tuning, four stars'), ('tuning steady', 'tuning, three steady stars')):
    r, u, n = pooled(P[k]); print(f'pooled | {t}: {r:.2f} +- {u:.2f} m/s, {n} nights; with N instead of N - 1: {pooled(P[k], 0)[0]:.2f}')
z = np.concatenate(Z); print(f'errors | held-out, six steady stars: z {np.sqrt(z @ z / (len(z) - len(Z))):.2f}, within 1 sigma {100 * np.mean(abs(z) < 1):.0f}%, within 2 sigma {100 * np.mean(abs(z) < 2):.0f}%')
