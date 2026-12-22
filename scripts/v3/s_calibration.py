"""The one constant of the S index (iodc/activity.py: s_index), from published S of the same exposures (Teklu et al. 2025 table) on the odd nights of
the four tuning stars, and the comparison of S and H-alpha with the published values, night by night.
Usage: s_calibration.py act.pkl [out.json]"""
import json, os, pickle, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from iodc import activity as AC
rows = pickle.load(open(sys.argv[1], 'rb')); N = {}
top = {}
for r in rows: top[r['star'], r['night']] = max(r['R'], top.get((r['star'], r['night']), 0))
for r in rows:
    if r['R'] < 0.25 * top[r['star'], r['night']]: continue      # same rule as iodc/activity.py: nightly
    s = AC.s_index(r, 1.0)[0]; p = r['S_pub'] if 0.05 < r['S_pub'] < 1 else np.nan; h = r['halpha'] if r.get('halpha_saturated', 0) < 0.002 else np.nan; hp = r['Ha_pub'] if 0 < r['Ha_pub'] < 0.1 else np.nan
    N.setdefault((r['star'], r['night']), []).append((s, p, h, hp, np.log(r['V'] / r['R']), (r['H'] + r['K']) / (r['R'] + r['V'])))
import warnings; warnings.simplefilter('ignore')
key = sorted(N); X = np.array([np.nanmean(N[k], 0) for k in key]); st = np.array([k[0] for k in key]); odd = np.zeros(len(key), bool)
for s in np.unique(st): odd[np.flatnonzero(st == s)[::2]] = True
a = float(np.nanmedian((X[:, 1] / X[:, 0])[odd])); S = a * X[:, 0]; rob = lambda y: 1.4826 * np.nanmedian(np.abs(y - np.nanmedian(y)))
def corr(x, y): m = np.isfinite(x) & np.isfinite(y); return float(np.corrcoef(x[m], y[m])[0, 1]) if m.sum() > 3 else np.nan
print(f'a = {a:.4f} ({odd.sum()} odd nights)'); r = (S / X[:, 1])[~odd]; r = r[np.isfinite(r)]; print(f'even nights (not used): {len(r)}, ours / published median {np.median(r):.3f}, robust scatter {100 * rob(r):.1f}%')
for s in np.unique(st):
    m = st == s; n = np.isfinite(X[m, 1]).sum(); c = X[m, 4]
    print(f'{s:7s} S: ours {np.nanmedian(S[m]):.4f} scatter {100 * rob(S[m]) / np.nanmedian(S[m]):.1f}% | published {np.nanmedian(X[m, 1]):.4f} scatter {100 * rob(X[m, 1]) / np.nanmedian(X[m, 1]):.1f}% | {n} nights, correlation {corr(S[m], X[m, 1]):+.2f} | with colour V/R: ours {corr(S[m], c):+.2f}, published {corr(X[m, 1], c):+.2f}')
    print(f'{"":7s} H-alpha: ours {np.nanmedian(X[m, 2]):.5f} scatter {100 * rob(X[m, 2]) / np.nanmedian(X[m, 2]):.2f}% ({np.isfinite(X[m, 2]).sum()} unsaturated nights) | published {np.nanmedian(X[m, 3]):.5f} scatter {100 * rob(X[m, 3]) / np.nanmedian(X[m, 3]):.2f}% | correlation {corr(X[m, 2], X[m, 3]):+.2f}')
bad = np.flatnonzero(np.abs(S / np.array([np.nanmedian(S[st == s]) for s in st]) - 1) > 0.25)
for i in bad: print('far off:', key[i], f'S {S[i]:.3f}, published {X[i, 1]:.3f}')
if len(sys.argv) > 2: json.dump(dict(a=round(a, 4), source='scripts/v3/s_calibration.py, odd nights of the four tuning stars'), open(sys.argv[2], 'w'))
