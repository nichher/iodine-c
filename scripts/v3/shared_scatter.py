"""How much of the night-to-night scatter do our velocities and the published ones share? They are made from the same exposures.
var(ours - published) = var(ours) + var(published) - 2 cov. Steady held-out stars, star means removed, N - 1.  python scripts/v3/shared_scatter.py"""
import csv, os, sys
import numpy as np
R = list(csv.DictReader(open(os.path.join(os.path.dirname(__file__), '..', '..', 'out', 'v3_heldout_nights.csv')))); K = R[0].keys()
star, ours, pub = [next(k for k in K if any(w in k.lower() for w in W)) for W in (('star',), ('ours', 'rv_ms'), ('publ',))]
S = 'HD221354 HD12051 HD51419 HD32147 HD122064 HD4628'.split(); T = np.zeros(4)
print('star      nights  own rms  published rms  d rms  correlation')
for s in S:
    r = [x for x in R if x[star].replace(' ', '') == s and x[ours] not in ('', 'nan') and x[pub] not in ('', 'nan')]
    a, b = [np.array([float(x[c]) for x in r]) for c in (ours, pub)]; a -= a.mean(); b -= b.mean(); n = len(a) - 1
    print(f'{s:9s} {n + 1:4d}   {np.sqrt(a @ a / n):5.2f}      {np.sqrt(b @ b / n):5.2f}       {np.sqrt((a - b) @ (a - b) / n):5.2f}   {a @ b / np.sqrt(a @ a * (b @ b)):5.2f}'); T += [a @ a, b @ b, a @ b, n]
va, vb, cv = T[:3] / T[3]
print(f'pooled    own rms {np.sqrt(va):.2f}  published rms {np.sqrt(vb):.2f}  d {np.sqrt(va + vb - 2 * cv):.2f}  correlation {cv / np.sqrt(va * vb):.2f}  shared scatter {np.sqrt(max(cv, 0)):.2f}  ours alone {np.sqrt(max(va - cv, 0)):.2f}  published alone {np.sqrt(max(vb - cv, 0)):.2f} m/s')
