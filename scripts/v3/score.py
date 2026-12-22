"""Scatter of our night velocities minus the published ones of the same exposures (Teklu et al. 2025). Scoring only: no setting is chosen with it.
Usage: score.py rv.tsv STARFOLDER [STARFOLDER ...]"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from iodc.stages import read_csv
pub = {}; D = []
for l in open(sys.argv[1]):
    c = [x.strip() for x in l.split('\t')]
    if len(c) > 12 and c[0].startswith('HD'):
        try: pub[c[-1].replace('.fits', '')] = float(c[7])
        except ValueError: pass
for f in sys.argv[2:]:
    N = read_csv(os.path.join(f, 'night.csv')); t = np.array([np.mean([pub[k] for k in x.split() if k in pub]) if any(k in pub for k in x.split()) else np.nan for x in N['frames']]); m = np.isfinite(t) & np.isfinite(N['rv_ms']); d = (N['rv_ms'] - t)[m]; d -= d.mean(); x = t[m] - t[m].mean(); y = N['rv_ms'][m] - N['rv_ms'][m].mean(); n = m.sum()
    rng = np.random.default_rng(0); b = [np.std(d[i]) for i in rng.integers(0, n, (2000, n))]; D.append(d); print(f"{json.load(open(os.path.join(f, 'result.json')))['star']['name']:10s} {n:3d} nights: ours - published {np.std(d):.2f} m/s (68%: {np.percentile(b, 16):.2f}-{np.percentile(b, 84):.2f}), z = d/err rms {np.sqrt(np.mean((d / N['err_ms'][m]) ** 2)):.2f}; our scatter {np.std(y):.2f}, published {np.std(x):.2f}, slope {x @ y / (x @ x):.3f}")
print(f'pooled {np.sqrt(np.mean(np.concatenate(D) ** 2)):.2f} m/s')
