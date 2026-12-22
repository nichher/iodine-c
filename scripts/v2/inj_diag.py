"""Where does an injected signal get lost? Slope of recovered against injected (a) with the original template only (no iteration),
(b) per chunk (median over chunks of the per-chunk slope), (c) after the full chain (from the cache of inj_tune.py)."""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import numpy as np, pickle
from iodc import v2, harness as H, pipeline as P, combine
v2.X2 = True; K = float(sys.argv[1]); st = sys.argv[2]; O, _ = v2.nights(st, 'tune'); tem = H.template(st)
jd = np.array([o.jd for o in O]); v = K * np.sin(2 * np.pi * (jd - 2450000.0) / 14.6516 + 1.0)
L0, R1 = pickle.load(open(v2.W + f'chain{v2.NITER}_{st}_tune.pkl', 'rb')); X = v2.inject_obs(O, R1, tem, v)
F = P.Fitter(H.atlas(), tem, nthreads=1); Ri = [v2.slim(F(o), True) for o in X]
def sl(d): A = np.c_[v - v.mean(), np.ones_like(v)]; return np.linalg.lstsq(A, d, rcond=None)[0][0]
a = v2.night_rv(R1)[0]; b = v2.night_rv(Ri)[0]; print(st, 'no iteration: slope %.4f, rms(rec-inj) %.2f' % (sl(b - a), np.std(b - a - v)))
D = np.array([r['vel'] for r in Ri]) - np.array([r['vel'] for r in R1]); ok = np.isfinite(D).all(0); s = np.array([sl(D[:, c]) for c in np.flatnonzero(ok)])
print('  per chunk: n %d, median slope %.4f, mean %.4f, fraction with |slope-1| > 0.2: %.3f, fraction of chunks unchanged (slope < 0.05): %.3f' % (ok.sum(), np.median(s), np.mean(np.clip(s, -1, 3)), np.mean(abs(s - 1) > .2), np.mean(s < .05)))
W = combine.chunk_series(np.array([r['vel'] - r['dv'] for r in R1]), None)[4]; w = np.nanmean(W, 0)[ok]; print('  weighted mean of chunk slopes (weights of the combination): %.4f' % (np.sum(w * np.clip(s, -1, 3)) / w.sum()))
L1 = pickle.load(open(v2.W + f'inj{K:g}_chain{v2.NITER}_{st}_tune.pkl', 'rb')); D = np.array([r['vel'] for r in L1]) - np.array([r['vel'] for r in L0]); ok = np.isfinite(D).all(0); s = np.array([sl(D[:, c]) for c in np.flatnonzero(ok)])
print('  full chain per chunk: median slope %.4f, mean %.4f, |slope-1| > 0.2: %.3f' % (np.median(s), np.mean(np.clip(s, -1, 3)), np.mean(abs(s - 1) > .2)))
