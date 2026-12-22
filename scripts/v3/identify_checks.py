"""Does the wavelength scale from the iodine lines depend on the star? And what hides behind a good median?
Spectra are made from the real iodine scan and the real template of a line-rich star (55 Cnc, K0), blurred to the instrument, on a known wavelength scale.
Usage: identify_checks.py ATLAS_CACHE template.npz"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from scipy.ndimage import gaussian_filter1d
from iodc import hires, inject, newtemplate, stages
A = stages.atlas(sys.argv[1]); T = newtemplate.load(sys.argv[2])[0]; ST = inject.stitch(T); true = np.array([1.3, -1.0, .4, .1, .1]); W = hires.dispersion(true); rng = np.random.default_rng(0)
def star(v, iodine=True):
    S = []; D = np.sqrt((1 + v / 3e8) / (1 - v / 3e8))
    for k, w in enumerate(W):
        fine = np.interp(np.arange(0, 4076, .1), np.arange(4076), w); s = np.interp(fine, ST[k][0] * D, ST[k][1], left=1, right=1) if k in ST else np.ones_like(fine); i = np.interp(fine, *A) if iodine else 1.0; S.append(gaussian_filter1d(s * i, 15)[::10])
    return np.array(S)
print('star velocity (km/s): error of the wavelength scale in px, mean and worst over 16 orders'); M = []
for v in (-60, -30, -20, -10, 0, 10, 20, 30, 60):
    _, w, q = hires.identify(star(v * 1e3) * 4e4, A); d = (w - W) / np.gradient(W, axis=1); M.append(d.mean(1)); print(f'  {v:+4d}: {d.mean():+.3f}, {np.abs(d).max():.3f}   corr {q["corr"]:.2f}, segments {q["n_segments"]}')
M = np.array(M); print(f'largest change with velocity within +-30 km/s: mean of all orders {np.ptp(M[1:8].mean(1)):.3f} px, single order {np.ptp(M[1:8], 0).max():.3f} px')
S = star(0) * 4e4; S = rng.poisson(S).astype(float)
B = S.copy(); B[6] = rng.poisson(4e4 * star(0, False)[6]); print('order 6 replaced by one without iodine: marked', hires.identify(B, A)[2]['bad_orders'])
C = S.copy(); C[5, 1000:1004] += 4e6; d = hires.identify(C, A)[1] - hires.identify(S, A)[1]; print(f'cosmic ray in order 5 moves the scale by at most {np.abs(d / np.gradient(W, axis=1)).max():.4f} px')
base = hires.identify(S, A)[1]
for k in (0, 1, 14, 15):
    a = A[1].copy(); a[(A[0] > W[k][0] - 2) & (A[0] < W[k][-1] + 2)] = 1.0; w = hires.identify(S, (A[0], a))[1]; print(f'order {k} without iodine in the reference: its scale changes by {np.abs((w - base)[k] / np.gradient(W[k])).max():.3f} px')
