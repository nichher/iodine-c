"""The blue and red wavelength scales use only the common part of the green CCD's shift. What does the remaining error (measured on the
star's own lines, docs/activity.md) do to the indices? The stored scales are moved by up to 1 px and the indices are taken again.
Usage: activity_wave_error.py STARNAME OUTDIR CACHE"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from iodc import activity as AC, stages
S = stages.Star(sys.argv[1], sys.argv[2], sys.argv[3], quiet=True); O = stages.observations(S)
def take(px):
    out = []
    for o in O:
        z = o.meta; f, e, w, b = (z[k][0].astype(float) for k in ('act_flux', 'act_err', 'act_wave', 'act_bvc')); w = w + px * np.gradient(w, axis=1) / 16; q = AC.indices(f, e, w, z['act_order'], S.info['rv0'] - b); out.append((AC.s_index(q)[0], q['halpha']))
    return np.array(out)
a = take(0); print(f"{S.info['name']}: {len(O)} nights, night-to-night scatter S {100 * np.nanstd(a[:, 0]) / np.nanmean(a[:, 0]):.2f}%, H-alpha {100 * np.nanstd(a[:, 1]) / np.nanmean(a[:, 1]):.2f}%")
for px in (-4, -1, -.5, .5, 1, 4): r = take(px) / a - 1; print(f'  scale moved by {px:+.1f} px: S changes by {100 * np.nanmedian(r[:, 0]):+.3f}% (worst night {100 * np.nanmax(abs(r[:, 0])):.3f}%), H-alpha by {100 * np.nanmedian(r[:, 1]):+.3f}% (worst {100 * np.nanmax(abs(r[:, 1])):.3f}%)')
