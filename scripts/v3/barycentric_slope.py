"""Do our velocities follow the motion of the Earth? Slope of (ours - published) against the barycentric velocity, m/s per km/s, per star and pooled
(own mean of every star), from out/v3_heldout_nights.csv. A slope means an error of the method: template, telluric lines, or the air-to-vacuum step.
Made after the held-out score was known. Nights with exposures of another star are left out."""
import collections, csv, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); G = collections.OrderedDict(); P = collections.OrderedDict(); HOST = ('HD 143761', 'HD 210277', 'HD 186427'); T = []
for r in csv.DictReader(open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, 'out', 'v3_heldout_nights.csv'))):
    if r['published_ms'] and r['other_star_exposures'] == '0' and r['group'] in ('held-out', 'tuning'): G.setdefault((r['group'], r['star']), []).append((float(r['barycentric_kms']), float(r['rv_ms']) - float(r['published_ms']))); T.append(float(r['bjd_tdb']))
def line(X, Y, name):
    x, y = (np.concatenate([a - a.mean() for a in A]) for A in (X, Y)); k = len(x) - len(X) - 1; b = x @ y / (x @ x); e = np.sqrt((y - b * x) @ (y - b * x) / k / (x @ x)); print(f'{name}: {len(x)} nights, slope {b:+.3f} +- {e:.3f} ({b / e:+.1f} sigma)' + (f', range {np.ptp(x):.0f} km/s' if len(X) == 1 else ''))
for (g, s), R in G.items(): x, d = np.array(R).T; line([x], [d], f'{g} | {s}'); q = P.setdefault(('held-out, planet hosts' if s in HOST else 'held-out, six steady stars') if g == 'held-out' else 'tuning, four stars', ([], [])); q[0].append(x); q[1].append(d)
for k, (X, Y) in P.items(): line(X, Y, 'pooled | ' + k)
line(sum((p[0] for p in P.values()), []), sum((p[1] for p in P.values()), []), 'pooled | all thirteen'); y = [2000 + (t - 2451545) / 365.25 for t in (min(T), max(T))]; print(f'nights from {y[0]:.1f} to {y[1]:.1f}')
