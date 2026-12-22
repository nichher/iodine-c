"""Recovered planets against published orbits. Compares, chooses nothing.
55 Cnc: Bourrier et al. 2018, A&A 619, A1, table 3 (the errors there are not used).
Usage: published_orbits.py STARFOLDER"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from iodc import planets as P, stages
PUB = {'HD75732': dict(b=(14.6516, 71.37), c=(44.3989, 9.89), f=(259.88, 5.14), e=(0.73654737, 6.02), d=(5574.2, 38.6), cycle=(3822.4, 15.2))}
d = sys.argv[1].rstrip('/'); N = stages.read_csv(d + '/night.csv'); k = np.isfinite(N['rv_ms']); t, v, e = (N[c][k] for c in ('bjd_tdb', 'rv_ms', 'err_ms')); R = json.load(open(d + '/planets.json')); pub = PUB[os.path.basename(d)]; T = np.ptp(t)
print(f'{os.path.basename(d)}: {len(t)} nights over {T:.0f} days; rules {json.load(open(d + "/result.json")).get("science")}'); print('blind search:')
for q in R['planets']:
    n = min(pub, key=lambda x: abs(np.log(pub[x][0] / q['P'])))
    if not q['measured']: print(f"  slow change: not usable (data cover {T / q['P']:.1f} turns of the best fit)"); continue
    print(f"  P {q['P']:.4f} +- {q['P_err']:.4f} d, K {q['K']:.2f} +- {q['K_err']:.2f} m/s, fap {q['fap']:.2g} | nearest published: {n}, P {pub[n][0]}, K {pub[n][1]} | dP {(q['P'] - pub[n][0]) / q['P_err']:+.1f} sigma, dK {(q['K'] - pub[n][1]) / q['K_err']:+.1f} sigma, K ratio {q['K'] / pub[n][1]:.3f}")
F = P.fit(t, v, e, [x[0] for x in pub.values()], fixed_period=True); print(f'not blind: circular orbits at all published periods, amplitudes only (rms left {F["rms"]:.2f} m/s, extra scatter {F["jitter"]:.2f})')
for n, q in zip(pub, F['planets']): print(f"  {n}: K {q['K']:.2f} +- {q['K_err']:.2f}, published {pub[n][1]}" + ('   (not usable: the data cover less than 1.5 turns)' if not P.covered(pub[n][0], t) else ''))
