"""Gate 1c: CPU seconds per star-night, C against the fixed pyodine (CPU recorded in work/ref/*.pkl on this machine).
Both do the same job: load, single-Gaussian pass, 11-Gaussian pass, Chauvenet refits. One thread.
usage: python -I bench/bench.py [repeats]"""
import glob, os, pickle, sys, time
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, R)
import numpy as np
from iodc import core, data, harness, pipeline
n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
for p in sorted(glob.glob(harness.HP + '/reference/*.pkl')):
    D = pickle.load(open(p, 'rb')); star = os.path.basename(p)[:-4]; F = pipeline.Fitter(harness.atlas(), harness.template(star), nthreads=1); T = []
    for _ in range(n):
        a = time.process_time(); o = data.Obs(D['file']); b = time.process_time(); r = F(o); T.append((b - a, time.process_time() - b))
    l, f = np.median(T, 0); print(f"{star:7s} pyodine {D['cpu']:5.1f} s   C load {l:.2f} + fit {f:.2f} = {l + f:.2f} s   ratio {D['cpu'] / (l + f):.0f}x   (vs the 97 s baseline: {97 / (l + f):.0f}x)")
