"""Night velocities of a star folder against those of the frozen version 3 run (night.csv of core/run3.py) of the same exposures.
Usage: against_frozen.py FROZEN/night.csv OURS/night.csv"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from iodc.stages import read_csv
a, b = (read_csv(f) for f in sys.argv[1:3]); A = {x: i for i, x in enumerate(a['frames'])}; k = [(A[x], j) for j, x in enumerate(b['frames']) if x in A]; i, j = map(np.array, zip(*k))
print(f"nights: frozen {len(a['frames'])}, ours {len(b['frames'])}, same exposures {len(k)}")
for c, u in (('rv_ms', 'm/s'), ('err_ms', 'm/s'), ('bjd_tdb', 'd')): d = b[c][j] - a[c][i]; print(f'{c:8s} largest difference {np.abs(d).max():.6f} {u}, rms {np.sqrt(np.mean(d ** 2)):.6f}')
