"""Real-signal check on the tuning nights of 55 Cnc: slope of our velocities against the published ones, by template iteration."""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import numpy as np, pickle
from iodc import v2
v2.X2 = True; st = '75732'; R = pickle.load(open(v2.W + f'x2_iter3_{st}_tune.pkl', 'rb'))
for k in R:
    S = v2.score(st, 'tune', R[k]); m = np.isfinite(S['truth']); x = S['truth'][m] - S['truth'][m].mean(); y = S['rv'][m] - S['rv'][m].mean(); sl = x @ y / (x @ x); r = y - sl * x
    print(f'55 Cnc tuning nights, iteration {k}: slope ours/published {sl:.4f} +- {np.std(r) / np.sqrt(x @ x) * np.sqrt(m.sum() / (m.sum() - 2)):.4f} (n {m.sum()}, published rms {np.std(x):.1f} m/s)')
