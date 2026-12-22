"""Injection: K m/s sinusoid (P = 14.6516 d) multiplied into the real extract2 spectra, full v2 chain (NITER iterations, LOO),
compared night by night with the same chain on the unchanged spectra. Usage: inj_tune.py K star [which] [first|refined]
The signal is multiplied in as model(v + dv) / model(v). "first": the model is the fit with the original template; "refined": the fit with the
template after the joint iterations (all nights). The two bracket the truth: the first template has errors that the chain then removes."""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import numpy as np, pickle, time
from iodc import v2, harness as H
v2.X2 = True; K = float(sys.argv[1]); st = sys.argv[2]; which = sys.argv[3] if len(sys.argv) > 3 else 'tune'; mode = sys.argv[4] if len(sys.argv) > 4 else 'first'
O, _ = v2.nights(st, which); tem = H.template(st); jd = np.array([o.jd for o in O]); v = K * np.sin(2 * np.pi * (jd - 2450000.0) / 14.6516 + 1.0)
L0, R1 = v2.cached(f'chain{v2.NITER}_{st}_{which}', lambda: v2.chain_obs(O, tem, keep_first=True))
if mode == 'first': L1 = v2.cached(f'inj{K:g}_chain{v2.NITER}_{st}_{which}', lambda: v2.chain_obs(v2.inject_obs(O, R1, tem, v), tem))
else:
    def run():
        T, R = v2.cached(f'fulltem{v2.NITER}_{st}_{which}', lambda: v2.full_template(O, tem, R1)); return v2.chain_obs(v2.inject_obs(O, R, T, v), tem)
    L1 = v2.cached(f'injref{K:g}_chain{v2.NITER}_{st}_{which}', run)
a, ea = v2.night_rv(L0); b, eb = v2.night_rv(L1); d = b - a; A = np.c_[v, np.ones_like(v)]; c, *_ = np.linalg.lstsq(A, d, rcond=None); r = d - A @ c
se = np.sqrt(r @ r / (len(v) - 2) / np.sum((v - v.mean()) ** 2))
line = f"{time.strftime('%FT%TZ', time.gmtime())} injection K={K:g} {st} {which} model={mode} ({len(O)} nights, NITER {v2.NITER}): slope {c[0]:.4f} +- {se:.4f}, rms of (recovered - injected) {np.std(d - v):.2f} m/s"
print(line, flush=True); open(H.ROOT + '/out/v2_inject.txt', 'a').write(line + '\n')
