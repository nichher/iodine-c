"""Template iterations on the v2 extraction, tuning nights. Usage: x2_iter.py NITER [stars...]"""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from iodc import v2
v2.X2 = True; n = int(sys.argv[1]); stars = sys.argv[2:] or v2.STARS; R = {}
for st in stars: R[st] = v2.chain_iter(st, 'tune', 'x2', n); print(st, 'done', flush=True)
for k in range(1, n + 1): v2.table(f'extract2, template iteration {k}', {st: v2.score(st, 'tune', R[st][k]) for st in stars})
