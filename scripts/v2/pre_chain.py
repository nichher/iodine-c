"""Compute (and cache) the frozen chain of one star on all its nights as soon as its extraction is complete. No scoring here:
scripts/v2/sealed.py reads the same cache. Waits until every night has either a spectrum or a failure marker."""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from iodc import v2, harness as H
v2.X2 = True; st = sys.argv[1]; X = H.ROOT + '/work/x2/'
while True:
    todo = [o.night for o in H.observations(st, extra=v2.EXTRA[st]) if not os.path.exists(X + f'{st}/{st}_{o.night}_0.npz') and not os.path.exists(X + f'FAILED2_{st}_{o.night}')]
    if not todo: break
    time.sleep(30)
O, s = v2.nights(st, 'all'); tem = H.template(st); v2.cached(f'chain{v2.NITER}_{st}_all', lambda: v2.chain_obs(O, tem, keep_first=True)); print(st, 'chain cached', len(O), 'nights', time.strftime('%FT%TZ', time.gmtime()), flush=True)
