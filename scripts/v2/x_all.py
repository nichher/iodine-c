"""Re-extract every star-night with extract2. Resumable (skips finished files), tuning nights first, stops when the disk is short.
Output: work/x2/STAR/STAR_NIGHT_0.fits.gz (flux, sigma, continuum as float32 values; wavelengths double)."""
import sys, os, shutil, time, glob; import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from hires2 import night2
from iodc import harness as H, v2
W = H.ROOT + '/work/'; jobs = {}
for which in ('tune', 'sealed'):
    for st in v2.STARS:
        for o in v2.nights(st, which)[0]: jobs.setdefault((which, o.night), []).append((st, o.path))
log = open(H.ROOT + '/out/v2_x_all.log', 'a')
def say(m): print(m, flush=True); log.write(time.strftime('%FT%TZ ', time.gmtime()) + m + '\n'); log.flush()
for (which, night), L in sorted(jobs.items(), key=lambda k: (k[0][0] != 'tune', k[0][1])):
    todo = [(st, p) for st, p in L if not os.path.exists(W + f'x2/{st}/{st}_{night}_0.npz') and not os.path.exists(W + f'x2/FAILED2_{st}_{night}')]
    if not todo: continue
    if shutil.disk_usage('/').free < 3.03e9: say('STOP: disk below 3.03 GB'); break
    for st, p in todo:
        try: night2.process(st, night, p, W + f'x2/{st}/{st}_{night}_0.npz', W + 'x2tmp', H.HIRESRV, W + 'x2tmp/tap', nflat=10, log=lambda m: say(which + ' ' + m), borrow=W + 'x2tmp/pflat_prev.npy')
        except Exception as e: say(f'FAILED {which} {st} {night}: {e!r}'[:300]); open(W + f'x2/FAILED2_{st}_{night}', 'w').write(repr(e))
    for f in glob.glob(W + f'x2tmp/pflat_{night}.npy'): os.replace(f, W + 'x2tmp/pflat_prev.npy')
    shutil.rmtree(W + f'x2tmp/raw/{night}', ignore_errors=True)
say('ALL DONE')
