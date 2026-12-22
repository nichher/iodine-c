"""The nights that x_all.py left when the shared disk fell below its 3.03 GB stop (other jobs filled it): same calls, same order,
stop at 2.2 GB instead. Usage: x_rest.py STAR:NIGHT ..."""
import sys, os, shutil, time, glob; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from hires2 import night2
from iodc import harness as H, v2
W = H.ROOT + '/work/'; log = open(H.ROOT + '/out/v2_x_all.log', 'a')
def say(m): print(m, flush=True); log.write(time.strftime('%FT%TZ ', time.gmtime()) + m + '\n'); log.flush()
for a in sorted(sys.argv[1:], key=lambda a: a.split(':')[1]):
    st, night = a.split(':'); p = [o.path for o in H.observations(st, extra=v2.EXTRA[st]) if o.night == night][0]
    if os.path.exists(W + f'x2/{st}/{st}_{night}_0.npz') or os.path.exists(W + f'x2/FAILED2_{st}_{night}'): continue
    if shutil.disk_usage('/').free < 2.2e9: say('STOP: disk below 2.2 GB'); break
    try: night2.process(st, night, p, W + f'x2/{st}/{st}_{night}_0.npz', W + 'x2tmp', H.HIRESRV, W + 'x2tmp/tap', nflat=10, log=lambda m: say('sealed ' + m), borrow=W + 'x2tmp/pflat_prev.npy')
    except Exception as e: say(f'FAILED sealed {st} {night}: {e!r}'[:300]); open(W + f'x2/FAILED2_{st}_{night}', 'w').write(repr(e))
    for f in glob.glob(W + f'x2tmp/pflat_{night}.npy'): os.replace(f, W + 'x2tmp/pflat_prev.npy')
    shutil.rmtree(W + f'x2tmp/raw/{night}', ignore_errors=True)
say('REST DONE')
