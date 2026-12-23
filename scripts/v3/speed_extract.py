"""Time per stage, peak memory and equality of the two extraction codes (IODC_EXTRACT=python and c) on real frames (docs/speed_extract.md).

  speed_extract.py FOLDER CACHE FRAMES FLATS [JOBS]     FRAMES, FLATS: exposure names (KOAID) separated by commas; the files FOLDER/<KOAID>.fits must be there
The frames must have been taken through the iodine cell. One core per job; nothing is fetched or deleted."""
import os, sys
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'); sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import pickle, resource, subprocess, tempfile, time
from collections import defaultdict
import numpy as np
from iodc import archive, fast, hires, jobs, nights, stages
from hires2 import extract2

T = defaultdict(lambda: [0, 0.0]); inner = []
STAGES = dict(_raw='FITS reading', electrons='overscan, gain, flat', _reduce='overscan, gain, flat', trace='order tracing', _order='extraction with cosmic rays', identify='iodine wavelength search', _xcorr='iodine wavelength search', _highpass='iodine wavelength search', _highpass_all='iodine wavelength search', dispersion='iodine wavelength search',
              activity_orders='activity orders (tracing)', _side_background='background estimate', times='exposure meter, times, barycentric', sky='Sun and Moon', pixel_flat='flat: running median and division')


def watch(mod, name):
    """Count the time spent in a function itself, without the watched functions it calls."""
    f = getattr(mod, name)
    def g(*a, **k):
        t = time.perf_counter(); inner.append(0.0)
        try: return f(*a, **k)
        finally:
            d = time.perf_counter() - t; s = T[STAGES[name]]; s[0] += 1; s[1] += d - inner.pop()
            if inner: inner[-1] += d
    setattr(mod, name, g)


def table(title, n, wall, cpu):
    print(f'{title}: wall {wall / n:.3f} s, CPU {cpu / n:.3f} s'); rest = wall - sum(v[1] for v in T.values())
    for k, v in sorted([*T.items(), ('the rest', (n, rest))], key=lambda x: -x[1][1]): print(f'    {k:38s}{v[1] / n:8.3f} s')
    T.clear()


def one(raw, cache, frames, flats, out):
    S = archive.resolve('HD 9407'); A = stages.atlas(cache); row = lambda k: dict(koaid=k, filehand=''); d = tempfile.mkdtemp(dir=os.path.dirname(out)); os.makedirs(d + '/flats_own'); f = lambda: nights._make_flat([row(k) for k in flats], '20000101_0', d, raw, True)
    pf = np.asarray(f(), np.float32).astype(float); nights._frame(row(frames[0]), pf, raw, S, A, None, True)      # once before the clock starts: imports, tables
    for m, k in [(hires, k) for k in STAGES if hasattr(hires, k)] + [(fast if fast.on() else extract2, 'pixel_flat')]: watch(m, k)
    t, c = time.perf_counter(), time.process_time(); R = [nights._frame(row(k), pf, raw, S, A, None, True) for k in frames]; table(f'one frame (mean of {len(frames)})', len(frames), time.perf_counter() - t, time.process_time() - c)
    t, c = time.perf_counter(), time.process_time(); f(); table(f'one flat from {len(flats)} frames', 1, time.perf_counter() - t, time.process_time() - c); print(f'peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.0f} MB'); pickle.dump([pf, R], open(out, 'wb'))


def equal(a, b):
    """(numbers compared, numbers that differ, largest relative difference)."""
    if isinstance(a, dict): a, b = [a[k] for k in a], [b[k] for k in a]
    if isinstance(a, (list, tuple)): r = [equal(x, y) for x, y in zip(a, b)] or [(0, 0, 0.0)]; return sum(x[0] for x in r), sum(x[1] for x in r), max(x[2] for x in r)
    x, y = np.asarray(a), np.asarray(b)
    if x.dtype.kind != 'f': return x.size, int((x != y).sum()), float(not np.array_equal(x, y))
    bad = (x != y) & ~(np.isnan(x) & np.isnan(y)); return x.size, int(bad.sum()), float(np.max(np.abs(x - y)[bad] / np.abs(x)[bad])) if bad.any() else 0.0


if __name__ == '__main__':
    raw, cache, frames, flats = sys.argv[1], sys.argv[2], sys.argv[3].split(','), sys.argv[4].split(',')
    if len(sys.argv) > 6: one(raw, cache, frames, flats, sys.argv[6]); sys.exit()
    with tempfile.TemporaryDirectory(dir='/dev/shm' if os.path.isdir('/dev/shm') else None) as d:
        for m in ('python', 'c'): print(f'--- IODC_EXTRACT={m}', flush=True); subprocess.run([sys.executable, os.path.abspath(__file__), *sys.argv[1:5], '1', os.path.join(d, m)], env={**os.environ, 'IODC_EXTRACT': m}, check=True)
        a, b = (pickle.load(open(os.path.join(d, m), 'rb')) for m in ('python', 'c')); print('--- values compared, different, largest relative difference: %d, %d, %.3g' % equal(a, b)); f = os.path.join(d, 'flat.npy'); np.save(f, b[0].astype(np.float32)); S = archive.resolve('HD 9407')
        for m in ('python', 'c'):
            for n in range(1, int(sys.argv[5]) + 1 if len(sys.argv) > 5 else 2):
                os.environ['IODC_EXTRACT'] = m; task = lambda F: [(dict(koaid=k, filehand=''), f, raw, S, stages.atlas_file(cache), None, True) for k in F]; list(jobs.frames(task(frames[:1] * 2 * n), n)); t = time.perf_counter(); list(jobs.frames(task(frames), n)); print(f'{m}, {n} job(s): {(time.perf_counter() - t) / len(frames):.3f} s per frame'); jobs.close()
