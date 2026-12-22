"""CPU and GPU must give the same velocities.  make check-sync  (or: python tests/check_sync.py --backends cpu,emu,cuda)

Runs the whole pipeline (starting values, limits, pixel rejection, both passes: all from iodc/settings.json) on a small fixed data set
with every backend named, and compares each with the versioned reference tests/ref/sync_v<N>.json:
  - chunk velocity within 0.1 m/s, night velocity within 0.01 m/s (the arithmetic is double precision in every iteration on every backend);
  - a chunk that differs by more and has nearly the same chi2 (relative difference < 1e-6) is reported as NEAR-EQUAL MINIMUM: the
    backends chose different solutions of equal quality. This is a failure (exit 2) unless --allow-flags is given, and is always listed;
  - exact equality of all parameters is reported too (the kernel is written so that it should hold).
Backends: cpu = src/iodk_cpu.c; emu = src/iodk_cuda.cu compiled for the CPU (no GPU needed); cuda = the same file on a GPU.
--write stores the reference from the first backend (do this only when the kernel or the settings change: bump IODK_VERSION).
Exit status: 0 in sync, 1 out of tolerance, 2 near-equal minima flagged, 3 reference does not belong to these settings/data."""
import argparse, hashlib, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
from iodc import core, data, pipeline, combine
TOL_CHUNK, TOL_NIGHT, NEAR = 0.1, 0.01, 1e-6


def load():
    z = np.load(os.path.join(HERE, 'ref', 'sync_data_v1.npz'))
    tem = data.Template(wave=z['twave'], flux=z['tflux'], w0=z['w0'], w1=z['w1'], order=z['order'], pix0=z['pix0'], bvc=0.0, voff=0.0)
    O = [data.Obs.from_arrays(f.copy(), e.copy(), z['wave'].copy(), jd, bvc) for f, e, jd, bvc in zip(z['flux'], z['err'], z['jd'], z['bvc'])]
    h = hashlib.sha256(); [h.update(np.ascontiguousarray(z[k]).tobytes()) for k in sorted(z.files)]
    return (z['awave'], z['aflux']), tem, O, h.hexdigest()[:16]


def run(backend, atlas, tem, O):
    core.BACKEND = backend; lib = core.klib(backend); t = time.time()
    F = pipeline.Fitter(atlas, tem, nthreads=1); R = [F(o) for o in O]
    V = np.array([r['vel'] - r['dv'] for r in R]); rv = combine.chunk_series(V, None)[0]
    return dict(backend=lib.iodk_backend().decode(), kernel=int(lib.iodk_version()), seconds=round(time.time() - t, 2), vel=V, chi2=np.array([r['chi2'] for r in R]),
                status=np.array([r['status'] for r in R]), night=rv, phash=hashlib.sha256(np.array([r['p'] for r in R]).tobytes()).hexdigest()[:16])


def main():
    a = argparse.ArgumentParser(); a.add_argument('--backends', default='cpu,emu'); a.add_argument('--write', action='store_true'); a.add_argument('--allow-flags', action='store_true')
    a = a.parse_args(); atlas, tem, O, dhash = load()
    shash = hashlib.sha256(json.dumps(pipeline.SETTINGS, sort_keys=True).encode()).hexdigest()[:16]; rc = 0; ref = None
    for b in a.backends.split(','):
        r = run(b, atlas, tem, O); f = os.path.join(HERE, 'ref', f"sync_v{r['kernel']}.json")
        if a.write and ref is None:
            json.dump(dict(kernel=r['kernel'], settings=shash, data=dhash, written_by=r['backend'], phash=r['phash'], vel=np.where(np.isfinite(r['vel']), r['vel'], None).tolist(),
                           chi2=np.where(np.isfinite(r['chi2']), r['chi2'], None).tolist(), status=r['status'].tolist(), night=r['night'].tolist()), open(f, 'w'))
            print('reference written:', f)
        if ref is None:
            ref = json.load(open(f))
            if ref['settings'] != shash or ref['data'] != dhash:
                print(f"REFERENCE MISMATCH: {f} was made with settings {ref['settings']} / data {ref['data']}, this run has {shash} / {dhash}"); return 3
            rv, rc2 = (np.array(ref[k], float) for k in ('vel', 'chi2'))
        d = np.abs(r['vel'] - rv); both = np.isfinite(r['vel']) & np.isfinite(rv); onesided = int((np.isfinite(r['vel']) != np.isfinite(rv)).sum())
        far = both & (d > TOL_CHUNK); near = far & (np.abs(r['chi2'] - rc2) <= NEAR * np.abs(rc2)); dn = np.abs(r['night'] - np.array(ref['night']))
        bad = int((far & ~near).sum()) + onesided + int((dn > TOL_NIGHT).sum()) + int((r['status'] != np.array(ref['status'])).sum())
        print(f"{r['backend']:20s} kernel v{r['kernel']}  {r['seconds']:6.2f} s  chunks {int(both.sum())}  max |dv| chunk {np.nanmax(np.where(both, d, 0)):.3g} m/s (tolerance {TOL_CHUNK}), "
              f"night {dn.max():.3g} m/s (tolerance {TOL_NIGHT}), near-equal minima flagged {int(near.sum())}, out of tolerance {bad}, "
              f"bit-identical parameters: {'yes' if r['phash'] == ref['phash'] else 'no'}")
        for n, c in zip(*np.nonzero(near)): print(f"   FLAG near-equal minimum: night {n} chunk {c}: {r['vel'][n, c]:.3f} vs reference {rv[n, c]:.3f} m/s, chi2 {r['chi2'][n, c]:.9g} vs {rc2[n, c]:.9g}")
        rc = max(rc, 1 if bad else 0, 2 if near.any() and not a.allow_flags and not bad else 0)
    print('IN SYNC' if rc == 0 else 'NOT IN SYNC (exit %d)' % rc); return rc


if __name__ == '__main__':
    sys.exit(main())
