"""Timing of one batched fit on each backend (after the sync check). The chunks of the fixed test data set are repeated to the wanted
number so that the work per chunk is realistic and identical for every backend; the results of the backends are compared again.
    python bench/gpu_bench.py --backends cpu,cuda --chunks 60000 --threads 0"""
import argparse, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'tests'))
from iodc import core, data, pipeline
import check_sync
a = argparse.ArgumentParser(); a.add_argument('--backends', default='cpu,emu'); a.add_argument('--chunks', type=int, default=5000); a.add_argument('--threads', type=int, default=0)
a = a.parse_args(); atlas, tem, O, _ = check_sync.load()
# starting values exactly as the pipeline's second pass would get them: run the pipeline once on the CPU and reuse its pass-1 inputs
core.BACKEND = 'cpu'; F = pipeline.Fitter(atlas, tem, nthreads=1); r = F(O[0]); ch = data.Chunks(O[0], tem); g = np.flatnonzero(ch.ok)
m = F.m1; ls = pipeline.lsf_start(m, 4.0); p0 = r['p'][g].copy(); p0[:, core.LSF:] = ls; p0[:, core.VEL] += 30.0; p0 = pipeline.quant(p0)
rep = int(np.ceil(a.chunks / len(g))); idx = np.tile(np.arange(len(g)), rep)[:a.chunks]
flux = ch.flux[g][idx]; tw, tf = tem.wave[g][idx], tem.flux[g][idx]; p = p0[idx]; vary = np.ones(p.shape, bool); vary[:, core.W2] = vary[:, core.C2] = False
lo = np.full(p.shape, -np.inf); hi = np.full(p.shape, np.inf); lo[:, core.IOD] = 0.1; lo[:, core.LSF:], hi[:, core.LSF:] = ls - abs(ls) - .3, ls + abs(ls) + .3
nws = 8 * (17 * 401 + 13 * 81 + 33 * 81 + 6 * 81 + 11 + 5 * 80 + 19 * 80 + 2 * 361 + 8 * 19 + 16 + 3 * 80 + 5 * tw.shape[1] + 6 * 19 + 81 + 4 * 1024)
print(f'{a.chunks} chunks ({a.chunks / 624:.0f} star-nights of 624 chunks), 19 parameters each; device memory needed about {a.chunks * nws / 2 ** 30:.2f} GiB (the driver splits into batches that fit)')
ref = None
for b in a.backends.split(','):
    cs = core.ChunkSet(m, flux, None, tw, tf); t = time.time(); c = time.process_time()
    q = cs.fit(p, vary, lo, hi, nthreads=a.threads, backend=b); t = time.time() - t; c = time.process_time() - c
    line = f"{core.klib(b).iodk_backend().decode():20s} wall {t:8.2f} s  host CPU {c:8.2f} s  {a.chunks / t:9.0f} chunks/s = {t / (a.chunks / 624):.4f} s per star-night (one pass), mean model evaluations {q['neval'].mean():.1f}"
    if ref is None: ref = q
    else: line += f"; against {a.backends.split(',')[0]}: max |dv| {np.nanmax(np.abs(q['p'][:, 0] - ref['p'][:, 0])):.3g} m/s, bit-identical {np.array_equal(q['p'], ref['p'], equal_nan=True)}"
    print(line, flush=True)
