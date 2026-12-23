# Speed of the fit (after 3.0.0)

Same results to the last bit, about half the CPU time. All times are CPU seconds on a two-core x86 machine with AVX-512 (Xeon, 2.1 GHz) that was busy with other
work, so they vary by up to a factor of 1.5 from run to run; old and new code were run in turn on the same spectra.

## Before and after

`do_combine` on extracted nights, default rules, one core; time in the fits, the template improvement and the line widths, all passes:

| star | nights | before, s per star-night | after | ratio |
|---|---|---|---|---|
| 55 Cnc | 10 | 7.0, 7.8 (two runs) | 3.5, 3.6 | 2.1 |
| HD 10700 | 12 | 6.9 | 3.8 | 1.8 |
| HD 185144 | 10 | 8.3 | 4.4 | 1.9 |
| HD 9407 | 8 | 9.4 | 4.5 | 2.1 |

`night.csv` and `activity.csv` are byte-identical and all arrays of `chunks.npz` are equal on these 40 nights, and on the 10 of 55 Cnc with `--science next` too.

The kernel alone (one pass, 3 nights of 55 Cnc, 12 calls, every output compared bit by bit), old build against new build with the same options:

| build | ratio |
|---|---|
| `-march=native`, AVX-512 | 2.0 - 2.3 |
| `-march=haswell` (AVX2) | 1.8 - 1.9 |
| `-march=x86-64` (`IODC_PORTABLE=1`) | 1.0, and 5 times slower than native before and after: `fma()` is a function call there |

ARM: same bits under qemu; the speed there has not been measured.

## Where the time went (3.0.0, 11-Gaussian fit, share of the kernel)

| part | share | calls per piece |
|---|---|---|
| convolutions: profile columns of the Jacobian | 25.5% | 228 |
| convolutions: velocity, depths, wavelengths | 12.8% | 114 |
| convolutions: model | 4.8% | 42 |
| instrument profile and its derivatives | 15.0% | 42 |
| splines of atlas and star | 12.7% | 85 |
| binning to pixels | 9.0% | 156 |
| normal equations, Cholesky | 9.3% | |
| spline coefficients (serial, also with many threads) | 2.6% (19.5% in the one-Gaussian fit) | 1 |

A piece needs 42 model evaluations and 23 Jacobians on average: 46% of the trial steps are refused.

## What changed

- A dot product with eight running sums waits for its own last addition most of the time. The convolutions, the normal equations and the Cholesky factor now do the same
  additions in the same order for each element, but for many elements side by side.
- Derivatives of the instrument profile are made only at accepted points.
- The spline interval of each sample is corrected from the last evaluation instead of searched.
- Spline coefficients are made by the thread that fits the piece. Scratch arrays start on cache lines.
- Less Python per fit; a quicker median.

The GPU, and the CUDA source compiled for the CPU, keep the plain loops (`IODK_VEC` in `src/iodk_kernel.h`). `tests/test_kernel.py` compares both on 90 invented
fits of nine shapes; `make check-sync` on the whole pipeline. The CUDA build itself has not been compiled or run since this change: there was no CUDA toolkit here.

## What was tried and left out: changes that alter velocities

The condition was more than 1.5 times faster and no night moved by more than 0.01 m/s. One pass, 10 nights of 55 Cnc, against the default:

| change | speed | largest night difference, m/s |
|---|---|---|
| `ftol` 1e-8 | 1.04 | 0.002 |
| `ftol` 1e-7 | 1.19 | 0.011 |
| `ftol` 1e-6 | 1.45 | 0.020 |
| `ftol` 1e-5 | 1.50 | 0.13 |
| second fit starts from the first (`warm`) | 0.99 | 0.77 |
| Jacobian rounded to single precision | at most about 1.3 (estimate from the shares above) | 0.004 |
| damping falls by 5 instead of 20 | 1.10 | 0.22 |
| first damping 1e-2, 1e-4 instead of 1e-3 | 0.94, 0.90 | 1.2, 1.3 |

None qualifies. The last rows say something about precision too: another path to the solution puts 10 to 16% of the pieces into another minimum more than 1 m/s away,
and the nights move by 0.5 m/s rms. That part of the error comes from the free 11-Gaussian profile, not from the light. (One star, one pass, no template improvement.)

## Why the RTX 3090 does the work of 2.4 cores, on paper

The run gave 1753 pieces/s. By our count a piece takes about 8.6 million floating-point operations, so that is under 3% of the card's double-precision peak (556 GFLOP/s,
1/64 of its single-precision rate). Likely reasons, none measured on a card:

1. One GPU thread fits one whole piece. Threads run in groups of 32 that wait for the slowest. Evaluations per piece have a median of 35 and a maximum of 200: the longest of
   32 needs 2.8 times the mean, of a block of 64 3.3 times.
2. Each thread has its own 87 kB of scratch in the card's main memory, one after the other. The 32 threads of a group therefore read 32 distant places at once, and each read of 8 bytes
   moves at least 32.
3. The double-precision peak is only that of about eight AVX-512 cores at 2.1 GHz.

What would change it: one *block* per piece, its threads sharing the 80 pixels; the scratch cut to what is needed (roughly 30 kB) and kept in the block's shared memory;
finished blocks take the next piece from a queue. Each pixel's sum stays in one thread, so the order of additions and the bits can stay. This is a rewrite of the driver and
of the loops. At the peak rate the card would do about 64000 pieces/s, and real code reaches a fraction of that; how much is unknown until it is run.
