# GPU run: sync check, then timing

    sh gpu_pod/run.sh        # from the repository root, on a machine with an NVIDIA card, nvcc, gcc, python3 (numpy, scipy)

- The GPU fits one chunk per GPU thread with **the same source** as the CPU (`src/iodk_kernel.h`), in double precision throughout.
- `tests/check_sync.py` runs first: CPU, the CUDA source compiled for the CPU, and the card, each against `tests/ref/sync_v1.json`
  (chunk velocities within 0.1 m/s, night velocities within 0.01 m/s; near-equal minima are listed). The timing only runs if it passes.
- Memory: about 0.19 MiB of device memory per chunk (scratch 0.11, data and spline coefficients 0.08): 60000 chunks need about 11-12 GiB.
  Smaller cards work: the driver cuts the job into batches of 70% of the free memory.
- **Measured once (RTX 3090, 2026-12-22): in sync, but not fast.** 1753 chunks/s on the card against 721 on one CPU core and 4840 on all
  64 cores of the host. First call costs about 3 s (context, allocation); after that about 0.5 ms per chunk.
- Why (worked out from the numbers, not profiled): every chunk needs about 30 model evaluations with derivatives for 19 parameters,
  all in double precision. Consumer NVIDIA cards run double precision at about 1/32 to 1/64 of their single-precision rate, so a
  3090 offers roughly what a few CPU cores offer, and the measured rate is close to that ceiling. One serial fit per GPU thread with
  0.1 MiB of scratch each also wastes the card (threads of a group wait for each other when their fits take different paths), but
  fixing that would not lift the double-precision ceiling.
- What a real gain would need: the search in single precision with only the last iterations in double. That is not what this code
  does (it is double throughout, which is why it agrees with the CPU to the bit). Single precision cannot hold wavelengths to 1 m/s
  (1 part in 3e8), so the model would have to be rewritten around offsets from the chunk centre; the 11-part line-spread function has
  several equally good solutions, and a single-precision search would often pick a different one than the CPU, which `make check-sync`
  counts as a failure. With about 5 of 30 evaluations still in double the best case is roughly 5 times, not 10. A data-centre card with
  full-rate double precision (A100, H100) should give several times the 3090 without any change; this has not been tried.
- Recommendation: **use the CPU build.** It scales with cores, and the fit is not the slow part of the pipeline anyway: extraction
  from raw frames takes 15-25 s per frame, the fit about 2 s per star-night on one core.
