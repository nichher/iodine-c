# GPU run: sync check, then timing

    sh gpu_pod/run.sh        # from the repository root, on a machine with an NVIDIA card, nvcc, gcc, python3 (numpy, scipy)

- The GPU fits one chunk per GPU thread with **the same source** as the CPU (`src/iodk_kernel.h`), in double precision throughout.
- `tests/check_sync.py` runs first: CPU, the CUDA source compiled for the CPU, and the card, each against `tests/ref/sync_v1.json`
  (chunk velocities within 0.1 m/s, night velocities within 0.01 m/s; near-equal minima are listed). The timing only runs if it passes.
- Memory: about 0.19 MiB of device memory per chunk (scratch 0.11, data and spline coefficients 0.08): 60000 chunks need about 11-12 GiB.
  Smaller cards work: the driver cuts the job into batches of 70% of the free memory.
- Time and cost: not measured yet. The whole script is expected to take a few minutes; on a card rented at 0.3-0.8 $/h that is well
  under the 4 $ cap. `result.txt` holds the output.
- Not a GPU-specific algorithm yet: each GPU thread runs the serial Levenberg-Marquardt of one chunk. If the measured speed is poor
  the next step is a batched Gauss-Newton across chunks inside one kernel launch per iteration; the sync check stays the gate.
