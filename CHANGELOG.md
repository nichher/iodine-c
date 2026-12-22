# Changelog

## 2.0.0 (2026-12-22)

**Version 1 had a fault: its extraction left a ripple in the spectra.** The step that turns a detector image into a spectrum resampled
each detector row by linear interpolation and weighted it with a profile smoothed over 64 rows. Because the star's light crosses one
detector pixel about every 95 pixels along the spectrum, the extracted brightness rose and fell with that period: 2-4% peak to peak,
1.2-1.5% rms at a signal-to-noise ratio of 200. That is four to five times the photon noise. Every accuracy number published with
version 1 was measured on spectra with this ripple, and so were the v1 tests of where the night-to-night error comes from.

- New extraction (`hires2/`): fixed aperture with exact fractional pixel weights, background from both sides, own pixel flat, tracing on
  the science frame, cosmic-ray repair. Saturated frames are dropped by a fixed rule.
- Template improvement is run twice, each night measured with a template that never saw it (`iodc.v2.chain_obs`).
- One fitting kernel shared by the CPU and CUDA builds (`src/iodk_kernel.h`), `make check-sync`, versioned reference outputs, CI file.
- Accuracy was measured on nights set aside before development and scored once after the method was frozen (`docs/v2_freeze.md`).
  See the README for the numbers, including the ones that miss the target.
- The shared kernel is compiled without fused arithmetic so that CPU and GPU agree. It is slower than the v1 library
  (about 2.1 against 1.5 CPU seconds per star-night).

Not done: a score on stars never used in development; a timing on a real GPU.

## 1.0.0 (2026-12-21)

First version: C forward model and fit following pyodine, joint template stack, tests against pyodine. Affected by the extraction
ripple described above.
