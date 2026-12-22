# Changelog

## 3.0.0 (draft, not released)

New
- `iodine-c run "STAR"`: from the public Keck archive to barycentric velocities, activity indicators, a period search and one HTML report.
  `find`, `extract`, `fit`, `combine`, `planets`, `report`, `profile`, `example` do single steps. Every step can be interrupted.
- `iodine-c batch`: many stars. `--jobs`, `--memory`, `--raw`, `--max-raw-gb`, `--quiet`. Downloads stay one at a time.
- Raw frames are read without PypeIt; the iodine lines give the starting wavelengths. Star templates are made from public exposures.
- One velocity per exposure (`--per-exposure`), mid-times from the exposure meter, a profile with every setting and its reason.
- `pip install .`; tested on Python 3.13 and 3.14 (x86-64) and, under emulation, 3.12 (ARM).

Changed velocities (`--science v3.0`, the default)
- New templates; a correction for air wavelengths; errors scaled per star (1 to 3) plus 1 m/s.
- A masked pixel holding NaN no longer spoils its piece of spectrum (same bits as before for finite data).
- The version 2 fit settings are still there: `--profile v2`.

Found after the rules were frozen (only with `--science next`; the default raises a flag instead)
- `EXPTIME` is wrong in some headers; version 2 is affected too. The middle of an exposure can be off by up to 250 s (about 9 m/s).
- One exposure of another star (that companion) made the errors of all exposures of a star ten times too large (only with `--per-exposure`; fixed there in both).

- Exposures of a neighbour star could be mixed in (55 Cnc B, 3.1 and 1.6 m/s on two nights). Use `--radius 60`; `next` does so by itself.

Known problems
- The night of the pixel flat changes velocities by 1.35 m/s rms on HD 9407. The default rule for choosing it depends on the cache.
- The night of the template matters as much.
- The errors of 55 Cnc are too small by a factor of about 1.7; the cause is not known.
- The exposure-meter time could not be confirmed with velocities (`docs/midpoint.md`).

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
