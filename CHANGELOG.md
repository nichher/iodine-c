# Changelog

## Not released yet

- The fit is about twice as fast (6.9 - 9.4 -> 3.5 - 4.5 CPU seconds per star-night, all passes, one core with AVX-512), with the same results to the last bit: `night.csv` is
  byte-identical on 40 nights of four stars. Portable builds (`IODC_PORTABLE=1`) do not gain. The CUDA build has not been run since (`docs/speed_fit.md`).
- Raw frames are extracted about 9 times faster (3.0 -> 0.3 s per frame, a flat field 2.6 -> 0.3 s; one core), with the same results to the last bit. The slow loops
  are now in C (`src/ioex.c`); `IODC_EXTRACT=python` uses the Python code. A whole run is still mostly download (`docs/speed_extract.md`).
- Fixed: with an old astropy (6.1, which Python 3.10 gets) blank pixels of a raw frame were read as zero counts instead of being left out.
- Flats and template frames are fetched only up to the end of the green CCD, the only one used there: 11.8 instead of 17.7 MB each, about a quarter less for a typical star. Whole files
  with `--keep-raw`. Same results. The template records the checksum of the part.
- A file that ends too early is fetched again or left out with a reason; before, one that ended before the green CCD stopped the program.
- `--hot-hours H`: use hot stars taken up to H hours (at most 12) from the template exposure, always through the same slit. Without it nothing changes, but the log now warns
  when the hot star went through another slit, and says how far away the nearest hot star with the same slit is when there is none.
- `--science next`: exposures with blank pixels on an order are used. A cosmic ray that overflows the counter leaves such pixels, and one of them on an order was enough to
  lose the exposure with "no continuous spectral orders". The longer the exposure, the more often this happens. The default rules still leave such exposures out, but now say why. Template exposures whose orders are smoothly tilted against the hot star (refraction, up to 5 pixels over the 16 orders) are used too. Folders
  made with an earlier `next` must be started again (`--fresh`).
- `--science next`: exposures whose end stamp comes a little late are no longer refused, and a wrong `EXPTIME` is corrected there too (`docs/midpoint.md`).
- Large velocity shifts are no longer lost in silence. The fit starts at the velocity expected from the Earth's motion and cannot find shifts of more than about 10 km/s, such as those of close
  binaries; it gave some wrong velocity without a word. Now the lines are also searched for over +-250 km/s by cross-correlation with the template. By default the velocities stay as they were, but a night
  where the two disagree gets the flag `check_shift` and a warning. With `--science next` the fit starts where the lines are, and if it cannot be trusted there is no velocity (`lost_shift`).

## 3.0.0 (2026-12-22)

New
- `iodine-c run "STAR"`: from the public Keck archive to barycentric velocities, activity indicators, a period search and one HTML report.
  `find`, `extract`, `fit`, `combine`, `planets`, `report`, `profile`, `example` do single steps. Every step can be interrupted.
- `iodine-c batch`: many stars. `--jobs`, `--memory`, `--raw`, `--max-raw-gb`, `--quiet`. Downloads stay one at a time.
- Raw frames are read without PypeIt; the iodine lines give the starting wavelengths. Star templates are made from public exposures.
- One velocity per exposure (`--per-exposure`), mid-times from the exposure meter, a profile with every setting and its reason.
- `pip install .`

Changed velocities
- New templates; a correction for air wavelengths; errors scaled per star (1 to 3) plus 1 m/s.
- A masked pixel holding NaN no longer spoils its piece of spectrum (same bits as before for finite data).
- The version 2 fit settings are still there: `--profile v2`.

Accuracy (`docs/v3_heldout.md`)
- Tested once on nine stars never used in development, with the rules frozen before: six steady stars 2.79 +- 0.24 m/s against published velocities (71 nights).
- One of three planet hosts failed: 16 Cyg B, 115 m/s, because exposures of 16 Cyg A were mixed in. HD 210277 b came out 8.6% high.

Changed after that test, now the default (`docs/defaults.md`; `--science frozen` switches them off; the default has had no held-out test itself)
- Exposures of other stars are left out by name, and beyond 60 arcsec; also for the template (16 Cyg B run again: 3.14 m/s, a second look). `--also NAME` lets a name in.
- `EXPTIME` is wrong in some headers; `ELAPTIME` is used there. Version 2 is affected too. The middle of an exposure can be off by up to 250 s (about 9 m/s).
- Every night uses its own flat field, or that of the nearest night. Before, it depended on the cache.

Known problems
- The night of the template changes night velocities by about 2 m/s, the night of the flat field by 1 to 2 m/s.
- The errors are slightly too small on average, and 1.7 times too small for 55 Cnc and HD 32147; the cause is not known.
- Two of three planet hosts show a weak slope against the barycentric velocity (+0.143 +- 0.048 and +0.086 +- 0.038 m/s per km/s); the ten steady and tuning stars do not.
  A slow drift within one season should not be trusted.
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
