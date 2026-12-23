# iodine-c

[![DOI](https://zenodo.org/badge/1506851300.svg)](https://doi.org/10.5281/zenodo.25547352) (version 3.0.0)

Radial velocities of stars from Keck/HIRES spectra taken through an iodine cell, written in C with a matching CUDA build and a small
Python wrapper. It starts from the raw frames in the public Keck archive and ends with one velocity per night.

The observation model follows [pyodine](https://gitlab.com/Heeren/pyodine) (Heeren et al. 2023). See `NOTICE` and "Credit" below.

**Status: research code, version 3.** Tested on bright stars against published velocities, on one instrument set-up. On stars it had never seen, its night
velocities differ from the published ones by 2.8 m/s (six steady stars), and one of three planet hosts failed. It has not been shown to match the Keck team's own pipeline.

## Quick start

    pip install .
    iodine-c example                      # an invented star, no network, about a minute
    iodine-c run "HD 9407" --nights 20    # from the archive to a report

`run` needs no account, no PypeIt and no arc lamps. It writes **barycentric** velocities (the motion of the Earth is removed), activity
indicators, a period search with warnings, and one HTML page. Interrupted? Give the same command again.
All commands and limits: [docs/usage.md](docs/usage.md). Files: [docs/schema.md](docs/schema.md).

## Accuracy

Nine stars never used in development were chosen, and the method and the score were written down, before the stars were run once. The score d is the
scatter of our night velocities minus the published ones of the same exposures (Teklu et al. 2025, A&A 702, A68). It contains the errors of both.
It cannot show an error that both share, because both start from the same exposures, so it is not the accuracy of either.

| steady star | nights | d (m/s) | d / our error bar |
|---|---|---|---|
| HD 221354 | 12 | 2.02 +- 0.43 | 0.90 |
| HD 12051 | 12 | 3.15 +- 0.67 | 1.26 |
| HD 51419 | 12 | 2.71 +- 0.58 | 0.79 |
| HD 32147 | 12 | 4.18 +- 0.89 | 1.72 |
| HD 122064 | 11 | 1.97 +- 0.44 | 0.84 |
| HD 4628 | 12 | 1.93 +- 0.41 | 0.91 |
| **all six, pooled** | 71 | **2.79 +- 0.24** | 1.12 |

| planet | nights | amplitude, ours (m/s) | published velocities, same nights | literature | outcome |
|---|---|---|---|---|---|
| rho CrB b | 20 | 66.35 +- 1.68 | 65.61 +- 1.23 | 67.3 | agrees |
| HD 210277 b | 20 | 42.25 +- 1.74 | 39.45 +- 1.01 | 38.9 | borderline, 8.6% high |
| 16 Cyg B b | 20 | 61.77 +- 52.93 | 52.33 +- 1.39 | 50.5 | **failed**, d = 115 m/s |

**What went wrong with 16 Cyg B:** 19 of its 62 exposures, and all those used for its template, were of the neighbour star 16 Cyg A. The default now leaves out
exposures of other stars. Run again with it, the same 20 nights give
d = 3.14 +- 0.51 m/s and an amplitude of 51.28 +- 1.36 m/s. That is a second look at a star whose failure led to the repair, not a passed test.

**These numbers belong to `--science frozen`.** The default differs in which exposures, exposure lengths and flat fields it uses. The effects were
measured, but the default has not had such a test itself: [docs/defaults.md](docs/defaults.md).

Known weaknesses:

- The error bars are slightly too small on average, and 1.7 times too small for HD 32147 and 55 Cnc. The cause is not known.
- The night from which a star's template is made changes the night velocities by about 2 m/s.
- The night of the flat field changes them by 1 to 2 m/s rms, one night by 4.5 m/s.
- The velocities may follow the Earth's motion for some stars. The ten steady and tuning stars show no such slope, but two planet hosts do, weakly (3.0 and 2.3 sigma,
  up to 5 m/s over a year). A slow drift seen within one season should not be trusted ([docs/v3_heldout.md](docs/v3_heldout.md)).

The four tuning stars, on which the method was developed, score 2.55 +- 0.21 m/s with version 3. In the convention of version 2 (N instead of N - 1), same stars:
3.86 with version 2, 2.48 with version 3. Version 2 was not run on the held-out stars. Everything, with the second looks: [docs/v3_heldout.md](docs/v3_heldout.md).
Version 2 results: [docs/v2_results.md](docs/v2_results.md).

## What changed in version 3

- One command from the name of a star to the report; many stars with `iodine-c batch`.
- Own reader for the raw frames; wavelengths from the iodine lines ([docs/design.md](docs/design.md)).
- Own star templates from public exposures.
- Exposures of neighbour stars are recognised and left out ([docs/defaults.md](docs/defaults.md)).
- Activity indicators ([docs/activity.md](docs/activity.md)), exposure-meter times ([docs/midpoint.md](docs/midpoint.md)), one velocity per exposure.
- New error bars, tested against published velocities.

**Example, 55 Cnc** (a tuning star), 39 nights from 2005 to 2018, one command (`out/v3_orbits.txt`; frozen rules with `--radius 60`). Planet b found without help:
period 14.6523 +- 0.0015 days, amplitude 74.3 +- 2.8 m/s (published: 14.6516 days, 71.37 m/s; Bourrier et al. 2018). With all published periods given: b 71.6 +- 1.1 m/s,
c 9.95 +- 1.11 (published 9.89). The slow signals of planet d and the magnetic cycle are not usable from these data: they cover less than 1.5 turns.

**Example, 51 Peg,** the first planet found around a star like the Sun: 74 nights from 2006 to 2023 in 71 minutes on a RockPro64, a small ARM board
(`out/v3_51peg.txt`; frozen rules with `--radius 60`). Period 4.23081 +- 0.00002 days, amplitude 55.2 +- 0.5 m/s (published: 4.2308 days, about 56 m/s).

## Speed (fit only, measured for version 2)

One CPU core, one star-night (624 pieces of spectrum, two fitting passes), same spectra for both codes:

| code | CPU seconds per star-night |
|---|---|
| pyodine (with speed fixes, `tests/pyodine_fixes.patch`) | 81 - 93 |
| iodine-c, shared CPU/GPU kernel (version 2 default) | 2.0 - 2.3 (about 40 times faster) |
| iodine-c, v1 library (`IODC_BACKEND=legacy`) | 1.3 - 1.7 (measured for version 1) |

Three nights (HD 10700, HD 185144, 55 Cnc), `bench/bench.py`, on a shared two-core machine under load. Version 3 fits every
night three times. Since then the fit has become about twice as fast with the same results to the last bit (version 3, all passes: 6.9 - 9.4 before, 3.5 - 4.5 CPU seconds
per star-night after; four stars, 40 nights: [docs/speed_fit.md](docs/speed_fit.md)). Its extraction adds about 0.3 s per raw frame on one core (3.0 s in version 3.0.0, same results to the last bit: [docs/speed_extract.md](docs/speed_extract.md)), and the download of the frames (18 MB each) takes longer than both.

The GPU build has been run once, on a rented NVIDIA RTX 3090 (24 GB, nvcc 12.4; host AMD EPYC 7H12). **It is not faster than the CPU.**

| build | pieces of spectrum per second (one fitting pass, 19 parameters) |
|---|---|
| CPU, one core | 721 |
| CPU, all cores of that host | 4840 |
| RTX 3090, 60000 pieces in one batch | 1753 |
| RTX 3090, 6000 pieces | 1010 |

These are the numbers of the code of that time; the CPU build is about twice as fast now, the GPU code is unchanged in its design. So the card did the work of about 2.4 CPU cores ([why, and what would help](docs/speed_fit.md)). The same check on that machine: CPU, CUDA source compiled for the CPU, and the card agree
to 3e-6 m/s per piece and 3e-7 m/s per night against the stored reference, and the card and the CPU of the same host are bit-identical.
Use the CPU build. The GPU build is kept because it is tested to give the same numbers, not because it is quick.

## CPU and GPU give the same numbers

Both builds compile the same fitting code (`src/iodk_kernel.h`), in double precision throughout. `make check-sync` runs a small fixed
data set through each build and compares with stored reference velocities (`tests/ref/`): 0.1 m/s per piece of spectrum, 0.01 m/s per
night. If two builds settle on different solutions of equal quality, that is listed and counted as a failure. The reference file is
versioned with the kernel, the settings and the data, and the check refuses to run against a reference that does not belong to them.
The CI job (`.github/workflows/ci.yml`) runs this on GitHub's free machines, using the CUDA source compiled for the CPU.

## Limits

- One set-up has been tried: Keck/HIRES since August 2004, middle detector, about 5000-6250 A.
- Each per-star number rests on 11 to 20 nights and is uncertain by 15-25%.
- All scored nights lie between 2004 and 2015. A step between distant epochs, or between different slits, has not been tested.
- Another star observed under the right name, or a neighbour within 20 arcsec under a free name, would not be noticed.
- An added signal of 10 m/s comes back at 0.98 to 1.01 of its size. That test uses the method's own model of the star, so it does not find every kind of error.
- Very bright exposures can saturate the detector. A saturated frame is dropped by a fixed rule; a night with no good frame is lost.
- Cosmic-ray hits smaller than about 8% of the local brightness are not caught by the extraction; the fit rejects most of them later.
- The iodine reference spectrum is a 1993 scan of the Keck cell.
- The line-spread function has 11 free parts and several equally good solutions; a single start does not always find the best one.

## Build for development

    make                    # gcc (or clang) with OpenMP; builds the CPU kernel, the CUDA source compiled for the CPU, and the v1 library
    make check-sync         # CPU and GPU path against the reference
    make test               # unit tests; those that need real spectra or pyodine are skipped
    make cuda               # optional: needs nvcc; then  make check-sync BACKENDS=cpu,emu,cuda

Python 3.10 or later. `-march=native` is used: build on the machine that runs the code, or set `IODC_PORTABLE=1`.

## From Python

    from iodc import data, pipeline, template, combine
    atlas = data.load_atlas('atlas.h5')              # iodine reference: wavelength_air, flux_normalized
    tem   = data.Template('star_template.h5')        # star template in pyodine's layout
    obs   = [data.Obs(f) for f in files]             # planes: flux, error, continuum, wavelength (orders x pixels)
    fit   = pipeline.Fitter(atlas, tem)
    R     = [fit(o) for o in obs]                    # velocities of every piece of every night
    rv, err = combine.chunk_series([r['vel'] - r['dv'] for r in R], None)[:2]      # one velocity per night

The version 2 method (two rounds of template improvement, each night measured with a template that never saw it) is
`iodc.v2.chain_obs(obs, tem)`. `tests/test_synthetic.py` is a complete example on invented data. One night from raw archive frames:
`hires2.night2.process(...)`; the loop over all nights is `scripts/v2/x_all.py`.

| path | content |
|---|---|
| `src/iodk_kernel.h`, `iodk_cpu.c`, `iodk_cuda.cu` | the fit, shared by CPU and GPU |
| `src/iodc.c` | v1 library: model, template stack |
| `iodc/` | wrapper, two-pass fit, template improvement, combination, barycentric correction, injection |
| `hires2/` | extraction of a spectrum from a frame |
| `extraction/` | versions 1 and 2 only: archive download, calibration (PypeIt), co-adding |
| `scripts/`, `out/`, `docs/` | the scripts, result files, plan, freeze and log behind the numbers above |
| `tests/`, `bench/`, `gpu_pod/` | tests, timing, one-command GPU run |

Data directory (`IODC_DATA`): `atlas/keck_i2_nso1993_003.h5`, `coadd/<HD number>/*.fits`, `templates/<HD number>_template.h5`,
`published/rv.tsv` (VizieR J/A+A/702/A68). No spectra are shipped; `extraction/` and `hires2/` fetch them from the archive.
The scripts in `scripts/v2/` are the ones that were run; `iodc/harness.py`, `iodc/combine.py` and `iodc/published.py` differ from the
frozen copies only in where they look for data, so their checksums differ from the freeze manifest.

## Credit

- **pyodine** (Heeren, Tronsgaard, Grundahl et al. 2023, A&A 674, A164; MIT licence). The observation model, the placement of the pieces,
  the starting values and the rejection rule follow its published source. `NOTICE` has its licence.
- **Keck Observatory Archive (KOA)**, operated by the W. M. Keck Observatory and the NASA Exoplanet Science Institute, under contract
  with NASA. All spectra are public archive data.
- **Published velocities**: Teklu et al. 2025, A&A 702, A68 (VizieR J/A+A/702/A68).
- **PypeIt** for the basic image processing and calibration in versions 1 and 2; **barycorrpy** for the barycentric correction; the **iodine atlas** is the
  1993 NSO scan of the Keck cell.

## AI assistance

Most of this code, its tests and this text were written by AI models (Anthropic's Claude) working under the direction of the
author, who set the goals and reviewed the results. No part has been reviewed by a specialist in precision radial velocities. Check the
method against your own data before relying on it; the test record in `docs/` is there so that you can.

## Licence

MIT (`LICENSE`). pyodine's MIT licence text is in `NOTICE`.
