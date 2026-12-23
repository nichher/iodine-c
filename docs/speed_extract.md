# Faster reading of raw frames

The extraction of a raw frame is about 9 times faster and gives the same numbers to the last bit. In a normal run the download is still most of the time,
so the whole run gets only 9 to 15% shorter (last section).

## Before and after

Intel Xeon 2.1 GHz (virtual, 2 cores), Python 3.13, numpy 2.5, scipy 1.18; one core; seconds, wall time = CPU time; frames in memory (`/dev/shm`), so no disk.
"Before" is version 3.0.0 on 13 frames; "after" is the mean of 16 frames (`scripts/v3/speed_extract.py`, `out/v3_speed_extract.txt`).

| one raw frame | before | after |
|---|---|---|
| extraction of 17 + 4 orders, with background and cosmic rays | 2.14 | 0.113 |
| iodine wavelength search | 0.52 | 0.033 |
| FITS reading, overscan, gain, flat | 0.13 | 0.053 |
| order tracing | 0.081 | 0.025 |
| Sun and Moon | 0.019 | 0.019 |
| background estimate | 0.012 | 0.010 |
| orders for the activity indices (tracing) | 0.011 | 0.009 |
| exposure meter, times, barycentric correction | 0.010 | 0.010 |
| the rest (checksum, header, signal to noise) | 0.044 | 0.028 |
| **sum** | **2.97** | **0.30** |

| one pixel flat from 10 quartz frames | before | after |
|---|---|---|
| running median and division | 2.06 | 0.13 |
| FITS reading, overscan, gain | 0.42 | 0.20 |
| **sum** | **2.56** | **0.34** |

| | before | after |
|---|---|---|
| peak memory, one process | 386 MB | 351 MB |
| seconds per frame, `--jobs 1` | 2.7 (Python code of this version) | 0.31 |
| seconds per frame, `--jobs 2` | 1.5 (Python code of this version) | 0.19 |

The activity indices themselves (H-alpha, S index) are computed later, from the stored spectra. The README of 3.0.0 gave 4.6 s per frame, measured with other jobs
running on the same machine; the 2.97 s here are from an idle one.

## What was done

- Work that was repeated or not needed: the file is opened once and not four times; the running medians, correlations and curve fits of the reference night
  are kept between frames; only those pairs of orders are correlated that the search looks at; the variance image, of which only "is it finite" was used, is not made.
- `src/ioex.c` (plain C, no new dependency; called from `iodc/fast.py`): overscan and flat, running median, block medians and tracing, extraction with profile and
  cosmic rays, one correlation.
- `hires2/extract2.py`, the frozen version 2 code, is unchanged and stays the reference. `IODC_EXTRACT=python` uses it. The C code does the same
  operations in the same order (sums in numpy's order, no fused multiply-add, no `-ffast-math`).
- Pixels that are not finite, or another number format in the file, are handed to the Python code where the C code does not cover them.

## Same results

| test | result |
|---|---|
| 18 frames, version 3.0.0 against this one: HD 9407 (6 through iodine, 2 without), HD 185144 (3), 55 Cnc (3), HD 10700 (1), hot stars (3), and one flat from 10 frames: flux, errors, wavelengths, traces, activity orders, quality numbers | every value identical |
| the same with `IODC_EXTRACT=python` | every value identical |
| HD 9407, 15 nights, two of them (20100925, 20100928) extracted again from the raw frames with each version, then all fitted | night velocities and errors identical (difference 0.0 m/s) |
| made-up frame through the C functions: gcc with and without `-march=native`, clang, and gcc for ARM (run in an emulator) | identical |
| files cut short or filled with zeros | same reaction as before |

`tests/test_fast.py` compares the two codes offline on a small made-up frame with cosmic rays, blank pixels and orders at the edge. No faster method that would
change the results was needed, so there is no such option.

## What it gives in a real run

An estimate, not a measured run: 60 nights of 3 exposures, a flat of 10 frames for each night, and a template (11 frames and a flat): 801 frames, 14.2 GB.

| seconds | before | after |
|---|---|---|
| download at 2.5 MB/s / 5 MB/s, one frame at a time | 5670 / 2840 | the same |
| extraction and flats, one core | 665 | 78 |
| fit, one core | 414 | 414 |
| **sum** | **6750 / 3920** | **6160 / 3330** (9% / 15% less) |

- With `--jobs 2` or more the frames were already extracted while the next one was being fetched, so there only the flats get shorter: about 2 minutes, 2 to 4%.
- With the raw frames already on the disk (`--raw`): 1080 -> 490 s, and the extraction alone is 8.5 times faster.

## Fewer downloads

Three quarters of the frames of such a run are quartz flats. Checked on 2026-12-22 and 23:

| idea | possible without changing results? |
|---|---|
| compressed downloads | no. The user guide does not mention them, and the server ignores `Accept-Encoding: gzip` (gzip would make a frame 0.54 times as large) |
| part of a file by `Range` | no, the server ignores the request and sends the whole file |
| stop reading after the green CCD | **yes, not done yet.** Flats and template frames use only the green CCD, which ends at byte 11.8 of 17.7 million. Closing the connection there saves 33% of these frames, 26% of the whole download above (3.6 GB; 24 or 12 minutes). It is still one request at a time, and less load for the archive. To be settled: with `--keep-raw` the whole file is needed, and the template keeps a checksum of the whole file |
| keep the flats | done already: 11 MB per night in the cache, used again by every star and every new run |
| share hot-star frames between stars of one night | yes, not done: their spectra (about 0.5 MB each) could be kept in the cache like the flats. It saves up to 6 frames for a star whose template night was used before; nothing for a single star |
| fewer than 10 flats per night, or one flat for several nights | no, this changes the velocities (other flats: 1 to 2 m/s, [defaults.md](defaults.md)) |
