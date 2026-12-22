# v2 plan (written 2026-12-22 before any v2 code or number)

Goal: lower the night-to-night error of the Keck/HIRES iodine velocities (target < 3 m/s on steady stars) and the CPU time, without absorbing planets.

## What the earlier (v1) numbers are
v1 scores (3.3 / 4.6 / 7.7 / 8.3 m/s for HD 185144 / 9407 / 10700 / 55 Cnc) were computed on ALL nights, and v1 settings were chosen
looking at all nights of the original 49-night set. They are therefore partly in-sample. The "sealed" nights below were part of those
aggregate v1 numbers; they have never been used to choose anything in v2.

## Split
Nights of each star in date order, numbered from 1 (enlarged sets: 55 Cnc 30, HD 10700 24, HD 185144 20, HD 9407 15).
- TUNING nights: odd numbers (15 / 12 / 10 / 8 = 45 nights). Every v2 choice is made on these only.
- SEALED nights: even numbers (15 / 12 / 10 / 7 = 44 nights). No v2 velocity, residual, template or statistic is computed from them
  until the freeze. Exception that is unavoidable and harmless: files are listed to count nights.
- During tuning, data-driven products (templates, chunk offsets/weights, LSF or detector maps) are learned from tuning nights only.

## Metric
Published velocities (Teklu et al. 2025, per exposure, averaged over the co-added frames) are used ONLY for scoring.
- Primary: d = our night velocity - published, per star mean removed; pooled rms over the four stars' tuning nights ("pooled d"), and per star.
  Leave-one-night-out wherever a product is learned from spectra (template, maps): night n is fitted with products that never saw night n.
  Chunk offsets/weights use the chunk velocities of all tuning nights (as v1; they never see published values).
- Secondary (no published values): half-split chunk noise (random halves of chunks, offset between halves removed), and formal error.
- Never: choosing chunks, weights, nights or settings per star from d. One setting for all stars.

## Adoption rule for an idea
Adopt if pooled d drops by >= 5% AND no more than one star gets worse by > 5% AND the injected-planet slope stays within 2% of 1.
Paired bootstrap over nights is reported (fraction of resamples with a gain). Ideas are tried in order of expected effect size
measured first on residuals (flux units) where possible. Everything tried goes in v2_log.md with numbers, failures included.

## Stopping rule
Stop tuning when (a) pooled d of the three steady stars < 3 m/s, or (b) three ideas in a row give < 5% each, or (c) the time budget
of this session is used. Then FREEZE (git tag v2-freeze) and run, once each:
1. Sealed run: v1-frozen and v2-frozen on all nights (products learned from all nights, leave-one-night-out), scored on the SEALED nights only.
2. Held-out stars of heldout.md (never used): needs new public nights; list prepared from metadata only, the coordinator's laptop runner
   processes them; one run, no changes afterwards.
3. Injected planets: K = 2, 5, 10 m/s sinusoids injected into the real spectra (model ratio per chunk, all nights of a star), full v2 chain
   including every learned product; pass = recovered K within 2 sigma of injected and slope within 2% of 1 (5% for K = 2).
A method that lowers scatter but fails 3 is rejected.

## Speed
Before: 1.5-1.7 CPU s per star-night (one thread). Measured with bench/bench.py on the same nights. A GPU kernel is tested here
only for equality with the CPU build of the same source; its speed is measured by the coordinator (gpu_pod/).

## Amendment 1 (2026-12-22 ~09:05Z, before any v2 velocity from re-extracted data)
Diagnosis on tuning nights found that the v1 extraction itself leaves a 1-2% ripple in the flux (see v2_log.md). The fix is a new
extraction from the raw public frames (hires2/extract2.py), validated on ONE tuning night (HD 10700, 20091206: residual 1.71% -> 0.89%
robust, chunk scatter 358 -> 201 m/s with the old template). The extraction code is now fixed and is run mechanically on all 89
star-nights (tuning nights first). For sealed nights only the extraction log line (S/N, flux ratio, order match) is read; no fit,
residual or velocity of a sealed night is computed before the freeze. Extraction parameters (aperture 4.5 px, background 5.5-8.5 px,
10 flats, CR 6 sigma) were chosen without any velocity and will not be changed after velocities are seen; if a change proves
necessary it is logged as a second look.
The sealed comparison becomes: v1 extraction + v1 method (the old numbers) against extract2 + frozen v2 method, same nights.

## Amendment 2 (2026-12-22 ~10:30Z, before any fit of a sealed night)
Four sealed HD 10700 nights (20050629, 20051119, 20051220, 20060903) failed order identification in extract2. Cause, found from the
extraction alone (scripts/v2/x_dbg.py, no fit): one of the three co-added frames is saturated (20051119: third frame, peak 120000 e-).
FRAME RULE, applied to every night of every star from now on: a frame whose worst order-match correlation is < 0.8 is left out of the
co-add; mid-time and barycentric velocity are recomputed from the remaining frames exactly as the v1 co-add did (median-flux weights,
DATE_BEG + EXPTIME/2), and the published value of the night is the mean over the remaining frames. A night fails only if no frame is left.
No tuning night is affected (every tuning frame passed 0.8). The rule uses no velocity.
