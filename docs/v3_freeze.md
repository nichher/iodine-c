# iodine-c v3 CORE freeze (2026-12-22, written before any held-out spectrum was downloaded or looked at)

## What is frozen
One path for every star: `repo/scripts/v3/run3.py STAR.json OUTDIR --dates FILE --published NUMBER`.
1. Archive, extraction, template: the TOOLS code, commit 198c038a (copy in `tools_snapshot/`, unchanged): KOA anonymous; own raw reader; orders and starting
   wavelengths from the iodine lines; exposures more than 30 min apart are separate groups. Only the FIRST group of a date is used, its exposures added up.
   Template from iodine-free exposures of the star and hot stars through iodine on the same night (TOOLS `make_template`, its default order: the
   night with most light first, the first of four that works). No borrowed template (tested: fails).
2. Mid-times: exposure-meter flux-weighted mid-time where the header has it, geometric otherwise (kind recorded in the night file).
   Measured: the two differ by 0.005 m/s rms on HD 9407; the choice is by convention, not by score.
3. Fit: v2 chain (`iodc/v2.py: chain_obs`), free 11-Gaussian LSF per chunk, v2 settings file unchanged; template improvement rounds from the
   profile: 2 with >= 6 nights, 1 with 4-5, 0 below (guard only: all tuning and held-out lists have >= 12 dates). Leave-one-night-out, approximate (1/N).
4. Chunk combination: v2 rule (`combine.chunk_series`, weights from each chunk's scatter over the nights); a night needs >= 300 chunk velocities.
   Air-wavelength Doppler fix (fitted shift x (1 + lambda dn/dlambda)). Barycentric correction barycorrpy, DE430, coordinates at the epoch in the star file.
5. Errors: err = sqrt((scale x formal)^2 + 1.0^2) m/s; scale = half-split chunk noise (N-1) / median formal error, limited to 1..3, per star, from
   the spectra only. The floor 1.0 m/s is one number for all stars.
6. Kernel: `src/iodk_kernel.h` with the masked-NaN fix (bit-identical on finite data; check-sync passes).
Per-star part: the profile (`profile.json`) holds every setting and the measured quantity behind it. With the new templates no per-star rule beat one
setting for all on the tuning stars, so the measured per-star quantity is the error scale; the rest are guards.

## What the published velocities were used for (plainly)
On the four tuning stars (HD 185144, HD 10700, HD 9407, HD 75732) the scatter against the published velocities chose GLOBAL things: the TOOLS templates
instead of the old ones, two improvement rounds, the air fix, and NOT adopting held/smoothed LSF, photon-prior weights, leave-one-out weights.
Nothing per star was chosen from velocities. The held-out stars have chosen nothing: their lists were written from the catalogue before any spectrum.

## Tuning-star numbers with exactly this code (N-1; +- = rms / sqrt(2(N-1)))
| star | scored nights | d rms (m/s) | z rms | injected 10 m/s: slope |
|---|---|---|---|---|
| HD 185144 | 17 of 20 | 1.72 +- 0.30 | 0.72 | 0.978 +- 0.006 |
| HD 10700 | 21 of 23 | 2.19 +- 0.35 | 1.07 | 1.001 +- 0.007 |
| HD 9407, template 20100825 | 13 of 15 | 2.16 +- 0.44 | 0.81 | 0.994 +- 0.005 |
| HD 9407, default-rule template 20051122 (true end-to-end run) | 13 of 15 | 2.78 +- 0.57 | 1.21 | 1.007 +- 0.003 |
| HD 75732 (55 Cnc) | 27 of 30 | 3.29 +- 0.46 | 1.72 | 1.005 +- 0.003 |
Pooled four (first HD 9407 row): 2.55 +- 0.21 (78 nights); steady three 2.04 +- 0.21 (51 nights), 73% within 1 sigma, 98% within 2.
v2 on the same stars, all nights (N, not N-1): pooled 3.80, steady three 3.23.
The tuning nights of the first four rows were extracted by the TOOLS agent's own run (same code family, before the exposure-meter time was stored);
only the HD 9407 end-to-end row went through every step of run3.py from KOA.

## Known weak points, stated before the held-out run
- The template night matters: same frames of HD 9407, two template nights: night velocities differ by 2.3 m/s rms, d 2.16 against 2.78. Fit residuals
  do not tell the templates apart. The default rule picked the worse one for this star. Held-out results carry this lottery.
- 55 Cnc: errors too small by 1.7; d 3.3 m/s with chunk noise 1.6: a night-coherent error of ~3 m/s of unknown cause.
- d rises with S/N on the tuning stars (rho +0.37): open.
- The held-out nights span 2005-2014 (tuning: mostly 2009-2010); 12 dates per steady star; the chunk weights then come from 12 nights
  (subsets of 12 tuning nights: no loss seen, z 0.73-1.07).
- Exact leave-one-night-out differs from the approximate one by 0.37 m/s rms per night (HD 9407), score 1.73 against 1.80: not a flattering leak.
- Absolute velocities are not measured: every score removes the star's mean.

## PRESET SCORING RULE for the held-out stars (one run; `scripts/v3/heldout_run.sh`, then `scripts/v3/heldout_score.py`)
Stars and dates: `heldout/HD*.json`, `heldout/HD*.dates` (from catalogue metadata, `scripts/v3/mk_heldout.py`). Dates without a supported public
iodine exposure drop out. A night is rejected only for failed extraction or fewer than 300 chunk velocities, never for its velocity.
A star for which no template can be made, or with fewer than 3 scored nights, is reported as NO RESULT (not replaced).
- d = our night velocity - mean published velocity (RVcor, Teklu et al. 2025) of the same exposures that are in the catalogue; star mean removed.
- Steady stars HD 221354, HD 12051, HD 51419, HD 32147, HD 122064, HD 4628: d rms per star with N-1; pooled = sqrt(sum d^2 / sum (N-1));
  error rms / sqrt(2 dof). Also: our own rms, the published rms of the same nights, z = d / err (rms, share within 1 and 2 sigma).
  Gate written in heldout.md before any tuning: own rms < 3 m/s for HD 221354, HD 12051, HD 51419.
- Planet hosts HD 143761 (rho CrB b), HD 210277, HD 186427 (16 Cyg B): slope of ours against published; K from a Keplerian of fixed literature
  shape fitted to ours and to the published values of the same nights. Gate: K within 5% or 2 sigma of the literature value (67.3, 38.9, 50.5 m/s).
- Model injection of 10 m/s on the six steady stars: slope.
- Expectation written now: pooled steady d between 2 and 3 m/s; worse than 3.5 would mean the tuning numbers do not transfer.
Whatever comes out is reported. A second look after any change is reported as a second look.

## Not in v3 (measured, not adopted)
Held LSF from a median of parameters (6.41 against 3.80) or of shapes (4.46; with new templates 55 Cnc 3.92 against 3.56, HD 10700 1.82 against 2.23);
photon-prior weights (-2..-4%, below the 5% rule); leave-one-night-out weights, scatter floors; borrowed template (6.7 against 2.05); three rounds (not run).
Resampling injection (inject3): its slope moves from 1.12 to 0.97 with the assumed blur; not a test of the chain.
Full relativistic factor for the template offset: constant +1.73 m/s, 0.00007 m/s night to night; unchanged.

File hashes: `v3_freeze_hashes.txt` (sha256 1d9518c5288aeeabcf3eec251da08ce6055751dba907ea157c0151a84ec560fc). Frozen 2026-12-22T17:57:57Z.
