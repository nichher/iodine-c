# v2 FREEZE

Written before any fit, residual, velocity or statistic of a sealed (even-numbered) night was computed with the v2 extraction.
(Known exceptions, all logged in v2_log.md and v2_plan.md: the sealed nights were part of the old v1 all-night numbers; one sealed night,
HD 10700 20091206, was used to validate the extraction by residual and chunk scatter only; extraction log lines of sealed nights
(S/N, flux ratio, order-match correlation) were read; the frame rule of Amendment 2 was derived from those log lines and one raw-frame look.)

## The frozen method
1. **Extraction** `hires2/extract2.py`, `hires2/night2.py`: aperture +-4.5 px with exact fractional pixel weights, background 5.5-8.5 px both
   sides, pixel flat from up to 10 quartz frames (borrowed from the previous processed night if fewer than 3 match), tracing on the science
   frame, cosmic rays 6 sigma. Wavelength plane from v1. Frame rule: a frame whose worst order-match correlation is < 0.8 is left out
   (time, barycentric velocity and published mean follow the remaining frames); a night with no frame left is a logged failure.
2. **Fit** `iodc/pipeline.py` with `iodc/settings.json` unchanged (two passes, 11-Gaussian LSF, flat weights, Chauvenet), shared kernel
   `src/iodk_kernel.h` version 1, backend `cpu`, double precision.
3. **Template** the star's original deconvolved template plus NITER = 2 joint iterations (`iodc/template.py` Stack, gain 1), leave-one-night-out
   as in `iodc/v2.py: chain_obs` (the night being measured is left out of both stacks; the intermediate full template has seen it at
   weight 1/N, a known small leak). All nights of the star are used (tuning and sealed), as written in v2_plan.md.
4. **Night velocity** `iodc/combine.py: chunk_series` with defaults (chunk offsets and weights from the chunk series of all nights of the star,
   no published value involved); barycentric correction with barycorrpy. A night with fewer than 300 chunk velocities is rejected (rule of gate 2).
5. One setting for all stars. Nothing is chosen per star.

## How NITER = 2 was chosen (tuning nights only, out/v2_scores.txt)
| iterations | 55 Cnc | HD 10700 | HD 185144 | HD 9407 | pooled | three steady stars |
|---|---|---|---|---|---|---|
| v1 extraction, v1 method | 8.29 | 10.67 | 4.02 | 4.44 | 7.71 | 7.40 |
| extract2, 1 (= v1 method) | 7.02 | 3.10 | 1.43 | 3.58 | 4.68 | 2.87 |
| extract2, 2 | 4.46 | 3.18 | 2.51 | 2.11 | 3.38 | 2.68 |
| extract2, 3 | 3.94 | 2.82 | 2.83 | 2.44 | 3.18 | 2.71 |
Rule written in advance (v2_plan.md): adopt a step if pooled d drops >= 5% and at most one star gets worse by > 5%. Step 1 -> 2: -28%, one star
worse (HD 185144): adopted. Step 2 -> 3: -6%, two stars worse (HD 185144 +13%, HD 9407 +16%): not adopted. Stopping rule (a) is met (2.68 < 3).
Honest caveats: 8 to 13 nights with published values per star, so the per-star numbers are uncertain by 20-25%; HD 185144 gets worse with
every iteration (its barycentric range is 8 km/s, so the stack cannot separate star, iodine and detector frames); "all three steady stars
under 3 m/s" holds at iteration 3 on the tuning nights but not at the adopted iteration 2 (HD 10700: 3.18).

## Injection on tuning nights before the freeze (out/v2_inject.txt)
K = 10 m/s sinusoid multiplied into the real spectra, full chain, compared with the same chain on the unchanged spectra:
INJECTION_LINES
The signal is injected as a model ratio. With the model of the first template the recovered amplitude is lower than with the model of the
refined template; the first template's errors are in the injected signal and the chain then removes them, so the first number is a lower
bound and the second is nearer to a true Doppler shift. Neither differs from 1 by more than its own error allows; the 2% target of the
plan cannot be resolved with 8-12 nights (errors 3-4%). The 5% requirement of the brief is met in both forms.

## What is run after the freeze, once each
1. `scripts/v2/sealed.py`: all nights, scored on the sealed nights; d = ours - published with the mean of the scored nights removed per star;
   rms per star, pooled, and pooled over the three steady stars; the v1 numbers of the same nights from out/gate2_*.txt (v1 extraction and
   method, leave-one-night-out). 55 Cnc is scored like the others (the published velocities contain the planets, so they cancel in d), and its
   planet amplitudes at the published periods are fitted from our velocities and from the published ones on the same nights.
   Whatever comes out is reported. Failed nights are listed, not repaired.
2. Injections on all nights, K = 2, 5, 10 m/s (`scripts/v2/inj_tune.py K STAR all`, both model forms where time allows).
Held-out stars of heldout.md: not run in this session (no new public nights were extracted); stated as not done.

## Manifest
MANIFEST
