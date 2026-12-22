# v2 log: every idea tried, with numbers (failures included)
Scores: d = ours - published, rms in m/s, tuning (odd) nights only unless marked SEALED. v1 = frozen v1 setting.

## 0. Reference: v1 frozen setting on the tuning nights (leave-one-night-out template)
d rms: 55 Cnc 8.29, HD 10700 10.67, HD 185144 4.02, HD 9407 4.44; pooled 7.71 m/s. Half-split chunk noise 7.6 / 6.2 / 7.2 / 5.7; formal 4.8 / 3.6 / 2.7 / 2.6.

## 1. Diagnosis: where do the fit residuals repeat? (scripts/v2/diag_frames.py, diag_var.py, diag_smooth.py, diag_wiggle.py)
- Residuals (data/model - 1) on tuning nights: 1.0-2.2% rms, against 0.26-0.32% expected from the extraction errors.
- Repeatable part (covariance of two random halves of the nights): detector-pixel frame 0.27-0.48%, iodine-wavelength frame 0.24-0.51%,
  star frame 0.2-1.7% (HD 185144 cannot separate the frames: its barycentric range is small). Between different stars the pixel-frame
  pattern repeats at 0.28-0.39%, the iodine-frame pattern at 0.15-0.36%.
- The largest part, 0.9-1.3% in every star, repeats in NO frame. It is smooth: in chunks without rejected pixels 35-40% of the residual
  power is at periods > 40 px and 60-70% at periods > 16 px; only 10-20% is at the scale of spectral lines (< 8 px).
- Separately there are spikes a few pixels wide (up to 15% in an 8-px mean).
=> a night-variable, smooth flux error. Not template, not atlas, not LSF.

## 2. ROOT CAUSE: the v1 extraction ripples (scripts/v2/x_boxtest.py)
One raw tau Ceti frame (HI.20091206.34076, public KOA): the v1 "optimal" flux divided by a plain sum over the same pixels shows a periodic
ripple, -2.7% to +0.7%, period ~95 px, rms 1.2% (order 66) and 1.5% (order 62) at S/N 200. The star's trace moves 43-46 binned pixels
across the 4076-px order, i.e. crosses one pixel every ~95 px: the v1 code resampled each row by linear interpolation at fractional
positions and used a profile smoothed over 64 rows, so the flux depended on the sub-pixel phase of the trace.
This error is 4-5 times the photon noise and explains item 1. All v1 numbers (and the eight null night-term hypotheses) were measured on
spectra with this ripple.

## 3. FIX: flux-conserving extraction (hires2/extract2.py, hires2/night2.py) - ADOPTED
Fixed aperture (+-4.5 px) around a smooth trace with exact fractional pixel weights, background from both sides (5.5-8.5 px), own pixel flat
from 10 quartz frames (sum divided by itself smoothed along the dispersion), tracing on the science frame, cosmic rays found against a
super-sampled profile and repaired. Wavelength plane and mid-times are taken unchanged from v1. Validated first on one night
(HD 10700 20091206, old template, no published value used): residual 1.71% -> 0.89% (robust), chunk scatter 358 -> 201 m/s, S/N 358 -> 430.
NOTE: that night turned out to be an even (sealed) night of HD 10700; only its residual and chunk scatter were looked at, never its
difference from the published velocity.
Two tuning nights (20091224, 20110420) had fewer than 3 matching flats: the pixel flat of the previous processed night is used (logged).
Result with the v1 METHOD unchanged (old template + one leave-one-night-out stack), tuning nights:
| star | v1 extraction | extract2 | half-split noise v1 -> extract2 |
|---|---|---|---|
| HD 10700 | 10.67 | **3.10** | 6.2 -> 3.5 |
| HD 9407 | 4.44 | **3.58** | 5.7 -> 3.7 |
(55 Cnc and HD 185144: below, when their nights are extracted.)

## 1b. Software mitigation without re-extraction (scripts/v2/idea1.py: spikes masked, smooth data/model ratio divided out per order)
Started before the root cause was known; first variant finished (cache work/v2/i1_spikes_smooth8_*), superseded by item 3; scored below for the record.
Score (v1 extraction, tuning nights): 55 Cnc 7.87, HD 10700 8.69, HD 185144 4.16, HD 9407 3.87; pooled 6.83 against 7.71 (-11%; better in 87% of
night-bootstrap resamples). A real but small gain; NOT adopted, because the re-extraction removes the cause (HD 10700: 3.10 instead of 8.69).

## 4. Template iterations on the extract2 spectra (scripts/v2/x2_iter.py; tuning nights, approximate leave-one-night-out)
| iterations | 55 Cnc | HD 10700 | HD 185144 | HD 9407 | pooled | three steady stars |
|---|---|---|---|---|---|---|
| 1 (= v1 method) | 7.02 | 3.10 | 1.43 | 3.58 | 4.68 | 2.87 |
| 2 | 4.46 | 3.18 | 2.51 | 2.11 | 3.38 | 2.68 |
| 3 | 3.94 | 2.82 | 2.83 | 2.44 | 3.18 | 2.71 |
Adoption rule: 1 -> 2 adopted (-28%, one star worse); 2 -> 3 NOT adopted (-6%, but two stars worse by more than 5%). NITER = 2.
Not hidden: HD 185144 gets worse with every iteration (1.43 -> 2.51 -> 2.83; one night moves from +3.0 to +6.7 m/s). Its barycentric
range is only 8 km/s. No star-specific rule was made from this. With 8-13 scored nights per star, differences of 0.3-0.5 m/s are noise.

## 5. Injection on tuning nights (scripts/v2/inj_tune.py, inj_diag.py, slope55.py; out/v2_inject.txt)
K = 10 m/s, P = 14.65 d, multiplied into the real spectra as model(v + dv) / model(v) per chunk; full chain; slope of
(injected run - plain run) against the injected values.
- Model of the FIRST template: HD 9407 0.952 +- 0.037, HD 10700 0.948 +- 0.015. Five per cent low, and for HD 10700 significantly so.
- Without any template iteration the same injection gives 1.022 (HD 9407): the loss appears with the iterations.
- Model of the REFINED template: HD 9407 1.002 +- 0.033, HD 10700 0.993 +- 0.020.
- Real signal: 55 Cnc tuning nights, slope of our velocities against the published ones 1.008 +- 0.038 / 1.016 +- 0.024 / 1.010 +- 0.021
  after 1 / 2 / 3 iterations. No loss of the real 56 m/s (rms) signal.
Reading: an injection made with the first template's model contains that template's errors (shifted); the iterations correct the
template, and the corrected template no longer matches those shifted errors, so about 5% of the injected signal is not found again.
A real Doppler shift does not have this problem. This is an explanation that fits three measurements, not a proof. The plan's 2%
criterion cannot be resolved by this test; the brief's 5% is met in the refined form and at the edge in the first form.

## 6. Saturated frames (Amendment 2 of the plan; scripts/v2/x_dbg.py)
Four sealed HD 10700 nights failed order identification. Looked at the extraction only: in 20051119 the third co-added frame is
saturated (peak 120000 e-, red orders correlate 0.33-0.72 with the v1 spectrum). Frame rule added before any sealed fit: frames below
0.8 are dropped, times and published means follow. Result: 20050629, 20051119, 20051220 recovered with 2 of 3 frames; 20060903 fails
in every frame (best 0.77) and stays a logged failure. Note for faint stars: the 0.8 threshold was set on bright stars; a noisy single
frame can fall below it without being damaged.
- A cosmic-ray limit found while writing tests/test_extract2.py: the repair runs two passes, so a hit that adds 50% to a row leaves 4%;
  hits below about 8% of the local flux are not flagged at S/N > 300. The extraction is frozen; the fit's pixel rejection handles the rest.

## 7. THE SEALED RUN (one run, 2026-12-22 ~12:35Z, out/v2_sealed.json, scripts/v2/sealed.py; frozen 10:59:32Z)
d rms on the sealed (even) nights, m/s; v1 = v1 extraction and method on the same nights.
| star | nights scored | v1 | v2 | v2 on tuning nights in the same run |
|---|---|---|---|---|
| 55 Cnc | 14 | 8.83 | 4.85 | 4.70 |
| HD 10700 | 11 | 6.34 | 3.99 | 3.59 |
| HD 185144 | 10 | 3.40 | 3.38 | 2.58 |
| HD 9407 | 5 | 4.52 | 2.36 | 1.71 |
| pooled | 40 | 6.62 | 4.02 (68% range 3.60-4.39) | |
| three steady stars | 26 | 5.04 | 3.49 | |
The target (under 3 m/s on every steady star) is NOT met on the sealed nights: HD 10700 4.0, HD 185144 3.4; only HD 9407 (5 nights) is below.
v2 is better than v1 in every bootstrap resample, but for HD 185144 there is no gain at all. Sealed nights score worse than the tuning
nights on every star (4.02 against about 3.4 pooled): the tuning numbers were optimistic, as expected for numbers that choices were made on.
55 Cnc, 27 nights with published values: K_b 72.7 +- 3.2 m/s from ours, 71.8 +- 2.3 from the published values of the same nights;
K_c 12.7 +- 2.6 against 12.5 +- 1.8; slope ours against published 0.998 +- 0.018. No compression of the real signal.
Not scored: HD 10700 20060903 (failed extraction, saturated in every frame); 55 Cnc 20091207, HD 9407 20091207 and 20091231 (no published value).
Extraction: 88 of 89 star-nights. x_all.py was killed once by the machine's memory limit and stopped once by a full disk; both times the
night in progress was redone (files are written under a temporary name and renamed), and all files were checked before scoring.
