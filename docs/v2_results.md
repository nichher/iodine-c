# Results of version 2

Kept as published with version 2.0.0. For version 3 see [v3_heldout.md](v3_heldout.md).

## What changed in version 2

Version 1 had a fault in the step that turns a detector image into a spectrum (the extraction). The star's light crosses one detector
pixel roughly every 95 pixels along the spectrum, and the v1 extraction let the measured brightness rise and fall by 1-2% with that
rhythm. That ripple was four to five times larger than the photon noise, and it limited every v1 result. Version 2 replaces the
extraction (`hires2/extract2.py`). Details are in `../CHANGELOG.md` and [v2_log.md](v2_log.md).

## Accuracy (version 2)

The test: our velocity of a night minus the published velocity of the same exposures (Teklu et al. 2025, A&A 702, A68), scatter over
nights, in m/s. Smaller is better. The published values are used for scoring only.

How the test was kept honest: the nights of each star were numbered by date. Odd nights ("tuning") were used to develop version 2.
Even nights ("sealed") were not fitted with the new extraction until the method had been written down with a checksum
([v2_freeze.md](v2_freeze.md)). The sealed nights were then scored once. Exceptions are listed in the freeze document; the main one is that
the old v1 numbers were made with all nights.

| star | sealed nights scored | v1 | **v2** | v2 on tuning nights (nights) |
|---|---|---|---|---|
| 55 Cnc | 14 | 8.8 | **4.8** | 4.7 (13) |
| HD 10700 (tau Ceti) | 11 | 6.3 | **4.0** | 3.6 (10) |
| HD 185144 (sigma Dra) | 10 | 3.4 | **3.4** | 2.6 (8) |
| HD 9407 | 5 | 4.5 | **2.4** | 1.7 (8) |
| all four, pooled | 40 | 6.6 | **4.0** | |
| three steady stars, pooled | 26 | 5.0 | **3.5** | |

Under 3 m/s on the sealed nights: HD 9407. Not under 3 m/s: HD 10700 (tau Ceti), HD 185144 (sigma Dra). The pooled value has a 68% range of 3.6-4.4 m/s (bootstrap over nights); v2 is better than v1 in 100% of the resamples.

Sealed nights that could not be scored (failed extraction, or no published value): 55 Cnc: 20091207; HD 10700 (tau Ceti): 20060903; HD 9407: 20091207, 20091231.

Known signals. The published velocities contain the planets, so they cancel in the difference above. As a direct check:
55 Cnc, 27 nights with published values: planet b amplitude 72.7 +- 3.2 m/s from our velocities, 71.8 +- 2.3 from the published velocities of the same nights (literature: 71.4); planet c 12.7 +- 2.6 against 12.5 +- 1.8. Slope of ours against published: 0.998 +- 0.018.

Injected signals. A 10 m/s sine wave was multiplied into real spectra and the full method was run again (`scripts/v2/inj_tune.py`):

    injection K=10 9407 tune (8 nights, NITER 2): slope 0.9515 +- 0.0374, rms of (recovered - injected) 0.57 m/s
    injection K=10 9407 tune model=refined (8 nights, NITER 2): slope 1.0023 +- 0.0327, rms of (recovered - injected) 0.44 m/s
    injection K=10 10700 tune (12 nights, NITER 2): slope 0.9484 +- 0.0147, rms of (recovered - injected) 0.47 m/s
    55 Cnc tuning nights, iteration 1: slope ours/published 1.0079 +- 0.0378 (n 13, published rms 55.9 m/s)
    55 Cnc tuning nights, iteration 2: slope ours/published 1.0160 +- 0.0236 (n 13, published rms 55.9 m/s)
    55 Cnc tuning nights, iteration 3: slope ours/published 1.0099 +- 0.0211 (n 13, published rms 55.9 m/s)
    injection K=10 10700 tune model=refined (12 nights, NITER 2): slope 0.9925 +- 0.0204, rms of (recovered - injected) 0.44 m/s
    injection K=10 9407 all model=refined (15 nights, NITER 2): slope 1.0059 +- 0.0099, rms of (recovered - injected) 0.24 m/s
    injection K=10 10700 all model=refined (23 nights, NITER 2): slope 0.9878 +- 0.0086, rms of (recovered - injected) 0.27 m/s

"slope" is recovered amplitude divided by injected amplitude; 1 is perfect. The result depends on how the signal is injected: made with
the model of the first template it comes back about 5% low; made with the model of the refined template it comes back at 1.00 within the
errors; and the real planets of 55 Cnc come back at full amplitude. Our reading is that the first form carries the errors of the first
template into the injected signal, but we cannot prove it, so treat amplitudes as uncertain by up to 5%.

