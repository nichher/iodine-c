# When was the middle of an exposure?

The barycentric correction changes by up to about 2 m/s per minute, so the middle of the light matters. The exposure meter of HIRES writes
`EXM0FWMP`. We take it as the flux-weighted middle in whole seconds from the start: it grows as 0.50 to 0.56 times the exposure time on four stars (3274 exposures).

**Test on velocities** (`scripts/v3/midpoint_test.py`; the rule was written before any velocity of these nights existed). One velocity per exposure with
half the exposure time as the middle. If the meter is right, velocities inside a night follow the predicted error with a slope b of 1; if the card means nothing, 0.

| readings | b | exposures, nights |
|---|---|---|
| accepted (within 30% of the middle) | 2.25 +- 0.88 | 58, 18 |
| with those further off, but inside the exposure | 1.77 +- 0.61 | 65, 18 |

**Outcome by the rule: undecided** (needed: within 2 sigma of 1 and more than 3 sigma from 0). The data lean towards the meter. It is used by convention.
There is no evidence that the readings more than 30% off are wrong; `--science next` refuses them only as a precaution. Readings outside the exposure are never used.
Every exposure says which value was used (`exposure.csv`; `midpoints` in `result.json`).

**A trap:** `EXPTIME` is wrong in some frames (0.66 s for an exposure of 329 s when the exposure meter ended it). On four stars it differs from `ELAPTIME` by
more than 1.5 s in 174 of 3674 exposures; the worst puts the middle 250 s off. The default uses `ELAPTIME` there and
sets the flag `time_corrected`; if the header contradicts itself, `EXPTIME` is kept with the flag `check_time`. `--science frozen` always keeps `EXPTIME`.
Often the contradiction is only an end stamp that comes 5 to 50 s late while `EXPTIME` and `ELAPTIME` agree. `--science next` accepts that, also corrects a wrong `EXPTIME`
when `ELAPTIME` is up to 15 s short of the end stamp, and refuses the exposure only if no length fits.
