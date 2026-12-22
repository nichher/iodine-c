# The held-out test of version 3

Nine stars that had never been used were chosen from the published catalogue (Teklu et al. 2025, A&A 702, A68), with their dates, before the method was
frozen. The method, the score and the expectation (2 to 3 m/s) were written down first ([v3_freeze.md](v3_freeze.md)). Then the stars were run once.
Original output: `out/v3_heldout_score.txt`. All velocities: `out/v3_heldout_nights.csv`. Compute the numbers again: `python scripts/v3/heldout_check.py`.

**This test was made with the frozen rules (`--science frozen`). The default rules choose the exposures more strictly; see [defaults.md](defaults.md).**

The score d is the scatter of (our night velocity - published velocity of the same exposures). It holds the errors of both, so it is not
the error of our velocities alone. z is that difference divided by our error bar: 1 if the error bars are right.

## Six steady stars

| star | nights | d (m/s) | z |
|---|---|---|---|
| HD 221354 | 12 | 2.02 +- 0.43 | 0.90 |
| HD 12051 | 12 | 3.15 +- 0.67 | 1.26 |
| HD 51419 | 12 | 2.71 +- 0.58 | 0.79 |
| HD 32147 | 12 | 4.18 +- 0.89 | 1.72 |
| HD 122064 | 11 | 1.97 +- 0.44 | 0.84 |
| HD 4628 | 12 | 1.93 +- 0.41 | 0.91 |
| **pooled** | 71 | **2.79 +- 0.24** | 1.12 |

61% of the nights lie within 1 error bar and 94% within 2 (expected: 68% and 95%), so the error bars are slightly too small on average. For HD 32147
they are 1.7 times too small, as for the tuning star 55 Cnc. The cause is not known.

An added signal of 10 m/s came back at 0.980 to 1.007 of its size.

### What this score cannot show

Both sets of velocities come from the same exposures. They share the star's own changes, the photon noise, the state of the instrument that night and the iodine cell.
An error that both have does not appear in d. The test finds faults of this program; it does not measure how true the velocities are.

A way to split the scatter (`python scripts/v3/shared_scatter.py`, `out/v3_shared_scatter.txt`; made after the score was known): on the six steady stars, pooled, our velocities
scatter by 2.47 m/s and the published ones, on the same nights, by 2.39 m/s. Their correlation is 0.34, which means a shared part of about 1.4 m/s, and
about 2.0 m/s that is ours alone and 1.9 m/s that is theirs alone. With 71 nights these parts are rough.

Two more points against ourselves: the weights of the pieces of spectrum are made from the same nights that are scored, which can lower d a little; and
the effect of the template night (about 2 m/s) is in none of the error bars.

## Three stars with a known planet

| star | nights | d (m/s) | amplitude K, ours | K, published velocities, same nights | K, literature | outcome |
|---|---|---|---|---|---|---|
| HD 143761 (rho CrB b) | 20 | 3.55 +- 0.58 | 66.35 +- 1.68 | 65.61 +- 1.23 | 67.3 | agrees |
| HD 210277 b | 20 | 3.70 +- 0.60 | 42.25 +- 1.74 | 39.45 +- 1.01 | 38.9 | borderline: 8.6% high, 1.9 of our error bars |
| HD 186427 (16 Cyg B b) | 20 | 115.08 +- 18.67 | 61.77 +- 52.93 | 52.33 +- 1.39 | 50.5 | **failed** |

The rule written before the test was "K within 5% or within 2 error bars". HD 210277 passes only by the second half. 16 Cyg B passes it on
paper, but only because its error bar is so large; we count it as a failure.

**Why 16 Cyg B failed.** The archive search took everything within 108 arcsec. 16 Cyg A is 39 arcsec away, and 19 of the 62 exposures, in 11 of the
20 nights, were of 16 Cyg A. The five exposures from which the star's template was made were of 16 Cyg A too. The quality checks did not notice:
the two stars are so alike that the pieces of spectrum agree with each other.

## Second looks (made after the score was known; not part of the test)

- 16 Cyg B, only the 9 nights without exposures of 16 Cyg A, nothing fitted again: 2.65 +- 0.66 m/s. The template was still that of 16 Cyg A.
- 16 Cyg B again with the default rules, from the raw frames, same 20 dates: 43 exposures, none of 16 Cyg A, also in the template. d 3.14 +- 0.51 m/s instead of 115.08;
  K 51.28 +- 1.36 (published velocities, same nights: 52.33 +- 1.39; literature 50.5). `out/v3_16cygb_default.txt`. This shows that the repair works on the case it was made for,
  no more than that
- Exposure lengths corrected (docs/defaults.md): pooled six 2.76 +- 0.24 instead of 2.79 +- 0.24.
- The night of the template matters by about 2 m/s. On three tuning stars, night velocities made with two templates differ by 2.1 to 2.3 m/s rms.
  The average of the two lowers d from 2.22 to 1.84 m/s, pooled. This is not in version 3; it has to pass a test of its own first.

## Do the velocities follow the motion of the Earth?

They must not: the true velocity of a star has nothing to do with the Earth's orbit, so a slope of (ours - published) against the barycentric velocity is
an error of the method. Looked at after the score was known (`scripts/v3/barycentric_slope.py`, `out/v3_barycentric_slope.txt`), in m/s per km/s:

| stars | nights | slope |
|---|---|---|
| six steady held-out stars | 71 | -0.002 +- 0.018 |
| four tuning stars | 77 | +0.001 +- 0.019 |
| HD 143761 (rho CrB) | 20 | +0.143 +- 0.048 |
| HD 210277 | 20 | +0.086 +- 0.038 |
| 16 Cyg B, clean nights | 9 | -0.127 +- 0.138 |
| all thirteen | 197 | +0.021 +- 0.012 |

No sign of it in the ten steady and tuning stars, each one within 1.1 sigma. **Two planet hosts show a weak slope** (3.0 and 2.3 sigma; up to 5 m/s over the
Earth's full swing). With thirteen stars, one of 3 sigma could still be chance, two are less likely to be. The cause is not known.

This test has a blind spot. The nights here are spread over years. A star observed within one season only sees a few km/s of the swing, and
drift in time and slope then look the same: HD 185144, with 9 km/s, allows any slope up to about 0.5. In other use we have seen a stronger drift of this kind in a star
observed in one season. **Do not trust a slow drift within one season, or one that follows the barycentric velocity.**

## Version 2 and version 3

Same four tuning stars, same score (rms with N, the version 2 convention): pooled 3.86 m/s with version 2 (all nights), 2.48 with version 3; three
steady stars 3.27 and 1.98. These stars were used to develop version 3, so the comparison favours it. Version 2 was not run on the held-out stars.
(With N - 1, as in the tables above, version 3 has 2.55 +- 0.21 and 2.04 +- 0.21.) The held-out result, 2.79, is worse than the tuning result, 2.04, as usual.
