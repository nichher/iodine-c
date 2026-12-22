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
- @CYG@
- Exposure lengths corrected (docs/defaults.md): pooled six 2.76 +- 0.24 instead of 2.79 +- 0.24.
- The night of the template matters by about 2 m/s. On three tuning stars, night velocities made with two templates differ by 2.1 to 2.3 m/s rms.
  The average of the two lowers d from 2.22 to 1.84 m/s, pooled. This is not in version 3; it has to pass a test of its own first.

## Version 2 and version 3

Same four tuning stars, same score (rms with N, the version 2 convention): pooled 3.86 m/s with version 2 (all nights), 2.48 with version 3; three
steady stars 3.27 and 1.98. These stars were used to develop version 3, so the comparison favours it. Version 2 was not run on the held-out stars.
(With N - 1, as in the tables above, version 3 has 2.55 +- 0.21 and 2.04 +- 0.21.) The held-out result, 2.79, is worse than the tuning result, 2.04, as usual.
