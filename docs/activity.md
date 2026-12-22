# Activity indicators: what can be trusted

Scripts: `scripts/v3/activity_table.py`, `scripts/v3/s_calibration.py`; numbers in `out/v3_activity.txt`.

| indicator | against published values of the same exposures | use |
|---|---|---|
| S index (Ca II H and K) | sigma Dra r = 0.95, 55 Cnc 0.93, tau Cet 0.46, HD 9407 0.48 (the last two hardly vary). On 38 nights not used for its one constant: ours / published 1.010, scatter 3.0% | good |
| H-alpha | sigma Dra r = 0.89, 55 Cnc 0.50, HD 9407 0.38, tau Cet -0.02 | good for active stars |
| line width (dLW) | nothing published to compare | a hint only |
| chromatic index | iodine covers 5050 to 6210 A only | weak: only strong effects show |

The S index uses the continuum at each line, interpolated between two side bands, because blue light is lost at the slit.
