# Files (schema 3.0)

All velocities are barycentric, in m/s. Times are BJD (TDB) of the middle of the exposure. An empty cell means: not measured.

`night.csv` (and `exposure.csv` with `--per-exposure`)

| column | meaning |
|---|---|
| `bjd_tdb` | time |
| `rv_ms` | barycentric velocity, average of the star subtracted |
| `err_ms` | error: sqrt((s x formal error)^2 + 1^2); s from random halves of the pieces of spectrum |
| `err_photon_ms` | part of the error from photon noise |
| `n_chunks` | usable pieces of spectrum (of 624) |
| `chi2` | median reduced chi-square of the pieces |
| `snr` | median signal-to-noise ratio per pixel |
| `flags` | see `iodc/flags.py`; none of them uses a velocity |
| `frames` | archive names of the exposures |
| `midpoint` | only `exposure.csv`: how the middle of the exposure was found (`flux-weighted`, `geometric`, `geometric-refused`) |

`activity.csv`: `bjd_tdb`, then value and error of `crx_ms`, `dlw_m2s2`, `halpha`, `s_index` (see [activity.md](activity.md)).

`chunks.npz`: arrays [night, piece] `velocity`, `weight`, `chi2`, `residual`, `iodine_depth`, `lsf_centre`, `lsf_width`, `lsf_skew`; per piece `offset`,
`scatter`, `wavelength`, `order`, `pixel`; per night `night`, `bjd_tdb`. The barycentric correction is not in `velocity`: these are shifts against the template.

`plan.json`: exposures chosen; `names_judged`: every target name with its number of exposures, median distance and verdict; `rejected`: what was left out and why.
`result.json`: `wide_search`: per night the shift of the star's lines against the expected velocity (m/s, good to about 0.1 km/s), the height of the correlation peak and the relative height of the next one; rules used (`science`), absolute velocity, error scale, how many nights have which kind of mid-time, checksums, versions.
`planets.json`: `planets` (period `P`, `K`, `e`, `Tc`, errors, `fap`, `cautions`); **use a planet only if `measured` is true**. `limits`: smallest
amplitude found in 90% of trials.
