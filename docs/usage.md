# Using iodine-c

## Install

    pip install .                 # needs gcc or clang; Python 3.10 or later, Linux or macOS, x86-64 or ARM
    iodine-c example              # an invented star, no network, about a minute

The example writes `iodine-c-example/EXAMPLESTAR/report.html`. It puts in a planet of 14.65 days and 60 m/s and prints what came back.
`IODC_PORTABLE=1 pip wheel .` builds a wheel for other machines of the same kind.

## One star

    iodine-c run "HD 9407" --dry-run          # what would be fetched, how long, how much disk
    iodine-c run "HD 9407" --nights 20        # 20 nights spread over all years

This finds the public exposures in the Keck Observatory Archive (no account), fetches them one at a time, extracts the spectra, makes the star's
template, fits every night, searches for periods and writes one folder:

| file | content |
|---|---|
| `report.html` | everything on one page; no request leaves the page |
| `night.csv` | one **barycentric** velocity per night (the motion of the Earth is removed) |
| `activity.csv` | signs of stellar activity on the same nights |
| `planets.json` | periods, orbits, warnings, detection limits |
| `profile.json` | the settings used and why; can be edited (`iodine-c profile --help`) |
| `chunks.npz`, `result.json`, `plan.json`, `log.txt` | pieces of spectrum, provenance, nights chosen and left out |

Columns: [schema.md](schema.md). Stopped or interrupted? Give the same command again: finished nights are kept.
A raw frame is deleted when its night is stored (`--keep-raw` keeps it). Every night needs its own flat field: 10 more frames to fetch per night (about 120 MB; only the part with the green CCD is fetched, or all 180 MB with `--keep-raw`),
and 11 MB kept in the cache (`~/.cache/iodine-c/work/flats_own`, safe to delete when no run is going on).

Name not found? Give the star by hand: `--ra --dec --pmra --pmdec --parallax --rv` (degrees J2000, mas/yr, mas, km/s).

## Many stars

    iodine-c batch stars.txt --nights all --jobs 6 --out results

`stars.txt` has one star per line: a name, or `name, ra, dec, pmra, pmdec, parallax, rv`. The outcome of every star is in `batch.csv`:
`ok`, `skipped` (the archive does not hold what is needed) or `failed`. A star that fails does not stop the others.

- `--jobs N` extracts N frames at the same time and uses N cores for the fit. Downloads stay one at a time for the whole machine.
  The number is cut to what fits into the memory (`--memory GB`); one job needs about 0.35 GB.
- `--raw DIR` uses raw frames named `<KOAID>.fits` that are there already. **They are deleted after use** unless `--keep-raw` is given.
- `IODC_EXTRACT=python` (environment variable) extracts with the Python reference code instead of the C code: same results, 9 times slower ([speed_extract.md](speed_extract.md)).
- `--quiet` prints counts only: no names, dates or velocities. All other output goes to `run.log`. Names are still in the folder names,
  in `batch.csv`, in `run.log` and in the cache folder.

**Neighbour stars.** Exposures more than 60 arcsec away, or with the name of another star, are left out. The log lists every name that was
judged, with the reason. If a good exposure is left out, let its name in: `--also "186408b"`. The rule and its limits: [defaults.md](defaults.md).

## Which rules

`--science v3.0` (default): the method that was frozen before the test on stars never used in development, with a safer choice of exposures, exposure lengths and
flat fields. `--science frozen`: exactly the rules of that test; its scores belong to these. `--science next`: further corrections, not
tested on such stars. What differs, and by how much: [defaults.md](defaults.md). Results made with different rules cannot be mixed in one folder: use another `--out`.

## What it cannot do

- Only Keck/HIRES, CCD mosaic (since August 2004), binning 3x1, the iodine set-up of the planet searches.
- The star needs exposures without iodine, with a hot star seen through iodine within 2 hours. Otherwise no template can be made. `--hot-hours 6` allows 6 hours,
  only through the same slit; not tested for accuracy: look at the width of the instrument profile in the log (usually about 3 px).
- At least 3 nights for velocities, 8 for a period search. Lines broader than about 50 km/s are refused.
- **A period that the data cover less than one and a half times is not usable.** The report then gives no period, amplitude or mass.
- Close binaries: shifts of more than about 10 km/s need `--science next`; the default marks such nights with `check_shift`. Two stars of similar brightness in one spectrum cannot be measured.
- Absolute velocities are good to a few hundred m/s only.
