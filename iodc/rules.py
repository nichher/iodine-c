"""Which rules turn raw frames into spectra and velocities.

  v3.0  (default) the rules frozen on 2026-12-22 before the test on stars never used in development. Every accuracy number of version 3 belongs to these.
  next  corrections found after the freeze (list below). They can change velocities and have not been scored on held-out stars.

With v3.0 the later checks still run, but only raise a flag (check_...); no velocity is changed or left out because of them.
What `next` does differently:
  1. exposure length: EXPTIME is wrong in 3% of the frames; ELAPTIME or the end stamp is used instead (middle of the exposure off by up to 250 s, 9 m/s)
  2. an exposure-meter reading more than 30% of the exposure away from its middle is not believed
  3. an order out of place or without its iodine lines is not used; a frame whose wavelength scale rests on fewer than 20 parts of the spectrum is refused
  4. a night or exposure whose pieces of spectrum contradict each other gives no velocity
  5. template: hot stars through the same slit only; narrow slits first; the first exposure night with an instrument profile under 4 px
  6. only exposures within 60 arcsec of the star (v3.0: 108 arcsec, which let in the companion star of 55 Cnc; --radius 60 does the same)
  7. overscan: the first column is used too (below 0.001 m/s)"""
import os

NAMES = ('v3.0', 'next')


def use(name):
    if name not in NAMES: raise ValueError(f"--science must be one of {', '.join(NAMES)}")
    os.environ['IODC_SCIENCE'] = name      # the environment, so that the jobs follow


def name(): return os.environ.get('IODC_SCIENCE', NAMES[0])


def frozen(): return name() == 'v3.0'
