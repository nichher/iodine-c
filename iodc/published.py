"""Published Keck/HIRES velocities (Teklu et al. 2025, A&A 702, A68; downloaded from VizieR). RV columns are m/s."""
import os, csv
import numpy as np
D = os.path.join(os.environ.get('IODC_DATA', os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'data')), 'published')


def _read(f):
    rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(D, f)) if l.strip() and not l.startswith('#')]
    h = [x.strip() for x in rows[0]]
    return [dict(zip(h, [x.strip() for x in r])) for r in rows[3:] if len(r) == len(h)]


def rvs(name=None):
    R = [r for r in _read('rv.tsv') if name is None or r['Name'].lower() == name.lower()]
    f = lambda k: np.array([float(r[k] or 'nan') for r in R])
    return dict(name=np.array([r['Name'] for r in R]), koaid=np.array([r['koaid'] for r in R]), bjd=f('BJD'), rv=f('RV'), err=f('e_RV'), rvcor=f('RVcor'),
                count=f('Count'), texp=f('ExpTime'), S=f('S-value'), Ha=f('H-alpha'), ra=f('RAJ2000'), dec=f('DEJ2000'))


def stars():
    return _read('stars.tsv')
