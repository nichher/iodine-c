"""Shared helpers: a real 55 Cnc night loaded through the fixed pyodine, for reference values."""
import os, sys, logging
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.environ.setdefault('PYODINE_FIX_CHAUVENET', '1')
HP = os.environ.get('IODC_DATA', os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'data'))
PYODINE = os.environ.get('PYODINE', '')      # checkout of pyodine (with the fixes listed in the README) for the comparison tests
sys.path[1:1] = [p for p in (os.path.join(ROOT, 'extraction'), PYODINE) if p]
sys.dont_write_bytecode = True
logging.disable(logging.WARNING)
import numpy as np


def need(*paths):
    """Skip a test whose reference data are not installed."""
    import unittest
    for p in paths:
        if not p or not os.path.exists(p): raise unittest.SkipTest(f'needs {p or "PYODINE"}')


def load(star='75732', night=None):
    import glob, pyodine
    from hiresrv import rv
    ut = rv.setup_pyodine(PYODINE)
    f = sorted(glob.glob(f'{HP}/coadd/{star}/*.fits'))
    f = f[0] if night is None else [x for x in f if night in x][0]
    obs = ut.load_pyodine.ObservationWrapper(f)
    tem = pyodine.template.base.StellarTemplate_Chunked(f'{HP}/templates/{star}_template.h5')
    iod = ut.load_pyodine.IodineTemplate(1)
    Pars = ut.pyodine_parameters.Parameters()
    a, _ = obs.check_wavelength_range(tem[0].w0, tem[tem.get_order_indices(tem[0].order)[-1]].w0)
    chunks = pyodine.chunks.auto_wave_comoving(obs, tem, orders=tem.orders_unique, padding=10, order_correction=a - tem[0].order)
    return pyodine, Pars, obs, tem, iod, chunks
