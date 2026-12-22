"""Writes tests/ref/sync_data_v1.npz: the small invented data set of test_synthetic.py (4 nights, 2 orders, 40 chunks). Run once; the file is versioned."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: F401
from test_synthetic import fake
atlas, tem, O, v = fake(nights=4, orders=2, nchunk=20, seed=4); lo, hi = tem.wave.min() - 3, tem.wave.max() + 3; m = (atlas[0] > lo) & (atlas[0] < hi)
np.savez_compressed(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref', 'sync_data_v1.npz'), awave=atlas[0][m], aflux=atlas[1][m].astype(np.float32).astype(float),
                    twave=tem.wave, tflux=tem.flux.astype(np.float32).astype(float), w0=tem.w0, w1=tem.w1, order=tem.order, pix0=tem.pix0,
                    flux=np.round([o.flux for o in O]), err=np.round([o.err for o in O], 2), wave=O[0].wave, jd=[o.jd for o in O], bvc=[o.bvc for o in O], truth=v)
