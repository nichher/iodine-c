"""Extraction check on three raw tau Ceti frames (20091206): is the optimal-extraction flux of the current code wiggly relative to a plain sum?"""
import sys, time, pickle; sys.path.insert(0, 'extraction')
import numpy as np
from hiresrv import extract as X
cal = './data/pypeit/20091206/Calibrations'; raw = './work/v2/raw/HI.20091206.34076.fits'
t = time.time(); import glob
from pypeit.slittrace import SlitTraceSet
from pypeit.spectrographs.util import load_spectrograph
from pypeit.images import buildimage
slits = SlitTraceSet.from_file(glob.glob(cal + '/Slits_*_DET02.fits*')[0], chk_version=False)
spec = load_spectrograph('keck_hires'); fpar = spec.config_specific_par(raw)['scienceframe']
for k in ('use_biasimage', 'use_pixelflat', 'use_illumflat', 'use_specillum', 'mask_cr'): fpar['process'][k] = False
img = buildimage.buildimage_fromlist(spec, 2, fpar, [raw], slits=slits); print('processed in', round(time.time() - t), 's', flush=True)
sci = img.image; var = np.where(img.ivar > 0, 1.0 / np.where(img.ivar > 0, img.ivar, 1), 0); gpm = (img.fullmask.mask == 0)
left, right, _ = slits.select_edges(); rows = np.arange(sci.shape[0])
pickle.dump(dict(sci=sci.astype(np.float32), var=var.astype(np.float32), gpm=gpm, left=left, right=right, ech=np.array(slits.ech_order)), open('./work/v2/raw/img34076.pkl', 'wb'))
print('image', sci.shape, 'slits', slits.nslits, 'orders', list(slits.ech_order))
for i in range(slits.nslits):
    if int(slits.ech_order[i]) not in (66, 62): continue
    lo, hi = left[:, i], right[:, i]; f, e, bx, ou = X._profile_extract(sci, var, gpm, lo, hi, rows)
    r = f / bx; m = np.isfinite(r) & (bx > 0.3 * np.nanmedian(bx)); r = r / np.nanmedian(r[m]) - 1
    from scipy.ndimage import median_filter
    sm = median_filter(np.where(m, r, 0), 9)
    print(f"order {slits.ech_order[i]}: slit width {np.median(hi - lo):.1f} px, object offset {ou:.1f}; optimal/boxsum - 1: rms {100 * np.nanstd(r[m]):.2f}%, robust {100 * 1.4826 * np.nanmedian(abs(r[m] - np.nanmedian(r[m]))):.2f}%, 9-px median-smoothed rms {100 * np.std(sm[m]):.2f}%; S/N {np.nanmedian(f / e):.0f}; trace moves {np.ptp(0.5 * (lo + hi)):.0f} px over the order")
    print('   16-px means of optimal/box-1 (%), px 1000-1640:', ' '.join(f'{100 * v:+.1f}' for v in r[1000:1640].reshape(-1, 16).mean(1)))
