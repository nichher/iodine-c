"""Re-extraction of one star-night from the raw public KOA frames with extract2 (flux-conserving), co-added like v1.
Needs: the v1 co-add of the same star-night (order identification, wavelength plane, header with frame names and times)
and anonymous KOA access. Raw frames are deleted as soon as they are used."""
import os, sys, time, shutil
import numpy as np
from astropy.io import fits
from . import extract2 as E


def process(star, night, ref_file, out_file, work, hiresrv_path, tap_cache, nflat=8, log=print, keep=False, borrow=None, min_cc=0.8):
    """min_cc: frame rule threshold (0.8 for bright stars; a faint star's noisy frame correlates less, see the caller)."""
    sys.path.insert(0, hiresrv_path)
    from hiresrv import koa, night as N, extract as X
    t0 = time.time(); raw = os.path.join(work, 'raw', night); os.makedirs(raw, exist_ok=True)
    with fits.open(ref_file) as h: ref = h[0].data.astype(float); hdr = h[0].header.copy()
    ids = [str(hdr[k]).replace('.fits', '') for k in hdr if k.startswith('COADD')] or [str(hdr['RAWFILE']).replace('.fits', '')]
    listing = koa.night_listing(night, tap_cache)
    pf_file = os.path.join(work, f'pflat_{night}.npy')
    if os.path.exists(pf_file): pf = np.load(pf_file).astype(float); nf = -1
    else:
        _, flats = N.choose_calibs(listing, ids, nflat=nflat)
        if len(flats) < 3 and borrow and os.path.exists(borrow):
            # the pixel response belongs to the detector, not to the night: use the flat of the nearest processed night
            shutil.copy(borrow, pf_file); log(f'{night}: only {len(flats)} matching flats; pixel flat borrowed from the previous processed night')
            return process(star, night, ref_file, out_file, work, hiresrv_path, tap_cache, nflat, log, keep, None, min_cc)
        if len(flats) < 3: raise RuntimeError(f'{night}: only {len(flats)} flats')
        koa.download(flats, raw, listing); imgs = []
        for f in flats:
            imgs.append(E.basic(os.path.join(raw, f + '.fits'))[0]); os.remove(os.path.join(raw, f + '.fits'))
        pf, noise = E.pixel_flat(imgs); nf = len(flats); np.save(pf_file, pf.astype(np.float32))
        log(f'{night}: pixel flat from {nf} frames, median counts {np.median(np.sum(imgs, 0)):.0f} e-, pixel rms {np.std(pf[pf != 1]):.4f}, expected noise {np.median(noise[noise > 0]):.4f}')
    F = []; V = []; cc = []; TB = []
    for k in ids:
        koa.download([k], raw, listing); f, e, tr, c = E.extract_frame(os.path.join(raw, k + '.fits'), pf, ref[0])
        TB.append(X.mid_time_bvc(fits.getheader(os.path.join(raw, k + '.fits'), 0)))
        if not keep: os.remove(os.path.join(raw, k + '.fits'))
        F.append(f); V.append(e ** 2); cc.append(c.min() if min_cc >= 0.8 or np.all(np.diff(tr[:, tr.shape[1] // 2]) > 0) else 0.0)      # with a lowered threshold the matched orders must also be in detector order
    # Frame rule (written 2026-12-22 before any sealed-night fit; uses no velocity): a frame whose worst order-match correlation
    # is below 0.8 is damaged (in every case seen: saturated) and is left out of the co-add; the night fails only if no frame is left.
    # Mid-time and barycentric velocity of the remaining frames are combined as in the v1 co-add (weights: median flux).
    use = [i for i in range(len(ids)) if cc[i] >= min_cc]; extra = {}
    if not use: raise RuntimeError(f'{night} {star}: order identification failed in every frame (correlation {max(cc):.2f})')
    if len(use) < len(ids):
        w = np.array([np.nanmedian(F[i]) for i in use]); jd = float(np.sum(w * np.array([TB[i][0] for i in use])) / w.sum()); bvc = float(np.sum(w * np.array([TB[i][1] for i in use])) / w.sum())
        extra = dict(kept=np.array([ids[i] for i in use]), jd=jd, bvc=bvc)
        log(f'{night} {star}: FRAME RULE: dropped {[ids[i] for i in range(len(ids)) if i not in use]} (correlation {[round(cc[i], 2) for i in range(len(ids)) if i not in use]}); kept {len(use)}; JD {hdr["JDMID"]:.5f} -> {jd:.5f}, BVC {hdr["BVC"]:.1f} -> {bvc:.1f}')
        if not out_file.endswith('.npz'): raise RuntimeError('frame rule needs the .npz output')
    F = [F[i] for i in use]; V = [V[i] for i in use]; cc = [cc[i] for i in use]
    flux = np.sum(F, 0); err = np.sqrt(np.sum(V, 0))
    out = np.array([flux.astype(np.float32), err.astype(np.float32), ref[2].astype(np.float32), ref[3]], float); hdr['EXTRV'] = (2, 'extract2: flux-conserving aperture sum'); hdr['NFLAT2'] = nf
    os.makedirs(os.path.dirname(out_file), exist_ok=True)
    if out_file.endswith('.npz'):      # compact form: float32 flux and sigma, double wavelengths, header as text
        np.savez_compressed(out_file + '.tmp.npz', flux=out[0].astype(np.float32), err=out[1].astype(np.float32), wave=out[3], header=hdr.tostring(sep='\n'), **extra)
        os.replace(out_file + '.tmp.npz', out_file)
    else:
        fits.PrimaryHDU(out, header=hdr).writeto(out_file + '.tmp', overwrite=True); os.replace(out_file + '.tmp', out_file)
    m = np.isfinite(flux) & np.isfinite(ref[0]) & (ref[0] > 0)
    log(f'{night} {star}: {len(use)} frames, S/N {np.nanmedian(flux / err):.0f} (v1 {np.nanmedian(ref[0] / ref[1]):.0f}), new/old flux {np.nanmedian(flux[m] / ref[0][m]):.3f}, min order correlation {min(cc):.2f}, {time.time() - t0:.0f} s')
    shutil.rmtree(raw, ignore_errors=True)
    return out_file
