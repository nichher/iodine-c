"""One star-night from the archive to co-added spectra on disk. Raw frames are deleted as soon as they have been read.

Output per group of exposures (exposures more than 30 minutes apart are kept apart): nights/<UT date>_<n>.npz with
  flux, err [16, 4076] (e-), wave [16, 4076] (air, A), jd, bvc (m/s), ids, frames (JSON: quality numbers and flags of every exposure),
  act_flux, act_err, act_wave [exposure, 4, 4076] (H-alpha and Ca II orders of every used exposure), act_order, act_jd."""
import hashlib, json, os, shutil
import numpy as np
from . import archive, flags, hires

GAP_DAYS = 30 / 1440.0
FLAT_DAYS = 120      # a pixel flat may be used for nights up to this far away (see docs/design.md for the test)


def _day(d):
    import datetime
    return datetime.date(int(d[:4]), int(d[4:6]), int(d[6:8])).toordinal()


def pixel_flat(date, frame, work, cache, log, max_days=FLAT_DAYS, n=10):
    """The pixel-to-pixel response: from a stored flat close in time, else from up to n quartz frames of the night."""
    from hires2 import extract2 as E
    d = os.path.join(work, 'flats'); os.makedirs(d, exist_ok=True); have = sorted((abs(_day(f[5:13]) - _day(date)), f) for f in os.listdir(d) if f.startswith('flat_') and f.endswith('.npy'))
    def use(f): return np.load(os.path.join(d, f)).astype(float), f[5:13]
    if have and have[0][0] <= max_days: return use(have[0][1])
    rows = archive.flats(archive.night(date, cache), frame, n)
    if len(rows) < 3:
        if have and have[0][0] <= 2 * 365: log(f'{date}: no matching flats; using the flat of {have[0][1][5:13]}'); return use(have[0][1])
        raise hires.FrameError(f'only {len(rows)} matching flat frames this night and no other flat within two years')
    imgs = []
    for r in rows:
        p = archive.download(r, os.path.join(work, 'raw')); imgs.append(hires.read(p)[0].astype(np.float32)); os.remove(p)
    pf, _ = E.pixel_flat([np.sum(imgs, 0, dtype=float)]); np.save(os.path.join(d, 'tmp.npy'), pf.astype(np.float32)); os.replace(os.path.join(d, 'tmp.npy'), os.path.join(d, f'flat_{date}.npy'))
    log(f'{date}: pixel flat from {len(rows)} quartz frames, pixel scatter {np.std(pf[pf != 1]):.4f}'); return pf, date


def _frame(row, pf, work, star, atlas, like, activity, keep_raw):
    from astropy.io import fits
    p = archive.download(row, os.path.join(work, 'raw'))
    try:
        h = fits.getheader(p, 0); hires.check(h); jd, bvc = hires.times(h, star); sha = hashlib.sha256(open(p, 'rb').read()).hexdigest(); x = hires.extract(p, pf, atlas, like, activity)
    finally:
        if not keep_raw: os.remove(p)
    x.update(koaid=row['koaid'], jd=jd, bvc=bvc, target=str(h.get('TARGNAME', '')), exptime=float(h.get('EXPTIME', 0)), airmass=archive.num(h.get('AIRMASS')), deck=str(h.get('DECKNAME', '')),
             progid=row.get('progid', ''), pi=row.get('progpi', ''), sha256=sha, **hires.sky(jd, star)); return x


QUALITY = ('koaid', 'jd', 'bvc', 'exptime', 'airmass', 'deck', 'target', 'progid', 'pi', 'sha256', 'snr', 'corr', 'shift_px', 'shift_scatter_px', 'saturated', 'repaired', 'background', 'spatial_shift', 'sun_alt', 'moon_alt', 'moon_dist', 'moon_lit', 'flags')


def _json(x): return {k: (round(v, 6) if isinstance(v, float) and k != 'jd' else v) for k, v in x.items()}


def write(path, G, star, flat_date, used=None):
    """Co-add the exposures G (list of frame dicts) that carry no fatal flag, and write them."""
    use = [g for g in G if not flags.fatal(g['flags'])]
    if not use: return None
    w = np.array([np.nanmedian(g['flux']) for g in use], float); act = [g['activity'] for g in use if g.get('activity')]
    z = dict(flux=np.sum([g['flux'].astype(float) for g in use], 0).astype(np.float32), err=np.sqrt(np.sum([g['err'].astype(float) ** 2 for g in use], 0)).astype(np.float32),
             wave=np.average([g['wave'] for g in use], axis=0, weights=w), jd=float(w @ [g['jd'] for g in use] / w.sum()), bvc=float(w @ [g['bvc'] for g in use] / w.sum()),
             ids=np.array([g['koaid'] for g in use]), frames=json.dumps([_json({k: g[k] for k in QUALITY}) for g in G]), star=star['name'], flat=flat_date)
    if act: z.update(act_flux=np.array([a['flux'] for a in act]), act_err=np.array([a['err'] for a in act]), act_wave=np.array([a['wave'] for a in act], np.float64)[:, :, ::16], act_order=act[0]['order'],
                     act_saturated=np.array([a['saturated'] for a in act]), act_jd=np.array([g['jd'] for g in use if g.get('activity')]), act_bvc=np.array([g['bvc'] for g in use if g.get('activity')]))
    np.savez_compressed(path + '.tmp.npz', **z); os.replace(path + '.tmp.npz', path); return path


def process(star, date, rows, out, work, cache, atlas, log=print, activity=True, keep_raw=False, max_frames=None):
    """All iodine exposures of one night. Returns the list of files written. Exposures that fail are recorded, never silently dropped."""
    done = os.path.join(out, f'{date}.done')
    if os.path.exists(done): return [os.path.join(out, f) for f in json.load(open(done))['files']]
    os.makedirs(out, exist_ok=True); rows = sorted(rows, key=lambda r: r['koaid']); rows = rows[:max_frames] if max_frames else rows; pf, fd = pixel_flat(date, rows[0], work, cache, log); F = []; failed = {}
    for r in rows:
        try: x = _frame(r, pf, work, star, atlas, None, activity, keep_raw)
        except (hires.FrameError, OSError) as e: failed[r['koaid']] = str(e)[:200]; log(f"{r['koaid']}: left out: {e}"); continue
        x['flags'] = flags.frame(x, star); F.append(x)
        if flags.fatal(x['flags']): failed[r['koaid']] = flags.explain(flags.fatal(x['flags'])); log(f"{r['koaid']}: left out: {failed[r['koaid']]}")
    groups = []
    for x in sorted(F, key=lambda x: x['jd']):
        if groups and x['jd'] - groups[-1][-1]['jd'] < GAP_DAYS: groups[-1].append(x)
        else: groups.append([x])
    files = [f for f in (write(os.path.join(out, f'{date}_{i}.npz'), g, star, fd) for i, g in enumerate(groups)) if f]
    json.dump(dict(files=[os.path.basename(f) for f in files], failed=failed, flat=fd, frames=[r['koaid'] for r in rows]), open(done + '.tmp', 'w'), indent=1); os.replace(done + '.tmp', done)
    log(f"{date}: {len(rows) - len(failed)} of {len(rows)} exposures, {len(files)} group(s), S/N per pixel " + ', '.join(f"{np.sqrt(sum(x['snr'] ** 2 for x in g if not flags.fatal(x['flags']))):.0f}" for g in groups)); return files


def load(path):
    """The co-added spectrum as an iodc.data.Obs, with .meta = everything else in the file."""
    from . import data
    z = np.load(path); o = data.Obs.from_arrays(z['flux'].astype(float), z['err'].astype(float), z['wave'].copy(), float(z['jd']), float(z['bvc']))
    o.path = path; o.night = os.path.basename(path)[:-4]; o.ids = [str(k) for k in z['ids']]; o.frames = json.loads(str(z['frames'])); o.meta = z; return o


def clean(work): shutil.rmtree(os.path.join(work, 'raw'), ignore_errors=True)
