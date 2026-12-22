"""The steps of `iodine-c run`, one function per step, each restartable. Everything of one star lives in one folder:

  plan.json        the star, the nights chosen, and what was left out and why
  template.npz     the star's own spectrum;  profile.json  the settings used and why
  nights/          extracted spectra and per-exposure quality (one file per group of exposures)
  fits/            results of every fitting pass
  night.csv, activity.csv, chunks.npz, report.html     the results (format: docs/schema.md)"""
import csv, glob, hashlib, json, os, shutil, time
import numpy as np
from . import archive, data, hires, nights, newtemplate

SCHEMA = '3.0'
FRAME_MB, FLAT_FRAMES, SEC_FRAME, SEC_FIT = 17.7, 10, 4.5, 2.3      # raw file size; seconds per exposure besides download; CPU seconds per night and fitting pass


class Star:
    """Paths of one star's folder, the shared cache, and a log that goes to the screen and to log.txt."""

    def __init__(self, name, out='.', cache=None, star_file=None, quiet=False):
        self.cache = cache or os.path.join(os.environ.get('IODC_CACHE', os.path.join(os.path.expanduser('~'), '.cache', 'iodine-c'))); os.makedirs(self.cache, exist_ok=True); self.quiet = quiet
        self.info = json.load(open(star_file)) if star_file else archive.resolve(name, self.cache); self.info.setdefault('name', name); self.info.setdefault('aliases', [name])
        miss = [k for k in ('ra', 'dec', 'pmra', 'pmdec', 'parallax', 'rv0') if k not in self.info]
        if miss: raise ValueError(f'the star file lacks {", ".join(miss)}')
        self.dir = os.path.join(out, archive.key(self.info['name'])); os.makedirs(self.dir, exist_ok=True)

    def path(self, *a): return os.path.join(self.dir, *a)

    def log(self, m):
        if not self.quiet: print(m, flush=True)
        with open(self.path('log.txt'), 'a') as f: f.write(time.strftime('%FT%TZ ', time.gmtime()) + m + '\n')


def atlas(cache):
    """The iodine reference spectrum of the Keck cell; fetched once from the NSO archive and converted."""
    f = os.path.join(cache, 'keck_i2_930317R0.003.npz')
    if not os.path.exists(f):
        from . import atlas as A
        A.fetch(f, archive)
    z = np.load(f); return z['wave'], z['flux']


# ---------------------------------------------------------------- find
def find(S, max_nights=None, start=None, end=None, dates=None):
    L = archive.find(S.info, S.cache); N = sorted(L['iodine'])
    if dates: miss = [d for d in dates if d not in L['iodine']]; N = [d for d in N if d in dates]; [S.log(f'{d}: no supported public iodine exposure of this star') for d in miss]
    if start: N = [d for d in N if d >= start]
    if end: N = [d for d in N if d <= end]
    if max_nights and len(N) > max_nights: N = [N[i] for i in sorted({int(round(k)) for k in np.linspace(0, len(N) - 1, max_nights)})]      # spread evenly over the time span
    P = dict(star=S.info, nights={d: L['iodine'][d] for d in N}, nights_public=len(L['iodine']), template_nights=L['template'], rejected=L['rejected'], made=time.strftime('%FT%TZ', time.gmtime()))
    json.dump(P, open(S.path('plan.json'), 'w'), indent=1); return P


def plan(S):
    f = S.path('plan.json')
    if not os.path.exists(f): raise FileNotFoundError(f'{f} is missing: run `iodine-c find` first')
    return json.load(open(f))


def estimate(S, P, cores=1, mbps=2.5, niter=2):
    """Rough time and disk for what is still to do."""
    todo = [d for d in P['nights'] if not os.path.exists(S.path('nights', d + '.done'))]; n = sum(len(P['nights'][d]) for d in todo); fl = 0; last = -10 ** 9
    for d in sorted(todo):
        if nights._day(d) - last > nights.FLAT_DAYS: fl += FLAT_FRAMES; last = nights._day(d)
    t = 0 if os.path.exists(S.path('template.npz')) else 15; mb = FRAME_MB * (n + fl + t); dl = mb / mbps; ex = (n + t) * SEC_FRAME; fit = len(P['nights']) * SEC_FIT * (niter + 1) / max(cores, 1)
    return dict(nights=len(P['nights']), nights_to_fetch=len(todo), frames=n + fl + t, download_mb=mb, disk_mb=60 + 2.0 * len(P['nights']) + 1.3 * len(P['nights']) * niter + 40, seconds=dl + ex + fit, download_s=dl, extract_s=ex, fit_s=fit)


# ---------------------------------------------------------------- extract
def extract(S, P, keep_raw=False, min_free_gb=1.0, activity=True):
    A = atlas(S.cache); work = os.path.join(S.cache, 'work'); bad = {}
    for i, (d, rows) in enumerate(sorted(P['nights'].items())):
        if os.path.exists(S.path('nights', d + '.done')): continue
        if shutil.disk_usage(S.dir).free < min_free_gb * 1e9: raise RuntimeError(f'less than {min_free_gb} GB free on the disk: stopped before {d}. Free some space and run the same command again.')
        try: S.log(f'night {i + 1} of {len(P["nights"])}: {d}, {len(rows)} exposures'); nights.process(S.info, d, rows, S.path('nights'), work, S.cache, A, S.log, activity, keep_raw)
        except hires.FrameError as e: bad[d] = str(e); S.log(f'{d}: night left out: {e}'); os.makedirs(S.path('nights'), exist_ok=True); json.dump(dict(files=[], failed={'night': str(e)}, frames=[r['koaid'] for r in rows]), open(S.path('nights', d + '.done'), 'w'))
    if not keep_raw: nights.clean(work)
    return bad


def observations(S):
    f = sorted(glob.glob(S.path('nights', '*_*.npz')))
    if not f: raise FileNotFoundError(f'no extracted nights in {S.path("nights")}: run `iodine-c extract` first')
    return [nights.load(x) for x in f]


# ---------------------------------------------------------------- template
def hot_candidates(listing, frame, hours=2.0, n=6):
    """Iodine exposures of hot stars near a template exposure. Keck observers take them just before and after; they are named by HR number."""
    ut = lambda r: float(r['koaid'][12:]); C = [r for r in listing if r['koaimtyp'] == 'object' and r['iodin'].upper().startswith('T') and not archive.supported(r) and archive.key(r['targname']).startswith('HR')
                                                 and abs(ut(r) - ut(frame)) < 3600 * hours and abs(archive.num(r['echangl']) - archive.num(frame['echangl'])) < 2.6e-4]
    return sorted(C, key=lambda r: abs(ut(r) - ut(frame)))[:n]


def make_template(S, P, date=None, keep_raw=False):
    """Tries the template nights in order of light collected until one works."""
    if os.path.exists(S.path('template.npz')): return newtemplate.load(S.path('template.npz'))
    A = atlas(S.cache); work = os.path.join(S.cache, 'work'); T = P['template_nights']; order = [date] if date else sorted(T, key=lambda d: -sum(archive.num(r['sig2nois'], 0) ** 2 for r in T[d][:8]))
    if not order: raise RuntimeError(f"{S.info['name']}: KOA has no public exposure without iodine in this set-up, so no template can be made. Give one with --template.")
    why = {}
    for d in order[:4]:
        try:
            if d not in T: raise hires.FrameError('no exposure without iodine on this date')
            rows = T[d][:5]; hot = hot_candidates(archive.night(d, S.cache), rows[len(rows) // 2])
            if not hot: raise hires.FrameError('no hot star was observed through iodine near the template exposures')
            S.log(f'template: {d}, {len(rows)} exposures without iodine, {len(hot)} of hot stars'); pf = nights.pixel_flat(d, rows[0], work, S.cache, S.log)[0]; H = []; F = []
            for r in hot:
                try: x = nights._frame(r, pf, work, S.info, A, None, False, keep_raw)
                except hires.FrameError as e: S.log(f"{r['koaid']}: {e}"); continue
                S.log(f"{r['koaid']} {r['targname']}: iodine correlation {x['corr']:.2f}, S/N {x['snr']:.0f}")
                if x['corr'] > 0.8 and x['snr'] > 80 and x['saturated'] < 0.02: H.append(x)
            if not H: raise hires.FrameError('the hot-star exposures are not usable')
            for r in rows:
                like = min(H, key=lambda h: abs(float(h['koaid'][12:]) - float(r['koaid'][12:])))
                try: F.append(nights._frame(r, pf, work, S.info, None, like, False, keep_raw))
                except hires.FrameError as e: S.log(f"{r['koaid']}: {e}")
            F = [f for f in F if f['saturated'] < 0.05]
            if not F: raise hires.FrameError('no usable exposure without iodine')
            add = lambda G: data.Obs.from_arrays(np.sum([g['flux'].astype(float) for g in G], 0), np.sqrt(np.sum([g['err'].astype(float) ** 2 for g in G], 0)), np.mean([g['wave'] for g in G], 0), np.mean([g['jd'] for g in G]), np.mean([g['bvc'] for g in G]))
            star = add(F); tem, q = newtemplate.make(add(H), star, A, S.info['rv0'] - star.bvc)
            q.update(night=d, star_frames=[f['koaid'] for f in F], hot_frames=[h['koaid'] for h in H], snr=float(np.sqrt(sum(f['snr'] ** 2 for f in F))), snr_hot=float(np.sqrt(sum(h['snr'] ** 2 for h in H))), sha256={g['koaid']: g['sha256'] for g in F + H})
            newtemplate.save(S.path('template.npz'), tem, **q); S.log(f"template made: S/N {q['snr']:.0f}, hot star S/N {q['snr_hot']:.0f}, fit residual {100 * q['hot_rms']:.2f}%, instrument profile {q['lsf_fwhm_px']:.2f} px wide"); return tem, q
        except hires.FrameError as e: why[d] = str(e); S.log(f'template from {d} not possible: {e}')
    raise RuntimeError('no template could be made: ' + '; '.join(f'{d}: {e}' for d, e in why.items()))


def sha(path): return hashlib.sha256(open(path, 'rb').read()).hexdigest()
