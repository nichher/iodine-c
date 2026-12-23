"""Command line: iodine-c run "HD 9407", or the steps find, extract, fit, combine, planets, report one at a time."""
import argparse, os, sys
from . import rules

EPILOG = """examples:
  iodine-c run "HD 9407" --dry-run          what would be fetched, how long, how much disk
  iodine-c run "HD 9407" --nights 20        20 nights spread over all years, start to report
  iodine-c profile show "HD 9407"           the settings used and why
  iodine-c batch stars.txt --jobs 4         many stars, one after the other, four frames at a time
  iodine-c example                          a small invented star, no network, under a minute
Interrupted? Give the same command again: finished nights are kept."""


def _dates(s):
    d = [x.replace('-', '') for x in s.split(',')]
    if not all(len(x) == 8 and x.isdigit() for x in d): raise argparse.ArgumentTypeError('dates look like 2010-09-28 or 20100928, separated by commas')
    return d


def _nights(s):
    if s == 'all': return 0
    if s.isdigit() and int(s) > 0 and len(s) < 6: return int(s)
    return _dates(s)


def _hours(s):
    try: h = float(s)
    except ValueError: h = 0
    if not 0 < h <= 12: raise argparse.ArgumentTypeError('hours must be more than 0 and at most 12')
    return h


def parser():
    P = argparse.ArgumentParser(prog='iodine-c', description='Barycentric radial velocities from public Keck/HIRES iodine spectra: from the name of a star to one velocity per night.', epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter); sub = P.add_subparsers(dest='cmd', required=True, metavar='command')
    P.add_argument('--version', action='version', version='iodine-c ' + _version()); P.add_argument('--debug', action='store_true', help='show the full error trace')
    def add(name, text, star=True):
        p = sub.add_parser(name, help=text, description=text)
        if star:
            p.add_argument('star', help='name, e.g. "HD 9407" or "55 Cnc"'); p.add_argument('--out', default='.', help='where the folder of the star is made (default: here)'); p.add_argument('--cache', help='shared downloads: listings, flats, iodine reference (default: ~/.cache/iodine-c)')
            g = p.add_argument_group('star by hand (when the name services are down or wrong)'); g.add_argument('--star-file', help='JSON with name, ra, dec (degrees, J2000), pmra, pmdec (mas/yr), parallax (mas), rv0 (m/s)')
            for k, h in (('ra', 'degrees, J2000'), ('dec', 'degrees, J2000'), ('pmra', 'mas/yr, with cos(dec)'), ('pmdec', 'mas/yr'), ('parallax', 'mas'), ('rv', 'velocity of the star, km/s')): g.add_argument('--' + k, type=float, help=h)
        return p
    def choice(p):
        p.add_argument('--nights', type=_nights, default=60, metavar='N|all|DATES', help='number of nights, spread evenly over the years (default 60), "all", or dates separated by commas'); p.add_argument('--radius', type=float, metavar='ARCSEC', help='use only exposures taken this near to the star (default 60; with --science frozen 108)'); p.add_argument('--also', type=lambda s: [x.strip() for x in s.split(',') if x.strip()], default=[], metavar='NAMES', help='target names in the archive that also mean this star, separated by commas (default: exposures with the name of another star are left out)'); p.add_argument('--start', help='first date, YYYYMMDD'); p.add_argument('--end', help='last date')
    def fitopt(p, science=True):
        if science: p.add_argument('--science', choices=rules.NAMES, help=argparse.SUPPRESS)
        p.add_argument('--profile', help='"v2", or a profile.json (default: the star\'s own)'); p.add_argument('--cores', type=int, default=0, help='CPU cores for the fit (default: --jobs, else 1)'); p.add_argument('--per-exposure', action='store_true', help='also one velocity per exposure (exposure.csv)'); p.add_argument('--midpoint', choices=('flux', 'geometric'), help='time of an exposure: flux = from the exposure meter where the header has it (default), geometric = half the exposure time (default with --profile v2)')
    def jobopt(p): p.add_argument('--jobs', type=int, default=1, help='frames fetched and extracted at the same time (default 1; downloads still go one by one, so 2 to 6 are useful). Also the CPU cores of the fit unless --cores is given'); p.add_argument('--memory', type=float, metavar='GB', help='memory the program may use; the number of jobs is cut to fit (default: 70%% of what is free)'); p.add_argument('--science', choices=rules.NAMES, help='rules for spectra and velocities: v3.0 (default) = the frozen method with a safe choice of exposures; frozen = exactly the rules of the held-out test; next = with later corrections, not tested on held-out stars (docs/defaults.md)'); p.add_argument('--raw', metavar='DIR', help='folder of raw frames named <KOAID>.fits: those already there are not fetched again. NOTE: each one is deleted when its night is stored, unless --keep-raw is given'); p.add_argument('--max-raw-gb', type=float, metavar='GB', help='about how much fetched raw data may wait on the disk at one time (default: 2 frames per job)'); p.add_argument('--quiet', action='store_true', help='print no names, dates or velocities, only counts; everything else goes to run.log in the output folder')
    def hotopt(p): p.add_argument('--hot-hours', type=_hours, metavar='H', help='template: use hot stars taken within H hours of the star, and only through the same slit (default: 2 hours; the default rules then also take other slits, with a warning). Longer windows rescue stars without a near hot star, but the instrument profile may have changed')
    def runopt(p): choice(p); fitopt(p, False); jobopt(p); hotopt(p); p.add_argument('--dry-run', action='store_true', help='only show the plan and the estimate'); p.add_argument('--fresh', action='store_true', help='throw away earlier results of the star and start again'); p.add_argument('--keep-raw', action='store_true', help='do not delete the raw frames (18 MB each); without this each one is deleted as soon as it is extracted')
    p = add('run', 'everything: find, extract, fit, combine, planets, report'); runopt(p); p.add_argument('--template-date', help='night to make the template from'); p.add_argument('--template', help='template.npz to use instead of making one'); p.add_argument('--mstar', type=float, help='mass of the star in solar masses, for minimum planet masses')
    p = sub.add_parser('batch', help='run many stars from a list; a star that fails does not stop the others', description='The list has one star per line. For stars given by hand add, separated by commas: ra, dec (degrees), pmra, pmdec (mas/yr), parallax (mas), rv (km/s). Lines starting with # are ignored. The outcome of every star (ok, skipped, failed) is written to batch.csv; stars that are complete are skipped when the command is given again.')
    p.add_argument('list'); p.add_argument('--out', default='.', help='where the folders of the stars are made'); p.add_argument('--cache'); runopt(p)
    p = add('find', 'list the public iodine nights and write plan.json'); choice(p); p.add_argument('--science', choices=rules.NAMES, help='see iodine-c run --help')
    p = add('extract', 'fetch and extract the nights of plan.json and make the template'); jobopt(p); p.add_argument('--keep-raw', action='store_true'); p.add_argument('--template-date'); p.add_argument('--template'); hotopt(p)
    fitopt(add('fit', 'fit all extracted nights')); fitopt(add('combine', 'write night.csv, activity.csv and chunks.npz'))
    for n, t in (('planets', 'periodogram, orbits, detection limits and warnings from night.csv'), ('report', 'write report.html')):
        p = add(n, t); p.add_argument('--mstar', type=float); p.add_argument('--max-planets', type=int, default=2)
    p = sub.add_parser('profile', help='show, make, edit or compare the settings of a star'); q = p.add_subparsers(dest='what', required=True)
    for n, t, a in (('show', 'print the settings and the reasons', ['file']), ('make', 'let the program choose the settings of an extracted star', ['file']), ('edit', 'change one setting', ['file', 'key', 'value']), ('compare', 'differences between two profiles', ['file', 'file2'])):
        r = q.add_parser(n, help=t, description=t); [r.add_argument(x, help={'file': 'profile.json, or the folder of a star', 'file2': 'the other profile or folder', 'key': 'name of the setting', 'value': 'new value'}[x]) for x in a]
        if n == 'edit': r.add_argument('--why', help='reason, kept in the file')
        if n == 'make': r.add_argument('--v2', action='store_true', help='the version 2 settings')
    p = sub.add_parser('example', help='run the method on a small invented star (offline, under a minute)'); p.add_argument('--out', default='iodine-c-example')
    return P


def _version():
    from importlib.metadata import version, PackageNotFoundError
    try: return version('iodine-c')
    except PackageNotFoundError: return '(source tree)'


def _star(a):
    from . import stages
    f = a.star_file; by_hand = {k: getattr(a, k) for k in ('ra', 'dec', 'pmra', 'pmdec', 'parallax', 'rv')}
    if any(v is not None for v in by_hand.values()):
        miss = [k for k, v in by_hand.items() if v is None]
        if miss: raise ValueError('a star given by hand needs all six values; missing: ' + ', '.join('--' + k for k in miss))
        if not (0 <= a.ra < 360 and -90 <= a.dec <= 90): raise ValueError('--ra must be 0 to 360 and --dec -90 to 90 degrees')
        import json; from .archive import key
        d = os.path.join(a.out, key(a.star)); os.makedirs(d, exist_ok=True); f = os.path.join(d, 'star.json'); json.dump(dict(name=a.star, aliases=[a.star], rv0=1000 * by_hand.pop('rv'), sptype='', source='typed by hand', **by_hand), open(f, 'w'), indent=1)
    return stages.Star(a.star, a.out, a.cache, f, raw=getattr(a, 'raw', None))


def _show_plan(S, P, a):
    from . import stages
    n, c = _jobs(a); e = stages.estimate(S, P, c, njobs=n, keep_raw=getattr(a, 'keep_raw', False)); n = sorted(P['nights']); print(f"{S.info['name']}: {P['nights_public']} public iodine nights in the supported set-up; {e['nights']} chosen" + (f" ({n[0]} to {n[-1]})" if n else ''))
    if P['rejected']: print('  left out: ' + ', '.join(f'{v} exposures ({k})' for k, v in P['rejected'].items()))
    print(f"  nights with exposures without iodine (for the template): {len(P['template_nights'])}")
    print(f"  still to fetch: {e['nights_to_fetch']} nights, about {e['frames']} frames, {e['download_mb'] / 1000:.1f} GB in all; raw frames are deleted one by one\n  disk needed: about {e['disk_mb'] / 1000:.2f} GB; time: about {e['seconds'] / 60:.0f} min (download {e['download_s'] / 60:.0f} at 2.5 MB/s, extraction {e['extract_s'] / 60:.0f}, fit {e['fit_s'] / 60:.0f})")
    return e


def _find(S, a):
    from . import stages
    n = a.nights; P = stages.find(S, max_nights=n if isinstance(n, int) and n else None, start=a.start, end=a.end, dates=n if isinstance(n, list) else None, within=a.radius, also=a.also)
    if not P['nights']: raise stages.Unusable(f"no usable public iodine night of {S.info['name']}" + (f" (left out: {P['rejected']})" if P['rejected'] else ''))
    return P


def _profile(a):
    from . import profile
    f = lambda x: os.path.join(x, 'profile.json') if os.path.isdir(x) else x
    if a.what == 'show': print(profile.show(profile.load(f(a.file))))
    elif a.what == 'compare': print(profile.compare(profile.load(f(a.file)), profile.load(f(a.file2))))
    elif a.what == 'edit': p = profile.edit(profile.load(f(a.file)), a.key, a.value, a.why); profile.save(p, f(a.file)); print(profile.show(profile.load(f(a.file))))
    else:
        import json; from . import stages, newtemplate
        d = a.file if os.path.isdir(a.file) else os.path.dirname(a.file) or '.'; S = object.__new__(stages.Star); S.dir, S.quiet = d, False; S.info = json.load(open(S.path('plan.json')))['star']
        if os.path.exists(S.path('profile.json')): os.replace(S.path('profile.json'), S.path('profile.old.json')); print('the previous profile is kept as profile.old.json')
        print(profile.show(stages.get_profile(S, stages.observations(S), newtemplate.load(S.path('template.npz'))[0], 'v2' if a.v2 else None)))


def _lock(S):
    """One process per star. The lock goes away with the process, also after a crash."""
    import fcntl
    f = open(S.path('.lock'), 'w')
    try: fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError: raise RuntimeError(f'another iodine-c is working in {S.dir}')
    return f


RESULTS = ('plan.json', 'template.npz', 'profile.json', 'night.csv', 'activity.csv', 'chunks.npz', 'result.json', 'planets.json', 'report.html', 'exposure.csv', 'exposure_activity.csv', 'exposure_chunks.npz', 'exposure_result.json')


def _jobs(a):
    """(jobs for the frames, cores for the fit)"""
    from . import jobs
    want = getattr(a, 'jobs', 1)
    if want < 1: raise ValueError('--jobs must be at least 1')
    n = jobs.allowed(want, getattr(a, 'memory', None)) if want > 1 else 1
    if n < want and not getattr(a, 'told', False): _say(f'{n} instead of {want} jobs: more do not fit into the memory'); a.told = True
    return n, getattr(a, 'cores', 0) or want


def execute(a):
    rules.use(getattr(a, 'science', None) or rules.name())
    if a.cmd == 'profile': return _profile(a)
    if a.cmd == 'example':
        from . import example
        return example.run(a.out)
    if a.cmd == 'batch': return _batch(a)
    from . import stages
    import shutil
    nj, cores = _jobs(a); S = _star(a); lock = _lock(S); g = lambda k, d=None: getattr(a, k, d)
    if a.cmd not in ('run', 'find') and os.path.exists(S.path('plan.json')):      # the later steps follow the rules of the plan
        r = stages.plan(S).get('science', rules.name())
        if g('science') and a.science != r: raise ValueError(f'the plan of this star was made with --science {r}: give iodine-c find again with --science {a.science}')
        rules.use(r)
    if g('fresh') and not a.dry_run:
        shutil.rmtree(S.path('nights'), ignore_errors=True); shutil.rmtree(S.path('fits'), ignore_errors=True); [os.remove(S.path(f)) for f in RESULTS if os.path.exists(S.path(f))]; S.log('earlier results removed')
    if a.cmd in ('run', 'find'):
        P = _find(S, a); e = _show_plan(S, P, a)
        if a.cmd == 'find' or a.dry_run: return
        if shutil.disk_usage(S.dir).free < (e['disk_mb'] + 500) * 1e6: raise RuntimeError(f"not enough disk space: about {e['disk_mb'] / 1000 + .5:.1f} GB must be free")
    if a.cmd in ('run', 'extract'): 
        P = stages.plan(S); tem = lambda: stages.make_template(S, P, g('template_date'), a.keep_raw, g('template'), nj, g('hot_hours')); have = g('template') or os.path.exists(S.path('template.npz'))
        if not P['template_nights'] and not have: tem()      # says why this star cannot be done, before anything is fetched
        if have or not rules.frozen(): tem()
        stages.extract(S, P, a.keep_raw, njobs=nj, max_raw_gb=g('max_raw_gb')); tem()
    if a.cmd == 'fit': stages.do_fit(S, a.profile, cores, a.per_exposure, a.midpoint)
    if a.cmd in ('run', 'combine'):
        stages.do_combine(S, a.profile, cores, False, a.midpoint)
        if a.per_exposure: stages.do_combine(S, a.profile, cores, True, a.midpoint)
    if a.cmd in ('run', 'planets', 'report'): stages.do_planets(S, g('mstar'), g('max_planets', 2), a.cmd != 'report')
    if a.cmd in ('run', 'report'): from . import report; print('report: ' + report.make(S))


def read_list(path):
    """[(name, {values given by hand} or None)] from a list of stars."""
    out = []; keys = ('ra', 'dec', 'pmra', 'pmdec', 'parallax', 'rv')
    for n, l in enumerate(open(path), 1):
        c = [x.strip() for x in l.split('#')[0].split(',')]
        if not c[0]: continue
        if len(c) not in (1, 7): raise ValueError(f'{path}, line {n}: give a name alone, or a name and six numbers (ra, dec, pmra, pmdec, parallax, rv)')
        try: out.append((c[0], dict(zip(keys, map(float, c[1:]))) if len(c) == 7 else None))
        except ValueError: raise ValueError(f'{path}, line {n}: a value is not a number') from None
    if not out: raise ValueError(f'{path} names no star')
    return out


def _batch(a):
    import copy, json, time
    from .archive import key
    from . import nights, stages
    from .stages import read_csv, write_csv
    import numpy as np
    L = read_list(a.list); rows = []; os.makedirs(a.out, exist_ok=True); want = json.dumps([a.nights, a.start, a.end, a.profile, a.per_exposure, a.midpoint, a.science or rules.name(), a.radius, a.also, nights.revision()] + [a.hot_hours] * (a.hot_hours is not None))
    for i, (name, hand) in enumerate(L):
        b = copy.copy(a); b.cmd, b.star, b.star_file, b.mstar, b.template_date, b.max_planets = 'run', name, None, None, None, 2; [setattr(b, k, (hand or {}).get(k)) for k in ('ra', 'dec', 'pmra', 'pmdec', 'parallax', 'rv')]
        d = os.path.join(a.out, key(name)); done = os.path.join(d, 'batch.done'); t = time.time(); _say(f'star {i + 1} of {len(L)}', f': {name}')
        try:
            if a.fresh and not a.dry_run and os.path.exists(done): os.remove(done)
            if os.path.exists(done) and json.load(open(done))['options'] == want and not a.dry_run: folder = json.load(open(done))['folder']; _say('  already complete')
            else:
                execute(b)
                if a.dry_run: continue
                folder = _star(b).dir; os.makedirs(d, exist_ok=True); json.dump(dict(options=want, folder=folder), open(done, 'w'))
            N = read_csv(os.path.join(folder, 'night.csv')); v = N['rv_ms']; rows.append((i + 1, name, 'ok', int(np.isfinite(v).sum()), round(float(np.nanstd(v)), 2), round(float(np.nanmedian(N['err_ms'])), 2), folder, '')); _say(f'  done after {(time.time() - t) / 60:.0f} min')
        except stages.Unusable as e: rows.append((i + 1, name, 'skipped', '', '', '', d, str(e)[:300])); _say('  skipped: the archive does not hold what is needed', f' ({e})')
        except Exception as e:      # any failure is recorded and the next star is tried
            if a.debug: raise
            rows.append((i + 1, name, 'failed', '', '', '', d, str(e)[:300])); _say(f'  FAILED ({type(e).__name__})', f' {name}: {e}')
        if not a.dry_run: write_csv(os.path.join(a.out, 'batch.csv'), rows, ('number', 'star', 'outcome', 'nights', 'scatter_ms', 'median_err_ms', 'folder', 'message'))
    bad = [r[1] for r in rows if r[2] == 'failed']; skip = sum(r[2] == 'skipped' for r in rows)
    if not a.dry_run or bad: _say(f'{len(rows) - len(bad) - skip} of {len(rows)} stars done, {skip} skipped', f"; failed: {', '.join(bad)}" if bad else '')
    if bad: raise RuntimeError('some stars failed; give the same command again to try only those')


_public = None      # with --quiet: the real screen; everything else that is printed, by any library or job, goes to run.log


def _say(public, private=''):
    """A line for the screen. `private` holds names and values: it is left out with --quiet (but kept in run.log)."""
    print(public + private, flush=True)
    if _public: print(public, file=_public, flush=True)


def _hush(folder):
    """Send the whole output of this program and its jobs to run.log, whoever writes it."""
    global _public
    os.makedirs(folder, exist_ok=True); sys.stdout.flush(); sys.stderr.flush(); _public = os.fdopen(os.dup(1), 'w'); err = os.dup(2); f = os.open(os.path.join(folder, 'run.log'), os.O_CREAT | os.O_WRONLY | os.O_APPEND, 0o600); os.dup2(f, 1); os.dup2(f, 2); os.close(f); return err


def _unhush(err):
    global _public
    sys.stdout.flush(); sys.stderr.flush(); os.dup2(_public.fileno(), 1); os.dup2(err, 2); os.close(err); _public.close(); _public = None


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    if '--quiet' not in argv: return _main(parser().parse_args(argv))
    import contextlib, io, traceback
    try:
        with contextlib.redirect_stderr(io.StringIO()): a = parser().parse_args(argv)
    except SystemExit as e:
        if e.code: print('the command line is not valid (try it without --quiet to see why)', file=sys.stderr)
        return e.code
    err = _hush(a.out)
    try:
        try: r = _main(a)
        except Exception: traceback.print_exc(); r = 1      # a trace can hold names: it goes to run.log
        if _public: _say('finished' if r == 0 else 'stopped; give the same command again to go on' if r == 130 else 'finished with errors: see run.log in the output folder')
        return r
    finally: _unhush(err)


def _main(a):
    from . import jobs
    try: execute(a); return 0
    except KeyboardInterrupt: print('\nstopped. Give the same command again to go on.', file=sys.stderr); return 130
    except (RuntimeError, ValueError, FileNotFoundError, ImportError, OSError, MemoryError) as e:
        if a.debug: raise
        print(f'iodine-c: {e}' if str(e) else f'iodine-c: {type(e).__name__}', file=sys.stderr); return 1
    finally: jobs.close()


if __name__ == '__main__': sys.exit(main())
