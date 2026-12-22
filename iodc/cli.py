"""Command line: iodine-c run "HD 9407", or the steps find, extract, fit, combine, planets, report one at a time."""
import argparse, os, sys

EPILOG = """examples:
  iodine-c run "HD 9407" --dry-run          what would be fetched, how long, how much disk
  iodine-c run "HD 9407" --nights 20        20 nights spread over all years, start to report
  iodine-c profile show "HD 9407"           the settings used and why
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


def parser():
    P = argparse.ArgumentParser(prog='iodine-c', description='Radial velocities from public Keck/HIRES iodine spectra.', epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter); sub = P.add_subparsers(dest='cmd', required=True, metavar='command')
    P.add_argument('--version', action='version', version='iodine-c ' + _version()); P.add_argument('--debug', action='store_true', help='show the full error trace')
    def add(name, text, star=True):
        p = sub.add_parser(name, help=text, description=text)
        if star:
            p.add_argument('star', help='name, e.g. "HD 9407" or "55 Cnc"'); p.add_argument('--out', default='.', help='where the folder of the star is made (default: here)'); p.add_argument('--cache', help='shared downloads: listings, flats, iodine reference (default: ~/.cache/iodine-c)')
            g = p.add_argument_group('star by hand (when the name services are down or wrong)'); g.add_argument('--star-file', help='JSON with name, ra, dec (degrees, J2000), pmra, pmdec (mas/yr), parallax (mas), rv0 (m/s)')
            for k, h in (('ra', 'degrees, J2000'), ('dec', 'degrees, J2000'), ('pmra', 'mas/yr, with cos(dec)'), ('pmdec', 'mas/yr'), ('parallax', 'mas'), ('rv', 'velocity of the star, km/s')): g.add_argument('--' + k, type=float, help=h)
        return p
    def choice(p):
        p.add_argument('--nights', type=_nights, default=60, metavar='N|all|DATES', help='number of nights, spread evenly over the years (default 60), "all", or dates separated by commas'); p.add_argument('--start', help='first date, YYYYMMDD'); p.add_argument('--end', help='last date')
    def fitopt(p): p.add_argument('--profile', help='"v2", or a profile.json (default: the star\'s own)'); p.add_argument('--cores', type=int, default=1, help='CPU cores for the fit (default 1)')
    p = add('run', 'everything: find, extract, fit, combine, report'); choice(p); fitopt(p); p.add_argument('--dry-run', action='store_true', help='only show the plan and the estimate'); p.add_argument('--keep-raw', action='store_true', help='do not delete raw frames (18 MB each)'); p.add_argument('--template-date', help='night to make the template from'); p.add_argument('--mstar', type=float, help='mass of the star in solar masses, for minimum planet masses')
    p = add('find', 'list the public iodine nights and write plan.json'); choice(p)
    p = add('extract', 'fetch and extract the nights of plan.json, one at a time, and make the template'); p.add_argument('--keep-raw', action='store_true'); p.add_argument('--template-date')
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
    return stages.Star(a.star, a.out, a.cache, f)


def _show_plan(S, P, a):
    from . import stages
    e = stages.estimate(S, P, getattr(a, 'cores', 1)); n = sorted(P['nights']); print(f"{S.info['name']}: {P['nights_public']} public iodine nights in the supported set-up; {e['nights']} chosen" + (f" ({n[0]} to {n[-1]})" if n else ''))
    if P['rejected']: print('  left out: ' + ', '.join(f'{v} exposures ({k})' for k, v in P['rejected'].items()))
    print(f"  nights with exposures without iodine (for the template): {len(P['template_nights'])}")
    print(f"  still to fetch: {e['nights_to_fetch']} nights, about {e['frames']} frames, {e['download_mb'] / 1000:.1f} GB in all; raw frames are deleted one by one\n  disk needed: about {e['disk_mb'] / 1000:.2f} GB; time: about {e['seconds'] / 60:.0f} min (download {e['download_s'] / 60:.0f} at 2.5 MB/s, extraction {e['extract_s'] / 60:.0f}, fit {e['fit_s'] / 60:.0f})")
    return e


def _find(S, a):
    from . import stages
    n = a.nights; P = stages.find(S, max_nights=n if isinstance(n, int) and n else None, start=a.start, end=a.end, dates=n if isinstance(n, list) else None)
    if not P['nights']: raise RuntimeError(f"no usable public iodine night of {S.info['name']}" + (f" (left out: {P['rejected']})" if P['rejected'] else ''))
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


def execute(a):
    if a.cmd == 'profile': return _profile(a)
    if a.cmd == 'example':
        from . import example
        return example.run(a.out)
    from . import stages
    S = _star(a)
    if a.cmd in ('run', 'find'):
        P = _find(S, a); e = _show_plan(S, P, a)
        if a.cmd == 'find' or a.dry_run: return
        import shutil
        if shutil.disk_usage(S.dir).free < (e['disk_mb'] + 500) * 1e6: raise RuntimeError(f"not enough disk space: about {e['disk_mb'] / 1000 + .5:.1f} GB must be free")
    if a.cmd in ('run', 'extract'): P = stages.plan(S); stages.make_template(S, P, a.template_date, a.keep_raw); stages.extract(S, P, a.keep_raw)
    if a.cmd == 'fit': stages.do_fit(S, a.profile, a.cores)
    if a.cmd in ('run', 'combine'): stages.do_combine(S, a.profile, a.cores)
    if a.cmd in ('run', 'planets', 'report'): stages.do_planets(S, a.mstar, getattr(a, 'max_planets', 2), a.cmd != 'report')
    if a.cmd in ('run', 'report'): from . import report; print('report: ' + report.make(S))


def main(argv=None):
    a = parser().parse_args(argv)
    try: execute(a); return 0
    except KeyboardInterrupt: print('\nstopped. Give the same command again to go on.', file=sys.stderr); return 130
    except (RuntimeError, ValueError, FileNotFoundError, ImportError) as e:
        if a.debug: raise
        print(f'iodine-c: {e}', file=sys.stderr); return 1


if __name__ == '__main__': sys.exit(main())
