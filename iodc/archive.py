"""Public Keck/HIRES data: find a star's frames in the Keck Observatory Archive (KOA) and fetch them, anonymously.

Politeness: one request at a time (also with many jobs), a pause between requests, listings cached on disk, a plain client name, back-off on errors."""
import contextlib, csv, io, json, os, time, urllib.error, urllib.parse, urllib.request

KOA = 'https://koa.ipac.caltech.edu/'
TAP = KOA + 'TAP'
GET = KOA + 'cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand='
SIMBAD = 'https://simbad.cds.unistra.fr/simbad/sim-tap/sync'
MAST = 'https://mast.stsci.edu/api/v0/invoke'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
COLS = 'koaid,filehand,targname,ra,dec,date_obs,ut,elaptime,iodin,deckname,fil1name,koaimtyp,echangl,xdangl,xdname,binning,progid,progpi,sig2nois,airmass'
AGENT = {'User-Agent': 'iodine-c (public archive access)'}
PAUSE = 0.5
HERE = os.path.dirname(os.path.abspath(__file__))


class ArchiveError(RuntimeError):
    pass


@contextlib.contextmanager
def _queue(url):
    """One request at a time to KOA from this machine and user, however many jobs or programs are running."""
    if not url.startswith(KOA): yield; return
    import fcntl, tempfile
    f = os.open(os.path.join(tempfile.gettempdir(), f'iodine-c-koa-{os.getuid()}.lock'), os.O_CREAT | os.O_RDWR | getattr(os, 'O_NOFOLLOW', 0), 0o600)
    try: fcntl.flock(f, fcntl.LOCK_EX); yield
    finally: os.close(f)


def _get(url, data=None, timeout=120, tries=4, wait=5, opener=None):
    with _queue(url): return _fetch(url, data, timeout, tries, wait, opener)


def _fetch(url, data, timeout, tries, wait, opener):
    for k in range(tries):
        try:
            time.sleep(PAUSE); r = (opener or urllib.request.build_opener()).open(urllib.request.Request(url, data=data, headers=AGENT), timeout=timeout); return r.read()
        except urllib.error.HTTPError as e:
            if e.code < 500 and e.code != 429 or k == tries - 1: raise ArchiveError(f'{urllib.parse.urlsplit(url).netloc} answered {e.code} {e.reason}') from e
        except OSError as e:
            if k == tries - 1: raise ArchiveError(f'no answer from {urllib.parse.urlsplit(url).netloc}: {e}') from e
        time.sleep(wait * 2 ** k)


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *a, **k): return None


def tap(adql, timeout=600):
    """Asynchronous query of the KOA table service; list of dicts."""
    data = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', PHASE='RUN', QUERY=adql)).encode()
    try: job = urllib.request.build_opener(_NoRedirect).open(urllib.request.Request(TAP + '/async', data=data, headers=AGENT), timeout=60).headers['Location']
    except urllib.error.HTTPError as e:
        job = e.headers.get('Location')
        if not job: raise ArchiveError(f'KOA refused the query: {e}') from e
    except OSError as e: raise ArchiveError(f'no answer from KOA: {e}') from e
    t0 = time.time(); wait = 1.0
    while True:
        phase = _get(job + '/phase').decode().strip()
        if phase == 'COMPLETED': break
        if phase in ('ERROR', 'ABORTED'): raise ArchiveError('KOA query failed: ' + _get(job + '/error').decode()[:300])
        if time.time() - t0 > timeout: raise ArchiveError('KOA query timed out')
        time.sleep(wait); wait = min(wait * 1.5, 10)
    rows = list(csv.DictReader(io.StringIO(_get(job + '/results/result', timeout=300).decode())))
    for r in rows:
        for k in r: r[k] = (r[k] or '').strip().strip('"')
        r['koaid'] = r['koaid'].replace('.fits', '')
    return rows


def cached(path, fn, max_age_days=None):
    if os.path.exists(path) and (max_age_days is None or time.time() - os.path.getmtime(path) < 86400 * max_age_days): return json.load(open(path))
    r = fn(); os.makedirs(os.path.dirname(path), exist_ok=True); json.dump(r, open(path + '.tmp', 'w')); os.replace(path + '.tmp', path); return r


def key(name):
    """'HD 9407' -> 'HD9407' (used for folder names and comparisons)."""
    return ''.join(c for c in name.upper() if c.isalnum())


def _simbad(name):
    safe = ' '.join(name.replace("'", "''").split())
    q = f"select main_id,ra,dec,pmra,pmdec,plx_value,rvz_radvel,sp_type from basic join ident on oidref=oid where id='{safe}'"
    rows = list(csv.DictReader(io.StringIO(_get(SIMBAD + '?' + urllib.parse.urlencode(dict(request='doQuery', lang='adql', format='csv', query=q)), tries=2).decode())))
    if not rows: return None
    r = rows[0]; f = lambda c: float(r[c]) if r[c] else 0.0
    if not (r['pmra'] and r['plx_value'] and r['rvz_radvel']): raise ArchiveError(f'SIMBAD has no proper motion, parallax or velocity for {name}')
    return dict(name=name, aliases=[name], ra=f('ra'), dec=f('dec'), pmra=f('pmra'), pmdec=f('pmdec'), parallax=f('plx_value'), rv0=1000 * f('rvz_radvel'), sptype=r['sp_type'], source='SIMBAD')


def _gaia(name):
    """Position from the MAST name service, then proper motion, parallax and velocity of the brightest Gaia DR3 star there, moved to the year 2000."""
    import math
    req = json.dumps(dict(service='Mast.Name.Lookup', params=dict(input=name, format='json'), format='json')); r = json.loads(_get(MAST + '?' + urllib.parse.urlencode(dict(request=req)), tries=2)).get('resolvedCoordinate') or []
    if not r: return None
    ra, dec = float(r[0]['ra']), float(r[0]['decl'])
    q = f"select top 1 source_id,ra,dec,pmra,pmdec,parallax,radial_velocity,phot_g_mean_mag from gaiadr3.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra:.6f},{dec:.6f},0.017)) and parallax is not null order by phot_g_mean_mag"
    rows = list(csv.DictReader(io.StringIO(_get(GAIA + '?' + urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q)), tries=2).decode())))
    if not rows or float(rows[0]['phot_g_mean_mag']) > 12 or not rows[0]['radial_velocity']: raise ArchiveError(f'no bright Gaia star with a velocity at the position of {name} (Gaia lacks the very brightest stars)')
    g = {k: float(v) for k, v in rows[0].items() if k != 'source_id'}; d0 = g['dec'] - 16 * g['pmdec'] / 3.6e6; r0 = g['ra'] - 16 * g['pmra'] / 3.6e6 / math.cos(math.radians(g['dec']))
    if math.hypot((r0 - ra) * math.cos(math.radians(dec)), d0 - dec) * 3600 > 5: raise ArchiveError(f'the brightest Gaia star near {name} is not at its position')
    return dict(name=name, aliases=[name], ra=r0, dec=d0, pmra=g['pmra'], pmdec=g['pmdec'], parallax=g['parallax'], rv0=1000 * g['radial_velocity'], sptype='', source='Gaia DR3 ' + rows[0]['source_id'] + ', name from MAST')


def resolve(name, cache=None):
    """Coordinates (J2000, degrees), proper motion (mas/yr), parallax (mas), velocity (m/s) of a star: from the bundled list, else SIMBAD,
    else MAST and Gaia. The source is kept with the result."""
    k = key(name); known = {key(a): dict(s, name=s['name']) for s in json.load(open(os.path.join(HERE, 'ref', 'stars.json'))) for a in s['aliases']}
    if k in known: return known[k]
    def ask():
        why = []
        for f in (_simbad, _gaia):
            try: r = f(name)
            except (ArchiveError, ValueError, KeyError) as e: why.append(str(e)); continue
            if r: return r
            why.append(f"{'SIMBAD' if f is _simbad else 'MAST'} does not know this name")
        raise ArchiveError(f"cannot look up '{name}' ({'; '.join(why)}). Give the star by hand: --ra --dec --pmra --pmdec --parallax --rv (degrees, mas/yr, mas, km/s)")
    return cached(os.path.join(cache, f'star_{k}.json'), ask) if cache else ask()


def num(x, d=float('nan')):
    try: return float(x)
    except (TypeError, ValueError): return d


def supported(r):
    """'' if the frame's set-up is supported, else the reason."""
    if r['koaid'][3:11] < '20040819': return 'before the August 2004 detector'
    if r['binning'].replace(' ', '') != '3,1': return 'binning ' + (r['binning'] or 'unknown')
    if not (abs(num(r['xdangl']) + 0.10) < 0.03 and abs(num(r['echangl']) + 0.02) < 0.03): return 'other grating angles'
    return ''


def separation(star, r):
    """Distance (arcsec) of the telescope position of a frame from the star, with the star's proper motion. Good pointings lie within about 50."""
    import math
    y = int(r['koaid'][3:7]) + int(r['koaid'][7:9]) / 12 - 2000; dec = star['dec'] + star['pmdec'] * y / 3.6e6; c = math.cos(math.radians(dec)); return 3600 * math.hypot((num(r['ra']) - star['ra'] - star['pmra'] * y / 3.6e6 / c) * c, num(r['dec']) - dec)


def find(star, cache, radius=0.03, max_age_days=30, within=None):
    """All public object frames within `radius` degrees of the star; within: nearer than this many arcsec. Returns dict(iodine={night: [rows]}, template={night: [rows]}, rejected={reason: n})."""
    ra, dec = star['ra'], star['dec']
    rows = cached(os.path.join(cache, f"frames_{key(star['name'])}.json"), lambda: tap(
        f"select {COLS} from koa_hires where contains(point('ICRS',ra,dec),circle('ICRS',{ra:.5f},{dec:.5f},{radius}))=1 and koaimtyp='object' order by koaid"), max_age_days)
    out = dict(iodine={}, template={}, rejected={})
    for r in rows:
        why = supported(r); sep = separation(star, r)
        if not why and within and sep > within: why = f'more than {within:g} arcsec from the star'
        r['sep'] = round(sep, 1) if sep == sep else None
        if why: out['rejected'][why] = out['rejected'].get(why, 0) + 1; continue
        kind = 'iodine' if r['iodin'].upper().startswith('T') else 'template'; out[kind].setdefault(r['koaid'][3:11], []).append(r)
    return out


def night(date, cache):
    """Every public frame of one UT date."""
    return cached(os.path.join(cache, f'night_{date}.json'), lambda: tap(f"select {COLS} from koa_hires where koaid like 'HI.{date}%' order by koaid"))


def flats(listing, frame, n=10):
    """Quartz flats of the night with the grating angles of `frame`, iodine out: the middle of the longest unbroken sequence."""
    F = [r for r in listing if r['koaimtyp'] == 'flatlamp' and r['iodin'].upper().startswith('F') and not supported(r) and r['deckname'][:1] in ('B', 'C')
         and abs(num(r['echangl']) - num(frame['echangl'])) < 2.6e-4 and abs(num(r['xdangl']) - num(frame['xdangl'])) < 2.6e-3 and 0.5 <= num(r['elaptime']) <= 30]
    runs = []
    for r in sorted(F, key=lambda r: r['koaid']):
        if runs and runs[-1][-1]['deckname'] == r['deckname'] and float(r['koaid'][12:]) - float(runs[-1][-1]['koaid'][12:]) < 180: runs[-1].append(r)
        else: runs.append([r])
    if not runs: return []
    r = max(runs, key=len); a = max(0, len(r) // 2 - n // 2); return r[a:a + n]


def _complete(path):
    """A whole FITS file consists of blocks of 2880 bytes and starts with SIMPLE. (A frame that is cut short elsewhere fails when it is read.)"""
    n = os.path.getsize(path)
    with open(path, 'rb') as f: return n > 1e6 and n % 2880 == 0 and f.read(6) == b'SIMPLE'


def download(row, folder):
    """The path of one raw frame, <KOAID>.fits. Fetched only if it is not already in the folder; the file appears only when complete."""
    path = os.path.join(folder, row['koaid'] + '.fits')
    if os.path.exists(path) and _complete(path): return path
    os.makedirs(folder, exist_ok=True); d = _get(GET + urllib.parse.quote(row['filehand']), timeout=300)
    if d[:6] != b'SIMPLE': raise ArchiveError(f"{row['koaid']}: KOA did not return a FITS file: {d[:150].decode('ascii', 'replace')}")
    with open(path + '.part', 'wb') as f: f.write(d)
    os.replace(path + '.part', path); return path
