"""Public Keck/HIRES data: find a star's frames in the Keck Observatory Archive (KOA) and fetch them, anonymously.

Politeness: one request at a time (also with many jobs), a pause between requests, listings cached on disk, a plain client name, back-off on errors."""
import contextlib, csv, http.client, io, json, os, time, urllib.error, urllib.parse, urllib.request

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


def _get(url, data=None, timeout=120, tries=4, wait=5, opener=None, take=None):
    """take: function that reads what is wanted from the answer (default: all of it). The connection is closed before the next request may start."""
    with _queue(url): return _fetch(url, data, timeout, tries, wait, opener, take)


def _fetch(url, data, timeout, tries, wait, opener, take=None):
    for k in range(tries):
        try:
            time.sleep(PAUSE)
            with (opener or urllib.request.build_opener()).open(urllib.request.Request(url, data=data, headers=AGENT), timeout=timeout) as r: return take(r) if take else r.read()
        except urllib.error.HTTPError as e:
            if e.code < 500 and e.code != 429 or k == tries - 1: raise ArchiveError(f'{urllib.parse.urlsplit(url).netloc} answered {e.code} {e.reason}') from e
        except (OSError, http.client.IncompleteRead) as e:
            if k == tries - 1: raise ArchiveError(f'no complete answer from {urllib.parse.urlsplit(url).netloc}: {e}') from e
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


CATALOGUES = {'HD': 'HD', 'HR': 'HR', 'HIP': 'HIP', 'GJ': 'GJ', 'GL': 'GJ', 'GLIESE': 'GJ', 'KIC': 'KIC', 'KOI': 'KOI', 'TIC': 'TIC', 'TOI': 'TOI', 'EPIC': 'EPIC', 'SAO': 'SAO', 'TYC': 'TYC'}


def _entry(k):
    """(catalogue, number, rest) of a name such as HD9407, 9407 (HIRES observers leave out HD), GL15A; None for other names."""
    import re
    m = re.fullmatch(r'([A-Z]*)0*(\d+)([A-Z]*)', k)
    if not m or not (m[1] in CATALOGUES or m[1] == '' and (len(m[2]) > 3 or len(m[2]) == 3 and len(m[3]) < 2)): return None      # 61CYG and 109VIR are not HD numbers
    return CATALOGUES.get(m[1], 'HD'), m[2], m[3]


def classify(target, star):
    """'same', 'other' or 'unknown': what a target name in the archive says about the star (names: star['name'] and star['aliases']).
      other    another number of a catalogue in which the star's own number is known (186408 for HD 186427), or a known name of the star plus
               the letter of a companion (75732B for HD 75732; plain name and A are the same star)
      unknown  everything else: free names, and catalogues in which the star's number is not known"""
    t = key(target); al = {key(a) for a in [*star.get('aliases', []), star['name']]} - {''}
    if not t: return 'unknown'
    if t in al or 'HD' + t in al or t[:2] == 'HD' and t[2:] in al: return 'same'
    e = _entry(t); own = [x for x in map(_entry, al) if x and e and x[0] == e[0]]; letter = lambda c: len(c) == 1 and c in 'ABCDEFGH'
    if own and e[1] not in {x[1] for x in own}: return 'other'
    pairs = [(x[2], e[2]) for x in own if x[1] == e[1]] if own else [('', t[len(a):]) for a in al if t.startswith(a)] + [(a[-1], t[-1]) for a in al if len(a) > 3 and a[:-1] == t[:-1] and letter(a[-1])]
    for mine, its in pairs:
        if mine == its or {mine, its} == {'', 'A'}: return 'same'
        if letter(its): return 'other'
    return 'unknown'


SAME_PLACE = 20      # arcsec: median distance up to which exposures with an unknown name are taken as the star itself


def judge(star, rows):
    """Which target names in these exposures are the star? Returns {name: dict(n, median_arcsec, verdict)}, verdict one of
      same, position (unknown name, used because the exposures point at the star), other, elsewhere (unknown name, pointing elsewhere).
    Single pointings scatter by up to about 50 arcsec, their median by less than 20. If no exposure carries a known name of the star, the most
    frequent name at its position is taken as one, so that another number of the same catalogue is recognised."""
    import statistics
    D = {}
    for r in rows: D.setdefault(key(r['targname']), []).append(separation(star, r))
    med = {k: statistics.median([x for x in v if x == x] or [float('inf')]) for k, v in D.items()}; s = dict(star, aliases=[*star.get('aliases', []), star['name']]); adopted = None
    if not any(classify(k, s) == 'same' for k in D):
        c = [k for k in D if k and classify(k, s) == 'unknown' and med[k] <= SAME_PLACE]
        if c: adopted = max(c, key=lambda k: (len(D[k]), k)); s['aliases'].append(adopted)
    out = {}
    for k in D: c = classify(k, s); out[k] = dict(n=len(D[k]), median_arcsec=round(med[k], 1), verdict='position' if k == adopted or c == 'unknown' and med[k] <= SAME_PLACE else 'elsewhere' if c == 'unknown' else c)
    return out, adopted


def find(star, cache, radius=0.03, max_age_days=30, within=None, names=False):
    """All public object frames within `radius` degrees of the star; within: nearer than this many arcsec; names=True: without exposures of other
    stars (judge). Returns dict(iodine={night: [rows]}, template={night: [rows]}, rejected={reason: n}, names=judge(), adopted=name or None)."""
    ra, dec = star['ra'], star['dec']
    rows = cached(os.path.join(cache, f"frames_{key(star['name'])}.json"), lambda: tap(
        f"select {COLS} from koa_hires where contains(point('ICRS',ra,dec),circle('ICRS',{ra:.5f},{dec:.5f},{radius}))=1 and koaimtyp='object' order by koaid"), max_age_days)
    out = dict(iodine={}, template={}, rejected={}); J, out['adopted'] = judge(star, [r for r in rows if not supported(r)]); out['names'] = J
    for r in rows:
        why = supported(r); sep = separation(star, r)
        if not why and within and sep > within: why = f'more than {within:g} arcsec from the star'
        r['sep'] = round(sep, 1) if sep == sep else None
        if not why and names:
            j = J[key(r['targname'])]['verdict']; r['by_position'] = j == 'position' and key(r['targname']) != out['adopted']
            if j in ('other', 'elsewhere'): why = f"target name '{r['targname'].strip()}': " + ('another star' if j == 'other' else 'not a known name of the star, and not at its position')
        if why: out['rejected'][why] = out['rejected'].get(why, 0) + 1; continue
        kind = 'iodine' if r['iodin'].upper().startswith('T') else 'template'; out[kind].setdefault(r['koaid'][3:11], []).append(r)
    return out


def night(date, cache):
    """Every public frame of one UT date."""
    return cached(os.path.join(cache, f'night_{date}.json'), lambda: tap(f"select {COLS} from koa_hires where koaid like 'HI.{date}%' order by koaid"))


def flat_nights(date, days, cache):
    """{night: [quartz frames]} of all nights within `days` of a date."""
    import datetime
    d = datetime.date(int(date[:4]), int(date[4:6]), int(date[6:8])); a, b = ((d + datetime.timedelta(s * days + (s > 0))).strftime('%Y%m%d') for s in (-1, 1)); out = {}
    for r in cached(os.path.join(cache, f'flats_{date}_{days}.json'), lambda: tap(f"select {COLS} from koa_hires where koaid>='HI.{a}' and koaid<'HI.{b}' and koaimtyp='flatlamp' order by koaid")): out.setdefault(r['koaid'][3:11], []).append(r)
    return out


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
    os.makedirs(folder, exist_ok=True); d = _fits(row, _get(GET + urllib.parse.quote(row['filehand']), timeout=300))
    with open(path + '.part', 'wb') as f: f.write(d)
    os.replace(path + '.part', path); return path


def _fits(row, d):
    if d[:6] != b'SIMPLE': raise ArchiveError(f"{row['koaid']}: KOA did not return a FITS file: {d[:150].decode('ascii', 'replace')}")
    return d


BLOCK = 2880      # FITS files consist of blocks of this many bytes


def _until(r, last):
    """The bytes of a FITS file from the open answer r up to the end of extension number `last` (0: the primary part), found from the sizes in the headers.
    Every byte up to there has arrived, or OSError is raised; only a file that is itself shorter (Content-Length) is returned as it is."""
    b = bytearray(); whole = r.headers.get('Content-Length'); whole = int(whole) if whole else None
    class End(Exception): pass
    def more(n):
        end = len(b) + n
        while len(b) < end:
            x = r.read(min(65536, end - len(b)))
            if not x:
                if len(b) == whole: raise End
                raise OSError(f'the connection ended after {len(b)} bytes')
            b.extend(x)
    try:
        for _ in range(last + 1):
            size, start = {}, len(b)
            while True:
                more(BLOCK); cards = [bytes(b[i:i + 80]) for i in range(len(b) - BLOCK, len(b), 80)]
                if len(b) == start + BLOCK and not cards[0].startswith((b'SIMPLE  =', b'XTENSION=')): return bytes(b)      # not a FITS file: the caller says so
                for c in cards:
                    k = c[:8].decode('ascii', 'replace').strip()
                    if k in ('BITPIX', 'PCOUNT', 'GCOUNT') or k[:5] == 'NAXIS': size[k] = int(c[10:].split(b'/')[0])
                if any(c.rstrip() == b'END' for c in cards): break
                if len(b) - start > 1000 * BLOCK: raise OSError('a FITS header without end')
            n = 1 if size.get('NAXIS') else 0
            for i in range(size.get('NAXIS', 0)): n *= size[f'NAXIS{i + 1}']
            more(-(-(abs(size.get('BITPIX', 8)) // 8 * size.get('GCOUNT', 1) * (size.get('PCOUNT', 0) + n)) // BLOCK) * BLOCK)
    except End: pass
    except (KeyError, ValueError) as e: raise OSError(f'a FITS header that cannot be read: {e}') from e
    return bytes(b)


def frame(row, folder, last=None):
    """The bytes of a raw frame, and whether they are only the first part of the file. A complete file in the folder is used; else it is fetched and stored there.
    With `last` it is fetched only up to the end of extension number `last`; this part stays in memory and is never written to the disk."""
    path = os.path.join(folder, row['koaid'] + '.fits')
    if last is not None and not (os.path.exists(path) and _complete(path)): return _fits(row, _get(GET + urllib.parse.quote(row['filehand']), timeout=300, take=lambda r: _until(r, last))), True
    with open(download(row, folder), 'rb') as f: return f.read(), False
