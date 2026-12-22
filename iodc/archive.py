"""Public Keck/HIRES data: find a star's frames in the Keck Observatory Archive (KOA) and fetch them, anonymously.

Politeness: one request at a time, a pause between requests, listings cached on disk, a plain client name, back-off on errors."""
import csv, io, json, os, time, urllib.error, urllib.parse, urllib.request

TAP = 'https://koa.ipac.caltech.edu/TAP'
GET = 'https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand='
SIMBAD = 'https://simbad.cds.unistra.fr/simbad/sim-tap/sync'
COLS = 'koaid,filehand,targname,ra,dec,date_obs,ut,elaptime,iodin,deckname,fil1name,koaimtyp,echangl,xdangl,xdname,binning,progid,progpi,sig2nois,airmass'
AGENT = {'User-Agent': 'iodine-c (public archive access)'}
PAUSE = 0.5
HERE = os.path.dirname(os.path.abspath(__file__))


class ArchiveError(RuntimeError):
    pass


def _get(url, data=None, timeout=120, tries=4, wait=5, opener=None):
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


def resolve(name, cache=None):
    """Coordinates (J2000, degrees), proper motion (mas/yr), parallax (mas), velocity (m/s) and spectral type of a star.
    Looks in the bundled list first, then asks SIMBAD."""
    k = key(name); known = {key(a): dict(s, name=s['name']) for s in json.load(open(os.path.join(HERE, 'ref', 'stars.json'))) for a in s['aliases']}
    if k in known: return known[k]
    def ask():
        safe = ' '.join(name.replace("'", "''").split())
        q = f"select main_id,ra,dec,pmra,pmdec,plx_value,rvz_radvel,sp_type from basic join ident on oidref=oid where id='{safe}'"
        try: txt = _get(SIMBAD + '?' + urllib.parse.urlencode(dict(request='doQuery', lang='adql', format='csv', query=q)), tries=2).decode()
        except ArchiveError as e: raise ArchiveError(f'SIMBAD cannot be reached ({e}). Try later, or give the star yourself: --star-file star.json (see docs/tutorial.md)') from e
        rows = list(csv.DictReader(io.StringIO(txt)))
        if not rows: raise ArchiveError(f"SIMBAD does not know '{name}'. Check the spelling, or use --star-file")
        r = rows[0]; f = lambda c, d=0.0: float(r[c]) if r[c] else d
        return dict(name=name, aliases=[name], ra=f('ra'), dec=f('dec'), pmra=f('pmra'), pmdec=f('pmdec'), parallax=f('plx_value'), rv0=1000 * f('rvz_radvel'), sptype=r['sp_type'], source='SIMBAD')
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


def find(star, cache, radius=0.03, max_age_days=30):
    """All public object frames within `radius` degrees of the star. Returns dict(iodine={night: [rows]}, template={night: [rows]}, rejected={reason: n})."""
    ra, dec = star['ra'], star['dec']
    rows = cached(os.path.join(cache, f"frames_{key(star['name'])}.json"), lambda: tap(
        f"select {COLS} from koa_hires where contains(point('ICRS',ra,dec),circle('ICRS',{ra:.5f},{dec:.5f},{radius}))=1 and koaimtyp='object' order by koaid"), max_age_days)
    out = dict(iodine={}, template={}, rejected={})
    for r in rows:
        why = supported(r)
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


def download(row, folder):
    """Fetch one raw frame; returns the path. The file appears only when complete."""
    path = os.path.join(folder, row['koaid'] + '.fits')
    if os.path.exists(path): return path
    os.makedirs(folder, exist_ok=True); d = _get(GET + urllib.parse.quote(row['filehand']), timeout=300)
    if d[:6] != b'SIMPLE': raise ArchiveError(f"{row['koaid']}: KOA did not return a FITS file: {d[:150].decode('ascii', 'replace')}")
    open(path + '.part', 'wb').write(d); os.replace(path + '.part', path); return path
