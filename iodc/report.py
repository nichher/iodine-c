"""One HTML file per star: velocities, signals, activity, quality, settings and provenance. No request leaves the page: styles, script and
charts (SVG) are inside. Reads only the files of the star's folder (docs/schema.md)."""
import html, json, os, time
import numpy as np
from . import activity, flags, planets, profile, stages

E = lambda x: html.escape(str(x))
CSS = """
:root{color-scheme:light;--bg:#fff;--ink:#191919;--ink2:#5c5c5c;--grid:#e6e6e6;--axis:#b5b5b5;--s1:#257de0;--s2:#f47230;--s3:#00b894;--box:#f6f7f8;--warn:#8a4b00}
@media(prefers-color-scheme:dark){:root{color-scheme:dark;--bg:#191919;--ink:#efefef;--ink2:#a6a6a6;--grid:#333;--axis:#666;--s1:#338ced;--s2:#e76624;--s3:#00a888;--box:#232323;--warn:#f0b060}}
*{box-sizing:border-box}td:first-child{white-space:nowrap}body{background:var(--bg);color:var(--ink);font:16px/1.5 system-ui,sans-serif;margin:0 auto;max-width:960px;padding:24px 16px 80px}
h1{font-size:1.9rem;margin:.2em 0}h2{font-size:1.3rem;margin:2.2em 0 .4em}h3{font-size:1rem;margin:1.4em 0 .2em}p{max-width:72ch}.sub{color:var(--ink2)}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:12px;margin:18px 0}.tile{background:var(--box);padding:12px 14px;border-radius:6px}.tile b{display:block;font-size:1.45rem;font-weight:600}.tile span{color:var(--ink2);font-size:.86rem}
svg{width:100%;height:auto;display:block}svg text{fill:var(--ink2);font:12px system-ui,sans-serif}.ax{stroke:var(--axis)}.gr{stroke:var(--grid)}.p1{fill:var(--s1);stroke:var(--bg);stroke-width:1.5}.p2{fill:var(--bg);stroke:var(--s2);stroke-width:2}.e{stroke:var(--s1);opacity:.55}.e2{stroke:var(--s2);opacity:.7}.l1{stroke:var(--s1);fill:none;stroke-width:1.4}.l2{stroke:var(--s2);fill:none;stroke-width:2}.th{stroke:var(--ink2);stroke-dasharray:4 4}
.wrap{overflow-x:auto}table{border-collapse:collapse;font-size:.86rem;font-variant-numeric:tabular-nums;width:100%}th,td{text-align:left;padding:4px 10px 4px 0;border-bottom:1px solid var(--grid);vertical-align:top}th{color:var(--ink2);font-weight:600}
td.w{overflow-wrap:anywhere;min-width:14ch}details{margin:.8em 0}summary{cursor:pointer}.c{color:var(--warn)}code{overflow-wrap:anywhere}
#tip{position:fixed;pointer-events:none;background:var(--ink);color:var(--bg);padding:4px 8px;border-radius:4px;font-size:.82rem;white-space:pre;display:none;z-index:9}"""
JS = """const t=document.getElementById('tip');document.addEventListener('pointermove',e=>{const h=e.target.closest&&e.target.closest('[data-t]');if(!h){t.style.display='none';return}t.textContent=h.dataset.t;t.style.display='block';
t.style.left=Math.min(e.clientX+12,innerWidth-t.offsetWidth-8)+'px';t.style.top=(e.clientY+16+t.offsetHeight>innerHeight?e.clientY-t.offsetHeight-10:e.clientY+16)+'px'})"""


def ticks(lo, hi, n=6):
    s = (hi - lo) / n or 1; m = 10 ** np.floor(np.log10(s)); s = m * min((1, 2, 2.5, 5, 10), key=lambda k: abs(k * m - s)); a = np.arange(np.ceil(lo / s - 1e-9), np.floor(hi / s + 1e-9) + 1) * s; return [0.0 if abs(x) < s * 1e-6 else float(x) for x in a]


class Plot:
    """A small SVG chart: points with errors, lines, thresholds; linear or logarithmic x."""

    def __init__(self, x, y, xlabel, ylabel, h=280, log=False, label=''):
        self.w, self.h, self.L, self.R, self.T, self.B = 900, h, 76, 14, 12, 44; self.log = log; f = (lambda v: np.log10(np.asarray(v, float))) if log else (lambda v: np.asarray(v, float)); self.f = f
        a, b = float(np.nanmin(f(x))), float(np.nanmax(f(x))); p = 0 if log else 0.03 * (b - a or 1); self.x0, self.x1 = a - p, b + p if b > a else a + 1; a, b = float(np.nanmin(y)), float(np.nanmax(y)); p = 0.06 * (b - a or 1); self.y0, self.y1 = a - p, b + p
        self.s = []; X = [10.0 ** k * m for k in range(-3, 6) for m in (1, 2, 5) if self.x0 <= np.log10(10.0 ** k * m) <= self.x1] if log else ticks(self.x0, self.x1, 7)
        for v in ticks(self.y0, self.y1, 5): self.s.append(f'<line class="gr" x1="{self.L}" x2="{self.w - self.R}" y1="{self.Y(v):.1f}" y2="{self.Y(v):.1f}"/><text x="{self.L - 6}" y="{self.Y(v) + 4:.1f}" text-anchor="end">{v:.6g}</text>')
        for v in X: self.s.append(f'<text x="{self.X(v):.1f}" y="{h - self.B + 17}" text-anchor="middle">{v:.6g}</text>')
        self.s.append(f'<line class="ax" x1="{self.L}" x2="{self.w - self.R}" y1="{h - self.B}" y2="{h - self.B}"/><text x="{(self.L + self.w - self.R) / 2}" y="{h - 6}" text-anchor="middle">{E(xlabel)}</text><text transform="translate(13 {(self.T + h - self.B) / 2}) rotate(-90)" text-anchor="middle">{E(ylabel)}</text>'); self.label = label or f'{ylabel} against {xlabel}'

    def X(self, v): return self.L + (float(self.f(v)) - self.x0) / (self.x1 - self.x0) * (self.w - self.L - self.R)
    def Y(self, v): return self.T + (self.y1 - float(v)) / (self.y1 - self.y0) * (self.h - self.T - self.B)

    def points(self, x, y, e=None, tips=None, second=None, r=4):
        for i in range(len(x)):
            if not np.isfinite(y[i]): continue
            u, v = self.X(x[i]), self.Y(y[i]); k = second is not None and second[i]
            if e is not None and np.isfinite(e[i]): self.s.append(f'<line class="{"e2" if k else "e"}" x1="{u:.1f}" x2="{u:.1f}" y1="{max(self.Y(y[i] + e[i]), self.T):.1f}" y2="{min(self.Y(y[i] - e[i]), self.h - self.B):.1f}"/>')
            self.s.append(f'<circle class="{"p2" if k else "p1"}" cx="{u:.1f}" cy="{v:.1f}" r="{r}"/>' + (f'<circle cx="{u:.1f}" cy="{v:.1f}" r="11" fill="transparent" data-t="{E(tips[i])}"/>' if tips else ''))
        return self

    def line(self, x, y, cls='l1'):
        m = np.isfinite(y); self.s.append(f'<polyline class="{cls}" points="' + ' '.join(f'{self.X(a):.1f},{self.Y(b):.1f}' for a, b in zip(np.asarray(x)[m], np.asarray(y)[m])) + '"/>'); return self

    def level(self, y, text):
        if self.y0 <= y <= self.y1: self.s.append(f'<line class="th" x1="{self.L}" x2="{self.w - self.R}" y1="{self.Y(y):.1f}" y2="{self.Y(y):.1f}"/><text x="{self.w - self.R - 4}" y="{self.Y(y) - 4:.1f}" text-anchor="end">{E(text)}</text>')
        return self

    def mark(self, x, text): self.s.append(f'<line class="th" x1="{self.X(x):.1f}" x2="{self.X(x):.1f}" y1="{self.T}" y2="{self.h - self.B}"/><text x="{self.X(x) + 4:.1f}" y="{self.T + 11}">{E(text)}</text>'); return self
    def svg(self): return f'<svg viewBox="0 0 {self.w} {self.h}" role="img" aria-label="{E(self.label)}">' + ''.join(self.s) + '</svg>'


def table(head, rows, wide=()):
    return '<div class="wrap"><table><thead><tr>' + ''.join(f'<th>{E(h)}</th>' for h in head) + '</tr></thead><tbody>' + ''.join('<tr>' + ''.join(f'<td{" class=w" if j in wide else ""}>{E(c)}</td>' for j, c in enumerate(r)) + '</tr>' for r in rows) + '</tbody></table></div>'


def thin(f, p, n=1800):
    """The highest value in each of n bins, so that no peak is lost when a long periodogram is drawn."""
    if len(f) <= n: return f, p
    x = np.log10(f); b = np.clip(((x - x[0]) / (x[-1] - x[0]) * n).astype(int), 0, n - 1); k = np.array([np.flatnonzero(b == i)[np.argmax(p[b == i])] for i in np.unique(b)]); return f[k], p[k]


RELIABLE = {'H-alpha index': 'checked against published values of the same exposures; follows real changes in an active star', 'S index (Ca II)': 'checked against published values of the same exposures; corrected for blue light lost at the slit',
            'line width': 'experimental: no published series to check it against; use it only as a hint', 'chromatic index': 'weak: the iodine region covers only 5050 to 6210 A, so only strong effects show'}


def make(S):
    N = stages.read_csv(S.path('night.csv')); A = {k: np.asarray(v) for k, v in stages.read_csv(S.path('activity.csv')).items()}; Z = np.load(S.path('chunks.npz')); R = json.load(open(S.path('result.json'))); PL = json.load(open(S.path('planets.json'))) if os.path.exists(S.path('planets.json')) else {}; prof = profile.load(S.path('profile.json'))
    plan = json.load(open(S.path('plan.json'))) if os.path.exists(S.path('plan.json')) else dict(rejected={}, nights={}); info = R['star']; t, v, e, ph = (N[k] for k in ('bjd_tdb', 'rv_ms', 'err_ms', 'err_photon_ms')); ok = np.isfinite(v); year = 2000 + (t - 2451544.5) / 365.25; fl = N['flags'] if isinstance(N['flags'], list) else [''] * len(t); fl = [f.split() for f in fl]
    day = [str(x).split('_')[0] for x in Z['night']]; date = [f'{d[:4]}-{d[4:6]}-{d[6:]}' if len(d) == 8 and d.isdigit() else d for d in day]; tips = [f'{date[i]}\n{v[i]:.2f} ± {e[i]:.2f} m/s' + (f'\n{", ".join(fl[i])}' if fl[i] else '') for i in range(len(t))]; flagged = np.array([bool(f) for f in fl]); H = []; w = H.append
    P = PL.get('planets', []); P_ok = [q for q in P if planets.covered(q['P'], t[ok])]; par = np.array(PL.get('params', []))
    other = [a for a in info.get('aliases', []) if a != info['name'] and not a.isdigit()][:2]; w(f'<h1>{E(info["name"])}{E(" (" + ", ".join(other) + ")") if other else ""}</h1><p class="sub">Barycentric radial velocities (the motion of the Earth is removed) from public Keck/HIRES iodine spectra. Made {time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime())} with iodine-c {E(R["versions"].get("iodine-c", ""))}.</p>')
    w('<div class="tiles">' + ''.join(f'<div class="tile"><b>{E(a)}</b><span>{E(b)}</span></div>' for a, b in ((int(ok.sum()), f'nights, {year[ok].min():.1f} to {year[ok].max():.1f}'), (f'{np.std(v[ok]):.1f} m/s', 'scatter of the velocities'), (f'{np.median(e[ok]):.1f} m/s', 'typical error of a night'), (f'{np.median(ph[ok]):.1f} m/s', 'of which photon noise'), (len(P_ok), 'measured period' + ('' if len(P_ok) == 1 else 's')))) + '</div>')
    span = np.ptp(t[ok]); known = P_ok
    if known: w('<p>' + ' '.join(f'A signal with a period of {q["P"]:.5g} days and an amplitude of {q["K"]:.1f} ± {q["K_err"]:.1f} m/s stands out.' + (' There are reasons for caution, listed below.' if q['cautions'] else '') for q in known) + '</p>')
    if len(known) < len(P): w(f'<p class="c">There is also a slow change of the velocity. It takes too long for the {span:.0f} days covered here: its period, amplitude and mass cannot be measured from this data and must not be used.</p>')
    if P: pass
    elif 'planets' in PL: w('<p>No period stands out: the strongest one could easily come from noise.</p>')
    w('<h2>Velocities</h2>'); p = Plot(year[ok], np.r_[v[ok] - e[ok], v[ok] + e[ok]], 'year', 'barycentric velocity (m/s)', 320); p.points(year, v, e, tips, flagged); w(p.svg())
    w(f'<p class="sub">Barycentric velocities, average subtracted; the absolute value ({R["rv_absolute_ms"] / 1000:.3f} km/s) is good to a few hundred m/s only.' + (' Orange rings: nights with a quality flag (see below).' if flagged.any() else '') + f' Error bars: the pieces of spectrum of each night, split at random into halves, disagree by {R["half_split_ms"]:.2f} m/s; the errors from the fit were multiplied by {R["err_scale"]:.2f} to match' + (', and 1 m/s was added (in quadrature) for what all pieces of a night have in common on quiet stars' if prof['base'] != 'v2' else '') + '. For some stars the true errors are larger still: for 55 Cnc by a factor of about 1.7, for a reason not yet known.' + '</p>')
    w('<details><summary>Table of velocities</summary>' + table(('date', 'BJD (TDB)', 'barycentric velocity m/s', 'error', 'photon error', 'pieces', 'S/N', 'flags'), [(date[i], f'{t[i]:.5f}', f'{v[i]:.2f}', f'{e[i]:.2f}', f'{ph[i]:.2f}', int(N['n_chunks'][i]), f'{N["snr"][i]:.0f}', ' '.join(fl[i])) for i in range(len(t))]) + '</details>')
    if ok.sum() >= 8:
        w('<h2>Periods</h2>'); g = planets.periodogram(t[ok], v[ok], e[ok], nboot=300); f, pw = thin(g['freq'], g['power']); p = Plot(1 / f, np.r_[0, pw, g['levels'][0.01] * 1.05], 'period (days)', 'power', 250, True)
        [p.level(y, f'{100 * q:g}% false-alarm level') for q, y in g['levels'].items()]; p.line(1 / f, pw); [p.mark(q['P'], f'{q["P"]:.4g} d') for q in known]; w(p.svg())
        w('<p class="sub">How well a sine wave of each period fits the velocities. A peak above the 1% line would appear in fewer than 1 of 100 shuffled versions of the data.</p>'); f, pw = thin(g['freq'], planets.window(t[ok], g['freq'])); w('<h3>Pattern of the observing dates</h3>' + Plot(1 / f, np.r_[0, pw], 'period (days)', 'window', 170, True).line(1 / f, pw).svg() + '<p class="sub">Peaks here are made by the dates alone. A real signal can show up again at periods shifted by these.</p>')
        for i, q in enumerate(P):
            rest = v[ok] - planets.model(t[ok], par, len(P), False, PL.get('t0', 0)) + planets.orbit(t[ok], *par[5 * i:5 * i + 5]); fo = np.mod((t[ok] - q['Tc']) / q['P'] + .5, 1) - .5; x = np.linspace(-.5, .5, 300); y = planets.orbit(q['Tc'] + x * q['P'], *par[5 * i:5 * i + 5])
            if q not in P_ok: w(f'<h3>Signal {i + 1}: slow change</h3><p class="c">The data cover {span:.0f} days, which is less than one and a half turns of any orbit that would fit. The long period is not usable: no period, amplitude or mass is given here. The curve is only used to remove the slow change before looking for shorter periods.</p>' + ('<ul>' + ''.join(f'<li>{E(c)}</li>' for c in q['cautions'][1:]) + '</ul>' if q['cautions'][1:] else '')); continue
            w(f'<h3>Signal {i + 1}: {q["P"]:.5g} days</h3>'); p = Plot([-.5, .5], np.r_[rest - e[ok], rest + e[ok], y], 'orbital phase (0 = passing in front of the star, if it does)', 'velocity (m/s)', 260); p.line(x, y, 'l2').points(fo, rest, e[ok], [tips[k] for k in np.flatnonzero(ok)]); w(p.svg())
            w(table(('quantity', 'value'), [('period', f'{q["P"]:.5f} ± {q["P_err"]:.5f} days'), ('amplitude K', f'{q["K"]:.2f} ± {q["K_err"]:.2f} m/s'), ('eccentricity', f'{q["e"]:.2f} ± {q["e_err"]:.2f}' if q['e'] > 0 else '0 (circular orbit assumed)'), ('time of conjunction', f'BJD {q["Tc"]:.3f} ± {q["Tc_err"]:.3f}'), ('false-alarm probability', f'{"less than " if q["fap"] < .004 else ""}{q["fap"]:.2g}')] + ([('minimum mass', f'{q["msini_earth"]:.1f} Earth masses (star of {PL["mstar"]} solar masses)')] if 'msini_earth' in q else [])))
            w('<p class="c">Reasons for caution</p><ul>' + ''.join(f'<li>{E(c)}</li>' for c in q['cautions']) + '</ul>' if q['cautions'] else '<p>No warning: the period matches no activity indicator, no other signal\'s alias, and no calendar rhythm.</p>')
        L = PL.get('limits')
        if L: K = np.array(L['K']); m = np.isfinite(K); w('<h3>What could have been missed</h3>' + (Plot(np.array(L['period'])[m], np.r_[0, K[m]], 'period (days)', 'amplitude (m/s)', 220, True).line(np.array(L['period'])[m], K[m]).svg() if m.any() else '') + '<p class="sub">Smallest amplitude found in 90% of trials when sine waves are added to these very nights' + (' after removing the signals above' if P else '') + '. Planets below the line could have escaped.</p>')
    w('<h2>Stellar activity</h2><p>Starspots can imitate a planet. They also change the lines of the star; a planet does not.</p>'); T = activity.table(A)
    for k, (x, s) in T.items():
        m = np.isfinite(x)
        if m.sum() < 2: continue
        from scipy.stats import spearmanr
        q = m & ok; r = spearmanr(x[q], v[q]) if q.sum() > 5 else (np.nan, np.nan); w(f'<h3>{E(k)}</h3>' + Plot(year[m], np.r_[x[m] - s[m], x[m] + s[m]], 'year', k, 190).points(year, x, s, [f'{date[i]}\n{x[i]:.4g} ± {s[i]:.2g}' for i in range(len(x))]).svg() + f'<p class="sub">Reliability: {E(RELIABLE.get(k, ""))}.' + (f' Rank correlation with the velocities {r[0]:+.2f} (chance {100 * r[1]:.2g}%).' if np.isfinite(r[0]) else '') + '</p>')
    if not T: w('<p>No activity measurement is available for these spectra.</p>')
    rot = PL.get('rotation')
    if rot: w(f'<p>Rotation: ' + (f'the {E(rot["indicator"])} repeats every {rot["P"]:.1f} days (false-alarm probability {rot["fap"]:.2g}); this may be the rotation period.' if rot['fap'] < 0.01 else f'no rotation period found (best {rot["P"]:.1f} days, false-alarm probability {rot["fap"]:.2g}).') + '</p>')
    w('<h2>Quality</h2>'); rows = [(date[i], ' '.join(fl[i]), flags.explain(fl[i])) for i in range(len(t)) if fl[i]]; fail = [(o['date'], o['frame'], o['why']) for o in failures(S)]
    w((table(('date', 'flag', 'meaning'), rows, (2,)) if rows else '<p>No night has a quality flag.</p>') + (f'<h3>Exposures left out</h3>' + table(('date', 'exposure', 'reason'), fail, (2,)) if fail else '') + '<p class="sub">Flags come from the light on the detector, the header and the positions of Sun and Moon, never from the velocity.</p>')
    lam, sc = Z['wavelength'], Z['scatter']; m = np.isfinite(sc) & np.isfinite(lam); top = np.nanpercentile(sc[m], 98) if m.any() else 1; w(f'<h3>Pieces of spectrum</h3>' + Plot(lam[m], np.r_[0, np.clip(sc[m], 0, top)], 'wavelength (Å)', 'night-to-night scatter (m/s)', 220).points(lam[m], np.clip(sc[m], 0, top), None, [f'{a:.1f} Å\n{b:.0f} m/s' for a, b in zip(lam[m], sc[m])], r=2.5).svg() + f'<p class="sub">Each dot is one of {int(m.sum())} pieces of about 2 Å. Typical scatter {np.median(sc[m]):.0f} m/s; averaging all of them gives the precision of a night. The worst 2% are drawn at the top edge.</p>')
    wd = np.nanmedian(Z['lsf_width'], 1); de = np.nanmedian(Z['iodine_depth'], 1); w('<h3>Instrument</h3>' + Plot(year, wd, 'year', 'profile width (px)', 180).points(year, wd, None, [f'{a}\n{b:.3f} px' for a, b in zip(date, wd)]).svg() + f'<p class="sub">Median over the pieces. Depth of the iodine lines relative to the 1993 reference scan: {np.nanmedian(de):.3f}, scatter {np.nanstd(de):.3f}.</p>')
    w('<h2>Settings</h2><p>' + (f'Based on {E(prof["base"])}.' + (' <span class="c">Edited by hand after it was written.</span>' if prof.get('edited_by_hand') else '')) + '</p>' + table(('setting', 'value', 'why', 'measured'), [(k, json.dumps(s['value']), s['why'], ', '.join(f'{a} {b}' for a, b in s.get('measured', {}).items())) for k, s in prof['settings'].items()], (1, 2)))
    w('<h2>Where the numbers come from</h2>'); q = info; w(f'<p>Star: RA {q["ra"]:.6f}°, Dec {q["dec"]:.6f}° (J2000), proper motion {q["pmra"]:.1f}, {q["pmdec"]:.1f} mas/yr, parallax {q["parallax"]:.2f} mas, velocity {q["rv0"] / 1000:.2f} km/s. Source: {E(q.get("source", "given by the user"))}.</p>')
    if plan.get('rejected'): w('<p>Public exposures of this star not used: ' + E(', '.join(f'{n} ({k})' for k, n in plan['rejected'].items())) + '.</p>')
    geo = not any(R.get('midpoints', {}).get(k) for k in ('flux-weighted', 'mixed')); mid = lambda a: 'geometric' if geo else a.get('midpoint', 'geometric')
    fr = frames(S); w(f'<details><summary>All {len(fr)} exposures used, with checksums of the raw files</summary>' + table(('exposure', 'seconds', 'middle from', 'S/N', 'programme', 'investigator', 'SHA-256 of the raw file'), [(a['koaid'], f"{a['exptime']:.0f}", mid(a), f"{a['snr']:.0f}", a.get('progid', ''), a.get('pi', ''), a.get('sha256', '')) for a in fr], (6,)) + '</details>') if fr else None
    if os.path.exists(S.path('template.npz')):
        from . import newtemplate
        q = newtemplate.load(S.path('template.npz'))[1]
        if q.get('night'): w(f'<p>Template of the star: {E(q["night"])}, exposures {E(", ".join(q["star_frames"]))}; instrument profile from {E(", ".join(q["hot_frames"]))}.</p>')
    w('<details><summary>Result files and program versions</summary>' + table(('file', 'SHA-256'), R['files'].items(), (1,)) + table(('program', 'version'), R['versions'].items(), (1,)) + f'<p>Results format {E(R["schema"])}.</p></details>')
    w('<h2>Credit</h2><p>Spectra: Keck Observatory Archive (KOA), operated by the W. M. Keck Observatory and the NASA Exoplanet Science Institute under contract with NASA. Please acknowledge the investigators listed above. Iodine reference: NSO/Kitt Peak FTS scan of the Keck cell, 1993. Method: pyodine (Heeren et al. 2023); activity measures: Zechmeister et al. (2018), Gomes da Silva et al. (2011), Duncan et al. (1991), Butler et al. (2017); periodogram: astropy, Zechmeister &amp; Kürster (2009). iodine-c: doi 10.5281/zenodo.25532595.</p>')
    out = S.path('report.html'); open(out + '.tmp', 'w', encoding='utf-8').write(f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{E(info["name"])}: radial velocities</title><style>{CSS}</style></head><body><main>' + '\n'.join(H) + f'</main><div id="tip"></div><script>{JS}</script></body></html>'); os.replace(out + '.tmp', out); return out


def failures(S):
    out = []; d = S.path('nights')
    for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if f.endswith('.done'): out += [dict(date=f[:8], frame=k, why=w) for k, w in json.load(open(os.path.join(d, f))).get('failed', {}).items()]
    return out


def frames(S):
    import glob; from .nights import load
    out = []
    for f in sorted(glob.glob(S.path('nights', '*_*.npz'))): z = np.load(f); use = {str(k) for k in z['ids']}; out += [q for q in json.loads(str(z['frames'])) if q['koaid'] in use]
    return out
