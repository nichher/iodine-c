"""The version 3 tools, offline: frame rules, flags, profiles, planet search, command line, batch, and the whole chain on the invented star."""
import io, json, os, tempfile, unittest, contextlib
import numpy as np
import common  # noqa: F401

STAR = dict(name='HD 9407', aliases=['HD 9407', '9407'], ra=23.6386, dec=68.94814, pmra=-378.4, pmdec=114.6, parallax=47.5, rv0=-33397.0)


def cli(*a):
    from iodc.cli import main
    o, e = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(o), contextlib.redirect_stderr(e):
        try: rc = main(list(a))
        except SystemExit as x: rc = x.code
    return rc, o.getvalue(), e.getvalue()


class Frames(unittest.TestCase):
    """The corrections made after the freeze (rules 'next'); test_frozen_rules checks that the frozen rules do not use them."""

    def setUp(self):
        from iodc import rules
        rules.use('next'); self.addCleanup(rules.use, 'v3.0')

    def test_frozen_rules(self):
        from iodc import flags, hires, rules
        rules.use('frozen'); h = dict(EXPTIME=0.6576, ELAPTIME=329, DATE_BEG='2007-12-19T11:58:27', DATE_END='2007-12-19T12:03:58', EXM0FWMP=95, EXM0SSUM=5000); self.assertEqual(hires.midpoint(h), (0.3288, 'geometric')); self.assertGreater(hires.time_doubt(h), 160); self.assertEqual(hires.midpoint(dict(h, EXPTIME=100)), (95.5, 'flux-weighted'))
        q = dict(saturated=0, corr=.6, snr=200, shift_scatter_px=.2, background=.01, sun_alt=-50, moon_dist=90, moon_lit=.9, moon_alt=30, repaired=300, target='9407', time_doubt=164, n_segments=12, lost_orders=[3]); f = flags.frame(q, STAR); self.assertEqual(f, ['check_orders', 'check_time', 'check_wavelength']); self.assertEqual(flags.fatal(f), [])
        rules.use('v3.0'); self.assertEqual(hires.midpoint(h), (95.5, 'flux-weighted')); self.assertEqual(hires.midpoint(dict(h, EXM0SSUM=0)), (164.5, 'geometric')); self.assertEqual(flags.frame(q, STAR), ['check_orders', 'time_corrected', 'check_wavelength'])
        bad = dict(h, ELAPTIME=20, EXM0SSUM=0); self.assertEqual(hires.midpoint(bad), (0.3288, 'geometric')); self.assertIn('check_time', flags.frame(dict(q, time_doubt=hires.time_doubt(bad)), STAR))      # a header that contradicts itself: marked, not lost
        self.assertEqual(hires.midpoint(dict(h, EXPTIME=300, EXM0FWMP=290)), (290.5, 'flux-weighted'))      # the 30% limit belongs to `next`
        with self.assertRaises(ValueError): rules.use('v9')

    def test_midpoint_says_what_it_used(self):
        from iodc import hires
        self.assertEqual(hires.midpoint(dict(EXPTIME=100, EXM0FWMP=61, EXM0SSUM=5000)), (61.5, 'flux-weighted'))
        self.assertEqual(hires.midpoint(dict(EXPTIME=100, EXM0FWMP=61, EXM0SSUM=5000), False), (50.0, 'geometric'))
        for none in (dict(EXPTIME=100), dict(EXPTIME=100, EXM0FWMP=61, EXM0SSUM=0)): self.assertEqual(hires.midpoint(none), (50.0, 'geometric'))
        for bad in (0, 5, 95, 130, -3): self.assertEqual(hires.midpoint(dict(EXPTIME=100, EXM0FWMP=bad, EXM0SSUM=5000)), (50.0, 'geometric-refused'))

    def test_wrong_exposure_time_in_the_header(self):
        from iodc import hires
        h = dict(EXPTIME=0.6576, ELAPTIME=329, DATE_BEG='2007-12-19T11:58:27', DATE_END='2007-12-19T12:03:58'); self.assertEqual(hires.exposure_length(h), 329); self.assertEqual(hires.midpoint(h), (164.5, 'geometric')); self.assertEqual(hires.exposure_length(dict(h, EXPTIME=330.2)), 330.2); self.assertEqual(hires.exposure_length(dict(EXPTIME=10.0)), 10.0)
        with self.assertRaises(hires.FrameError): hires.exposure_length(dict(h, ELAPTIME=20))

    def test_clock_disagreement_is_an_error(self):
        from iodc import hires
        h = {'DATE_BEG': '2010-09-28T10:20:19', 'EXPTIME': 27.0}; hires.times(h, STAR, False, 'HI.20100928.37218')
        with self.assertRaises(hires.FrameError): hires.times(dict(h, DATE_BEG='2010-09-28T22:20:19'), STAR, False, 'HI.20100928.37218')

    def test_unsupported_frames(self):
        from iodc import hires, archive
        for h in ({}, dict(CCDGAIN='low', DETLSIZE='x', BINNING='2,1')): self.assertRaises(hires.FrameError, hires.check, h)
        r = dict(koaid='HI.20100928.1', binning='3,1', xdangl='-0.098', echangl='-0.015'); self.assertEqual(archive.supported(r), ''); self.assertIn('2004', archive.supported(dict(r, koaid='HI.20030101.1'))); self.assertIn('binning', archive.supported(dict(r, binning='1,1')))

    def test_iodine_is_recognised_and_its_absence_too(self):
        from iodc import hires
        rng = np.random.default_rng(0); w = np.arange(4985., 6320., .005); f = np.ones_like(w)
        for c, d in zip(rng.uniform(5000, 6300, 20000), rng.exponential(.25, 20000)): i = int((c - w[0]) / .005); f[i - 12:i + 13] *= 1 - min(d, .9) * np.exp(-.5 * (np.arange(-12, 13) / 4) ** 2)
        coef = np.array([4.0, .5, -.3, .1, .05]); W = hires.dispersion(coef); from scipy.ndimage import gaussian_filter1d
        S = np.array([gaussian_filter1d(np.interp(a, w, f), 1.7) * 1e4 for a in W]); S = np.vstack([np.full((1, 4076), 1e4), S]); S = rng.poisson(S).astype(float); idx, wave, q = hires.identify(S, (w, f))
        self.assertEqual(list(idx), list(range(1, 17))); self.assertLess(np.abs((wave - W) / np.gradient(W, axis=1)).max(), .1); self.assertGreater(q['corr'], .9)
        with self.assertRaises(hires.FrameError): hires.identify(rng.poisson(1e4, (17, 4076)).astype(float), (w, f))

    def test_review_findings(self):
        """Outside review of the first version: no silent zero shift; one wrong order is marked; other detector layouts are refused."""
        from iodc import hires
        from scipy.ndimage import gaussian_filter1d
        rng = np.random.default_rng(1); w = np.arange(4985., 6320., .005); f = np.ones_like(w)
        for c, d in zip(rng.uniform(5000, 6300, 20000), rng.exponential(.25, 20000)): i = int((c - w[0]) / .005); f[i - 12:i + 13] *= 1 - min(d, .9) * np.exp(-.5 * (np.arange(-12, 13) / 4) ** 2)
        W = hires.dispersion(np.array([2.0, 0, 0, 0, 0])); S = rng.poisson(np.array([gaussian_filter1d(np.interp(a, w, f), 1.7) * 1e4 for a in W])).astype(float)
        B = S.copy(); B[6] = rng.poisson(1e4, 4076); self.assertEqual(hires.identify(B, (w, f))[2]['bad_orders'], [6]); self.assertEqual(hires.identify(S, (w, f))[2]['bad_orders'], [])
        with self.assertRaises(hires.FrameError): hires.identify(rng.poisson(1e4, (16, 4076)).astype(float), (w, f), min_corr=-1)      # every part of the spectrum below the limit
        try: from astropy.io import fits
        except ImportError: self.skipTest('needs astropy')
        def write(p, gain='low', data='[5:687,1:4096]', det='[4096:2048,1:4096]', ny=4096):
            h = fits.Header(); h['CCDGAIN'], h['DETLSIZE'], h['BINNING'] = gain, 'x', '3,1'; im = np.full((ny, 713), 1000., np.float32); im[:, 4:687] += 50; x = fits.ImageHDU(im); x.header['DATASEC'], x.header['DETSEC'] = data, det; fits.HDUList([fits.PrimaryHDU(header=h), x, x.copy(), x.copy()]).writeto(p, overwrite=True); return p
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, 'f.fits'); im = hires.read(write(p, ' Low '))[0]; self.assertEqual(im.shape, (4076, 683)); self.assertTrue(np.allclose(im, 105))
            for k in (dict(gain='medium'), dict(data='[5:710,1:4096]'), dict(det='[4096:2048,4096:1]'), dict(ny=2048), dict(data='none')):
                with self.assertRaises(hires.FrameError): hires.read(write(p, **k))

    def test_colour_index_is_not_diluted(self):
        from iodc import activity
        rng = np.random.default_rng(0); lam = np.linspace(5050, 6200, 600); s = rng.uniform(20, 200, 600); b = 100 * rng.uniform(-1, 1, 20); V = rng.normal(0, 1, (20, 600)) * s + b[:, None] * np.log(lam / 5600) + rng.normal(0, 30, (20, 1)); c, e = activity.chromatic(V, lam); self.assertAlmostEqual(np.polyfit(b, c, 1)[0], 1, delta=.25); self.assertLess(np.std(c - b) / np.median(e), 1.6)

    def test_one_bad_exposure_does_not_spoil_the_errors(self):
        from types import SimpleNamespace as N
        from iodc import fit
        try: import astropy  # noqa: F401
        except ImportError: self.skipTest('needs astropy')
        rng = np.random.default_rng(3); V = rng.normal(0, 50, (12, 400)); V[4] = rng.normal(0, 6000, 400); R = [dict(vel=v, dv=0.0, verr=np.full(400, 40.0), photon=np.full(400, .9)) for v in V]
        q = fit.velocities(R, [N(jd=2455000.0 + i) for i in range(12)], N(voff=0.0), dict(ra=10., dec=20., invented=True)); self.assertEqual(list(np.flatnonzero(q['torn'])), [4]); self.assertTrue(np.isnan(q['rv'][4])); self.assertLess(np.nanmedian(q['err']), 5)

    def test_flags_do_not_need_a_velocity(self):
        from iodc import flags
        q = dict(saturated=0, corr=.6, snr=200, shift_scatter_px=.2, background=.01, sun_alt=-50, moon_dist=90, moon_lit=.9, moon_alt=30, repaired=300, target='9407'); self.assertEqual(flags.frame(q, STAR), [])
        for k, v, f in (('saturated', .2, 'saturated'), ('snr', 10, 'low_snr'), ('sun_alt', -3, 'twilight'), ('moon_dist', 5, 'moon'), ('target', 'HD 10700', 'wrong_target'), ('repaired', 9999, 'cosmic_rays')): self.assertEqual(flags.frame(dict(q, **{k: v}), STAR), [f])


class Profiles(unittest.TestCase):
    def test_edit_validate_and_notice_hand_edits(self):
        from iodc import profile
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, 'profile.json'); profile.save(profile.v2('HD 9407'), f); self.assertFalse(profile.load(f)['edited_by_hand']); rc, o, _ = cli('profile', 'edit', f, 'niter', '3', '--why', 'a test'); self.assertEqual(rc, 0); self.assertIn('a test', o); self.assertEqual(profile.options(profile.load(f))[0], 3)
            p = json.load(open(f)); p['settings']['niter']['value'] = 1; json.dump(p, open(f, 'w')); self.assertTrue(profile.load(f)['edited_by_hand'])
            for k, v in (('niter', '-1'), ('weights', 'heavy'), ('nonsense', '1'), ('chauvenet', '3')): rc, _, e = cli('profile', 'edit', f, k, v); self.assertEqual(rc, 1); self.assertTrue(e.startswith('iodine-c: '))

    def test_v2_profile_is_the_v2_settings(self):
        from iodc import pipeline, profile, v2
        n, o = profile.options(profile.v2('x')); self.assertEqual(n, v2.NITER); self.assertEqual({k: v for k, v in pipeline.DEFAULT.items() if k != 'nthreads'}, o)


class Planets(unittest.TestCase):
    def setUp(self): self.rng = np.random.default_rng(1); self.t = np.sort(self.rng.uniform(0, 900, 60)); self.e = np.full(60, 2.0)

    def test_finds_two_planets_and_no_harmonic(self):
        from iodc import planets as P
        v = P.model(self.t, np.r_[14.65, 70, np.sqrt(.2) * np.sin(1), np.sqrt(.2) * np.cos(1), 5, 44.4, 20, 0, 0, 10, 3], 2, False, 0) + self.rng.normal(0, 3, 60); F = P.search(self.t, v, self.e, 3, nboot=200)['fit']['planets']
        self.assertEqual(len(F), 2); self.assertAlmostEqual(F[0]['P'], 14.65, delta=.02); self.assertAlmostEqual(F[0]['K'], 70, delta=3); self.assertAlmostEqual(F[0]['e'], .2, delta=.05); self.assertAlmostEqual(F[1]['K'], 20, delta=3)

    def test_noise_gives_no_planet(self):
        from iodc import planets as P
        n = sum(P.search(self.t, np.random.default_rng(s).normal(0, 3, 60), self.e, 1, nboot=150)['fit'] is not None for s in range(10)); self.assertLessEqual(n, 1)

    def test_cautions(self):
        from iodc import planets as P
        a = np.sin(2 * np.pi * self.t / 30); v = 5 * a + self.rng.normal(0, 1, 60); c = ' '.join(P.cautions(30.0, self.t, v, {'S index (Ca II)': (a + self.rng.normal(0, .2, 60), np.full(60, .2))})); self.assertIn('go with the S index', c); self.assertIn('same period', c)
        self.assertIn('one year', ' '.join(P.cautions(365.0, self.t, v, {}))); self.assertIn('alias', ' '.join(P.cautions(1 / (1 - 1 / 14.65), self.t, v, {}, [14.65])))

    def test_limit_is_near_what_is_injected(self):
        from iodc import planets as P
        _, K, _ = P.limits(self.t, self.rng.normal(0, 3, 60), self.e, periods=[10.0], nboot=100); self.assertTrue(1.5 < K[0] < 6)


class CommandLine(unittest.TestCase):
    def test_errors_are_one_clear_line(self):
        with tempfile.TemporaryDirectory() as d:
            for a in (('fit', 'HD 9407'), ('report', 'HD 9407'), ('find', 'X', '--ra', '10')): rc, _, e = cli(*a, '--out', d, '--cache', d); self.assertEqual(rc, 1); self.assertEqual(e.count('\n'), 1, e)

    def test_star_list(self):
        from iodc.cli import read_list
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, 'l.txt'); open(f, 'w').write('# list\n55 Cnc\n\nmy star, 1, 2, 3, 4, 5, 6  # by hand\n'); self.assertEqual(read_list(f), [('55 Cnc', None), ('my star', dict(ra=1, dec=2, pmra=3, pmdec=4, parallax=5, rv=6))]); open(f, 'w').write('a, 1\n'); self.assertRaises(ValueError, read_list, f)

    def test_find_with_a_recorded_archive(self):
        from iodc import archive
        base = dict(filehand='/x', targname='9407', ra='23.6386', dec='68.948', iodin='T', deckname='B5', koaimtyp='object', echangl='-0.015', xdangl='-0.098', binning='3,1', sig2nois='100'); rows = [dict(base, koaid=f'HI.2010{m:02d}01.3000{i}') for m in range(1, 13) for i in range(3)] + [dict(base, koaid='HI.20100601.40000', iodin='F'), dict(base, koaid='HI.20100601.40001', binning='1,1')]; old = archive.tap
        with tempfile.TemporaryDirectory() as d:
            archive.tap = lambda q, timeout=0: rows
            try: rc, o, e = cli('run', 'HD 9407', '--dry-run', '--nights', '4', '--out', d, '--cache', d)
            finally: archive.tap = old
            self.assertEqual(rc, 0, e); P = json.load(open(os.path.join(d, 'HD9407', 'plan.json'))); self.assertEqual((min(P['nights']), max(P['nights'])), ('20100101', '20101201')); self.assertEqual(len(P['nights']), 4); self.assertEqual(P['rejected'], {'binning 1,1': 1}); self.assertIn('20100601', P['template_nights'])


class Batch(unittest.TestCase):
    """Jobs, quiet output and restart, with an invented archive (no network)."""

    def test_jobs_fit_the_memory(self):
        from iodc import jobs
        self.assertEqual([jobs.allowed(8, m) for m in (.1, 1.6, 2.5, 100)], [1, 2, 4, 8]); self.assertEqual(jobs.allowed(1), 1)

    def test_full_disk_is_not_blamed_on_the_frame(self):
        from iodc import nights
        old = nights._frame
        def bad(e):
            def f(*a): raise e
            return f
        try:
            nights._frame = bad(OSError('Header missing END card')); self.assertIn('END', nights.attempt()); nights._frame = bad(OSError(28, 'No space left on device'))
            with self.assertRaises(OSError): nights.attempt()
        finally: nights._frame = old

    def test_raw_folder(self):
        """A frame that is there is used, a cut one is fetched again, a dark one is left out with a reason, and only named frames are deleted."""
        try: from astropy.io import fits
        except ImportError: self.skipTest('needs astropy')
        from iodc import archive, nights
        def frame(p):
            h = fits.Header(); h.update(CCDGAIN='low', DETLSIZE='x', BINNING='3,1', EXPTIME=100.0, ELAPTIME=100, DATE_BEG='2010-09-28T10:20:18', DATE_END='2010-09-28T10:21:58'); x = fits.ImageHDU(np.full((4096, 713), 1000., np.float32)); x.header['DATASEC'], x.header['DETSEC'] = '[5:687,1:4096]', '[4096:2048,1:4096]'; fits.HDUList([fits.PrimaryHDU(header=h), x, x.copy(), x.copy()]).writeto(p, overwrite=True)
        old = archive._get; n = []
        with tempfile.TemporaryDirectory() as d:
            k = 'HI.20100928.37218'; f = os.path.join(d, k + '.fits'); frame(f); raw = open(f, 'rb').read(); keep = os.path.join(d, 'other.txt'); open(keep, 'w').write('x'); row = dict(koaid=k, filehand='/x'); archive._get = lambda *a, **q: n.append(1) or raw
            try:
                self.assertIn('orders', nights.attempt(row, 1.0, d, STAR, None, None, False)); self.assertEqual(len(n), 0)
                open(f, 'wb').write(raw[:5000001]); archive.download(row, d); self.assertEqual((len(n), os.path.getsize(f)), (1, len(raw))); nights.discard(d, [row]); self.assertEqual(os.listdir(d), ['other.txt'])
            finally: archive._get = old

    def test_companion_star_and_changed_nights(self):
        from iodc import archive, nights
        s = dict(ra=133.14918, dec=28.3308, pmra=-485.7, pmdec=-233.5); r = lambda ra, dec: dict(koaid='HI.20071220.40060', ra=ra, dec=dec); self.assertLess(archive.separation(s, r('133.14912', '28.33103')), 20); self.assertGreater(archive.separation(s, r('133.17029', '28.31642')), 80)
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, '20071220.done'); json.dump(dict(files=['20071220_0.npz'], frames=['a', 'b'], science='v3.0', rules=nights.RULES), open(f, 'w')); open(os.path.join(d, '20071220_0.npz'), 'w').close(); k = lambda *n: [dict(koaid=x) for x in n]
            self.assertTrue(nights.is_done(d, '20071220', k('b', 'a'))); self.assertFalse(nights.is_done(d, '20071220', k('a'), False)); self.assertEqual(len(os.listdir(d)), 2); self.assertFalse(nights.is_done(d, '20071220', k('a'))); self.assertEqual(os.listdir(d), [])
            json.dump(dict(files=[], frames=[], science='next'), open(f, 'w')); self.assertRaises(RuntimeError, nights.is_done, d, '20071220')
            json.dump(dict(files=[], frames=[], science='v3.0'), open(f, 'w')); self.assertRaises(RuntimeError, nights.is_done, d, '20071220')      # made by a development version

    def test_names_of_other_stars(self):
        from iodc.archive import classify
        s = lambda *a: dict(name=a[0], aliases=list(a))
        for star, same, other, unknown in ((s('HD 186427'), '186427 HD186427 hd186427 186427A', '186408 HD186408 186408b 186427B', '16CygB HIP96901 HR7504 test'), (s('55 Cnc', 'HD 75732', 'HR 3522'), '55cnc 75732 HR3522 HD75732A', '75732b 75732B 55CncB HR3523 HD75733', 'rho1cnc GJ324A'),
                                           (s('GJ 15 A', 'HD 1326'), 'GL15A GJ15A GJ15 1326', 'GL15B GJ15B 1326B', 'HIP1475'), (s('16 Cyg B'), '16cygb', '16cyga', '186427 186408 16cyg'), (s('61 Cyg A', 'HD 201091'), '61CygA', '201092 61CYGB', '61Cyg GJ820A'), (s('my star'), 'mystar', '', '9407 109VIR')):
            for v, L in (('same', same), ('other', other), ('unknown', unknown)):
                for t in L.split(): self.assertEqual(classify(t, star), v, (star['name'], t))
        self.assertEqual(classify('', s('HD 1')), 'unknown')

    def test_choice_of_exposures(self):
        """16 Cyg B: exposures of 16 Cyg A, 39 arcsec away, get in under the frozen rules only, for the velocities and for the template; odd names survive."""
        from iodc import archive, rules, stages
        s = dict(name='HD 186427', aliases=['HD 186427'], ra=295.4665, dec=50.5175, pmra=-135.15, pmdec=-163.53, parallax=46.7, rv0=-27730.0); base = dict(filehand='/x', iodin='T', deckname='B5', koaimtyp='object', echangl='-0.015', xdangl='-0.098', binning='3,1', sig2nois='100'); rows = []
        def add(day, name, off, **k): rows.append(dict(base, koaid=f'HI.{day}.{30000 + len(rows)}', targname=name, ra=str(s['ra']), dec=str(s['dec'] + off / 3600 + s['pmdec'] * (int(day[:4]) + int(day[4:6]) / 12 - 2000) / 3.6e6), **k))
        for d in ('20100101', '20100201', '20100301'): add(d, '186427', 5); add(d, '186408', 39)
        add('20100401', '186408', 27); add('20100501', 'HIP96901', 8); add('20100601', 'calib', 45); add('20100701', '186427', 80); add('20190715', '186408', 40, iodin='F'); add('20090903', '186427', 4, iodin='F'); old = archive.tap; self.addCleanup(rules.use, 'v3.0')
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, 's.json'); archive.tap = lambda q, timeout=0: rows
            try:
                P = {}
                for sc, extra, star in (('v3.0', (), s), ('frozen', (), s), ('v3.0', ('186408',), s), ('v3.0', (), dict(s, name='16 Cyg B', aliases=[]))): rules.use(sc); json.dump(star, open(f, 'w')); S = stages.Star(star['name'], d, d, f, quiet=True); P[sc, len(extra), star['name']] = stages.find(S, also=extra)
            finally: archive.tap = old
        n = lambda p: sorted(r['targname'] for x in p['nights'].values() for r in x); a, b, c, e = P.values(); self.assertEqual(n(a), ['186427'] * 3 + ['HIP96901']); self.assertEqual(list(a['template_nights']), ['20090903']); self.assertEqual(n(e), n(a)); self.assertEqual(len(n(b)), len(rows) - 2); self.assertIn('20190715', b['template_nights'])
        self.assertEqual(n(c), ['186408'] * 4 + n(a)); self.assertTrue(a['nights']['20100501'][0]['by_position']); self.assertFalse(a['nights']['20100101'][0]['by_position']); self.assertEqual(a['rejected']["target name '186408': another star"], 5)

    def test_flat_does_not_depend_on_what_is_stored(self):
        from iodc import archive, nights, rules
        q = lambda d, n, x='-0.098': [dict(koaid=f'HI.{d}.{20000 + 60 * i}', koaimtyp='flatlamp', iodin='F', deckname='B5', echangl='-0.015', xdangl=x, binning='3,1', elaptime='2') for i in range(n)]; sky = {'20100101': q('20100101', 5), '20100110': q('20100110', 2), '20100112': q('20100112', 5, '-0.110'), '20100106': q('20100106', 4), '20100114': q('20100114', 4), '20110301': q('20110301', 4)}; frame = dict(echangl='-0.015', xdangl='-0.098')
        A = archive.night, archive.flat_nights, nights._make_flat; made = []; self.addCleanup(rules.use, 'v3.0'); archive.night = lambda d, c: sky.get(d, [])
        archive.flat_nights = lambda d, days, c: {k: v for k, v in sky.items() if abs(nights._day(k) - nights._day(d)) <= days}
        def make(rows, name, work, raw, keep, log=None): made.append(name); np.save(nights.flat_file(work, name), np.ones((2, 2))); return np.ones((2, 2))
        nights._make_flat = make
        try:
            for sc, dates, want in (('v3.0', ('20100101', '20100110', '20100112'), ['20100101', '20100106', '20100114']), ('v3.0', ('20100112', '20100110', '20100101'), ['20100114', '20100106', '20100101']), ('v3.0', ('20101001',), ['20110301']), ('frozen', ('20100101', '20100110', '20100114'), ['20100101'] * 3), ('frozen', ('20100114', '20100110', '20100101'), ['20100114'] * 3)):
                with tempfile.TemporaryDirectory() as d: rules.use(sc); self.assertEqual([nights.pixel_flat(x, frame, d, d, lambda m: None)[:8] for x in dates], want, (sc, dates))
            rules.use('v3.0'); sky.pop('20110301')
            from iodc.hires import FrameError
            with tempfile.TemporaryDirectory() as d: self.assertRaises(FrameError, nights.pixel_flat, '20140101', frame, d, d, print)
        finally: archive.night, archive.flat_nights, nights._make_flat = A

    def test_later_steps_follow_the_rules_of_the_plan(self):
        from iodc import rules
        self.addCleanup(rules.use, 'v3.0')
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, 'HD9407')); json.dump(dict(star=STAR, science='frozen'), open(os.path.join(d, 'HD9407', 'plan.json'), 'w')); rules.use('v3.0'); rc, _, e = cli('fit', 'HD 9407', '--out', d, '--cache', d, '--science', 'v3.0'); self.assertEqual(rc, 1); self.assertIn('--science frozen', e); cli('fit', 'HD 9407', '--out', d, '--cache', d); self.assertEqual(rules.name(), 'frozen')

    def test_quiet_prints_no_names(self):
        import subprocess, sys
        from iodc.stages import read_csv
        with tempfile.TemporaryDirectory() as d:
            l = os.path.join(d, 'l.txt'); open(l, 'w').write('SECRET STAR 1, 10, 20, 0, 0, 5, 3\nSECRET STAR 2, bad\n'); o = os.path.join(d, 'o'); c = [sys.executable, '-c', f"import sys; sys.path.insert(0, {common.ROOT!r}); from iodc import archive, cli\ndef no(*a, **k): raise KeyError('SECRET STAR 1')\narchive.tap = no; sys.exit(cli.main(sys.argv[1:]))"]
            for a, rc in ((['batch', l, '--out', o, '--quiet'], 1), (['run', 'SECRET', 'STAR', '--quiet', '--out', o], 2)): r = subprocess.run(c + a, capture_output=True, text=True); self.assertEqual(r.returncode, rc, r); self.assertNotIn('SECRET', r.stdout + r.stderr)
            open(l, 'w').write('SECRET STAR 1, 10, 20, 0, 0, 5, 3\n'); r = subprocess.run(c + ['batch', l, '--out', o, '--cache', d, '--quiet'], capture_output=True, text=True); self.assertNotIn('SECRET', r.stdout + r.stderr); self.assertIn('star 1 of 1\n  FAILED (KeyError)', r.stdout); self.assertIn('SECRET', open(os.path.join(o, 'run.log')).read()); self.assertIn('batch.csv', os.listdir(o)); self.assertEqual(read_csv(os.path.join(o, 'batch.csv'))['outcome'], ['failed'])


class Chain(unittest.TestCase):
    """The restartable chain gives the version 2 numbers, also after an interruption, and the example star's planet comes back."""

    @classmethod
    def setUpClass(cls):
        try: import astropy  # noqa: F401
        except ImportError: raise unittest.SkipTest('needs astropy')
        from iodc import example
        cls.d = tempfile.TemporaryDirectory(); cls.atlas, cls.tem, cls.O, cls.v = example.make(nights=6, orders=3, pieces=20)

    @classmethod
    def tearDownClass(cls): cls.d.cleanup()

    def test_same_as_v2_and_after_a_stop(self):
        from iodc import fit, harness, v2
        old = harness.atlas; harness.atlas = lambda k=0: self.atlas
        try: A = v2.chain_obs(self.O, self.tem)
        finally: harness.atlas = old
        class Stop(Exception): pass
        n = [0]
        c = os.path.join(self.d.name, 'fits')
        def stop(m):
            n[0] += 1
            if n[0] == 2: raise Stop
        with self.assertRaises(Stop): fit.chain(self.O, self.tem, self.atlas, cache=c, log=stop)
        B, _ = fit.chain(self.O, self.tem, self.atlas, cache=c, log=lambda m: None)
        for a, b in zip(A, B): np.testing.assert_array_equal(a['vel'], b['vel'])

    def test_example_end_to_end(self):
        from iodc import example, report, stages
        S, v = example.write(os.path.join(self.d.name, 'ex')); S.quiet = True; stages.do_combine(S); r = stages.do_planets(S); f = report.make(S); N = stages.read_csv(S.path('night.csv')); d = N['rv_ms'] - v; self.assertLess(np.std(d), 12); self.assertAlmostEqual(r['planets'][0]['P'], 14.65, delta=.15); self.assertAlmostEqual(r['planets'][0]['K'], 60, delta=8)
        t = open(f).read(); self.assertNotIn('src=', t); self.assertNotIn('<link', t); self.assertNotIn('@import', t); self.assertNotIn('http', t.replace('http-equiv', ''))
        for k in ('night.csv', 'activity.csv', 'chunks.npz', 'result.json'): self.assertTrue(os.path.exists(S.path(k)))


if __name__ == '__main__': unittest.main()
