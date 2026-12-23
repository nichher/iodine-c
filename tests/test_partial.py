"""Frames fetched only up to the end of the green CCD, from a small server on this computer (no network)."""
import hashlib, http.server, os, tempfile, threading, time, unittest
from unittest import mock
import numpy as np
import common  # noqa: F401
from iodc import archive, hires, nights, stages
from test_tools import STAR

GREEN_END = 0      # set by setUpClass: bytes up to the end of extension 2


class Server(http.server.BaseHTTPRequestHandler):
    """/name[?cut=n | ?short=n]: the file; cut: the connection breaks after n bytes, once; short: the file itself ends there."""
    files, log, busy, most, broken = {}, [], 0, 0, set()

    def do_GET(self):
        C = Server; C.busy += 1; C.most = max(C.most, C.busy); name, _, q = self.path.partition('?'); C.log.append(name); b = C.files[name]; k, _, n = q.partition('=')
        if k == 'short': b = b[:int(n)]
        self.send_response(200); self.send_header('Content-Length', str(len(b))); self.end_headers()
        if k == 'cut' and self.path not in C.broken: C.broken.add(self.path); b = b[:int(n)]
        try:
            for i in range(0, len(b), 1 << 18): self.wfile.write(b[i:i + (1 << 18)])
        except OSError: pass      # the client has closed the connection
        C.busy -= 1

    def log_message(self, *a): pass


class Partial(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        global GREEN_END
        try: from astropy.io import fits
        except ImportError: raise unittest.SkipTest('needs astropy')
        rng = np.random.default_rng(0); cls.t = tempfile.TemporaryDirectory(); cls.addClassCleanup(cls.t.cleanup)
        for i in range(3):
            h = fits.Header(); h.update(CCDGAIN='low', DETLSIZE='x', BINNING='3,1', EXPTIME=100.0, ELAPTIME=100, DATE_BEG='2010-09-28T10:20:18', DATE_END='2010-09-28T10:21:58'); H = fits.HDUList([fits.PrimaryHDU(header=h)])
            for k in range(3): x = fits.ImageHDU((rng.integers(900, 30000, (4096, 713)) - 32768).astype('>i2')); x.header['BZERO'], x.header['DATASEC'], x.header['DETSEC'] = 32768, '[5:687,1:4096]', '[4096:2048,1:4096]'; H.append(x)
            p = os.path.join(cls.t.name, 'x.fits'); H.writeto(p, overwrite=True); Server.files[f'/f{i}'] = open(p, 'rb').read()
        with fits.open(p) as g: i = g[2].fileinfo(); GREEN_END = i['datLoc'] + i['datSpan']
        Server.files['/html'] = b'<html>no such file</html>'; s = http.server.ThreadingHTTPServer(('127.0.0.1', 0), Server); cls.addClassCleanup(s.server_close); cls.addClassCleanup(s.shutdown); threading.Thread(target=s.serve_forever, daemon=True).start(); cls.url = f'http://127.0.0.1:{s.server_port}/'

    def setUp(self):
        t = tempfile.TemporaryDirectory(); self.addCleanup(t.cleanup); self.d = os.path.join(t.name, 'raw'); os.makedirs(self.d); self.lock = os.path.join(t.name, 'lock'); os.makedirs(self.lock); Server.log.clear(); Server.broken.clear(); Server.most = 0
        for p in (mock.patch.object(archive, 'KOA', self.url), mock.patch.object(archive, 'GET', self.url[:-1]), mock.patch.object(archive, 'PAUSE', 0), mock.patch.object(tempfile, 'tempdir', self.lock), mock.patch.dict(os.environ, no_proxy='127.0.0.1'), mock.patch('time.sleep')): p.start(); self.addCleanup(p.stop)

    def row(self, i, q=''): return dict(koaid=f'HI.20100928.3721{i}', filehand=f'/f{i}' if isinstance(i, int) else i) if not q else dict(koaid=f'HI.20100928.3721{i}', filehand=f'/f{i}?{q}')

    def frame(self, row, last=2):
        with mock.patch('urllib.parse.quote', lambda s: s): return archive.frame(row, self.d, last)

    def test_first_part(self):
        b, part = self.frame(self.row(0)); f = Server.files['/f0']; self.assertTrue(part); self.assertEqual(len(b), GREEN_END); self.assertLess(GREEN_END, .7 * len(f)); self.assertEqual(b, f[:GREEN_END]); self.assertEqual(os.listdir(self.d), [])
        b, part = self.frame(self.row(0), None); self.assertEqual((b, part), (f, False)); self.assertEqual(os.listdir(self.d), ['HI.20100928.37210.fits'])
        n = len(Server.log); self.assertEqual(self.frame(self.row(0)), (f, False)); self.assertEqual(len(Server.log), n)      # a whole file that is there is used

    def test_broken_connection_and_short_file(self):
        for last, cut in ((2, 5000000), (2, 100), (None, 5000000), (2, GREEN_END - 1)): n = len(Server.log); b, _ = self.frame(self.row(1, f'cut={cut}'), last); self.assertEqual(b, Server.files['/f1'][:GREEN_END if last else None]); self.assertEqual(len(Server.log), n + 2); Server.broken.clear(); nights.discard(self.d, [self.row(1)])      # asked once more
        n = len(Server.log); b, _ = self.frame(self.row(1, 'short=5000000')); self.assertEqual((len(b), len(Server.log)), (5000000, n + 1))      # nothing more to be had: not asked again
        self.assertRaises(archive.ArchiveError, self.frame, dict(koaid='x', filehand='/html'))

    def test_flat_is_the_same(self):
        rows = [self.row(i) for i in range(3)]; w = os.path.dirname(self.d); os.makedirs(os.path.join(w, 'flats_own')); said = []; a = nights._make_flat(rows, '20100928_1', w, self.d, False, said.append); self.assertEqual(os.listdir(self.d), []); self.assertIn('3 of 3 quartz frames fetched as partial files', said[0]); said.clear()
        b = nights._make_flat(rows, '20100928_1', w, self.d, True, said.append); self.assertEqual(said, []); self.assertEqual({f: open(os.path.join(self.d, f), 'rb').read() for f in os.listdir(self.d)}, {r['koaid'] + '.fits': Server.files[r['filehand']] for r in rows}); np.testing.assert_array_equal(a, b)      # keep_raw: whole files

    def test_star_frame(self):
        light = lambda g, pf, atlas, like, activity: dict(flux=hires.electrons(g, 2)[0], other=[hires.electrons(g, k)[0].sum() for k in (1, 3)] if activity else [])
        with mock.patch.object(hires, 'extract', light):
            f = Server.files['/f2']; x = nights.attempt(self.row(2), 1.0, self.d, STAR, None, None, False, False); self.assertEqual(x['partial_bytes'], GREEN_END); self.assertEqual(x['sha256'], hashlib.sha256(f[:GREEN_END]).hexdigest() + f' (first {GREEN_END} bytes)'); self.assertEqual(os.listdir(self.d), [])
            for activity, whole in ((True, False), (False, True)): y = nights.attempt(self.row(2), 1.0, self.d, STAR, None, None, activity, whole); self.assertEqual((y['partial_bytes'], y['sha256']), (0, hashlib.sha256(f).hexdigest())); np.testing.assert_array_equal(x['flux'], y['flux']); nights.discard(self.d, [self.row(2)])      # the activity orders lie on the other CCDs: whole file
            for i, n in enumerate((28800, 4000000 // 2880 * 2880, 9000000 // 2880 * 2880, 9000001)):      # cut before or inside the green CCD
                r = self.row(2); p = os.path.join(self.d, r['koaid'] + '.fits'); b = f[:n]; open(p, 'wb').write(b); y = nights.attempt(r, 1.0, self.d, STAR, None, None, True); np.testing.assert_array_equal(x['flux'], y['flux']); os.remove(p)      # on the disk: fetched again
                with mock.patch.object(archive, 'frame', lambda *a: (b, False)): y = nights.attempt(r, 1.0, self.d, STAR, None, None, True); self.assertIsInstance(y, str); self.assertIn('CCD', y); self.assertRaises(hires.FrameError, nights._frame, r, 1.0, self.d, STAR, None, None, True)

    def test_one_request_at_a_time(self):
        T = [threading.Thread(target=self.one, args=(i,)) for i in range(3)]; [t.start() for t in T]; [t.join() for t in T]; self.assertEqual(len(Server.log), 3)

    def one(self, i):
        with archive._queue(self.url): self.assertFalse(getattr(Partial, 'inside', False)); Partial.inside = True; time.time(); b = archive._fetch(self.url + f'f{i}', None, 60, 1, 0, None, lambda r: archive._until(r, 2)); self.assertEqual(len(b), GREEN_END); Partial.inside = False

    def test_estimate(self):
        S = mock.Mock(); S.path = lambda *a: os.path.join(self.d, *a); P = dict(nights={'20100928': [self.row(0)] * 3}); a, b = (stages.estimate(S, P, keep_raw=k)['download_mb'] for k in (False, True)); self.assertAlmostEqual(b - a, 25 * 5.9)


if __name__ == '__main__':
    unittest.main()
