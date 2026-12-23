"""Hot stars for the template, frames with overflowed pixels, large velocity shifts. Invented data only."""
import json, os, tempfile, unittest
from unittest import mock
import numpy as np
import common  # noqa: F401
from test_tools import STAR, cli


def exposure(second, name, deck, iodine='T'): return dict(koaid=f'HI.20100928.{second}', filehand='/x', targname=name, iodin=iodine, deckname=deck, koaimtyp='object', echangl='-0.015', xdangl='-0.098', binning='3,1', sig2nois='150')


class HotStars(unittest.TestCase):
    """The hot star must be taken through the slit of the template exposure: another slit has another instrument profile."""

    def setUp(self):
        from iodc import rules
        self.addCleanup(rules.use, 'v3.0'); self.frame = exposure(40000, '9407', 'B3', 'F')
        self.L = [exposure(39000, 'HR1', 'B5'), exposure(36000, 'HR2', 'B3'), exposure(40000 - 4 * 3600, 'HR3', 'B3'), exposure(40000 + 9 * 3600, 'HR4', 'B3')]

    def names(self, L=None, **k):
        from iodc import stages
        return [r['targname'] for r in stages.hot_candidates(self.L if L is None else L, self.frame, **k)]

    def test_choice(self):
        from iodc import rules
        for sc, default in (('frozen', ['HR1', 'HR2']), ('v3.0', ['HR1', 'HR2']), ('next', ['HR2'])):      # the default choice stays as it was
            rules.use(sc); self.assertEqual(self.names(), default); self.assertEqual(self.names(hours=2.0), ['HR2']); self.assertEqual(self.names(hours=6), ['HR2', 'HR3'])      # a window given by hand: always the same slit

    def test_other_slits_are_named(self):
        from iodc import hires, stages
        with self.assertRaisesRegex(hires.FrameError, r'other slits.*B5.*B3'): stages.choose_hot(self.L[:1], self.frame, hours=2)
        with self.assertRaisesRegex(hires.FrameError, r'nearest one.*4\.0 h.*--hot-hours'): stages.choose_hot(self.L[2:], self.frame)
        with self.assertRaisesRegex(hires.FrameError, 'no hot star was observed'): stages.choose_hot([], self.frame)
        said = []; self.assertEqual(len(stages.choose_hot(self.L, self.frame, log=said.append)), 2); self.assertIn('WARNING', said[0]); self.assertIn('B5', said[0]); said.clear()      # default rules: used as before, but not silently
        stages.choose_hot(self.L, self.frame, hours=6, log=said.append); self.assertEqual(said, [])

    def test_command_line(self):
        from iodc.cli import parser
        P = parser(); self.assertIsNone(P.parse_args(['run', 'x']).hot_hours)
        for c in (['run', 'x'], ['extract', 'x'], ['batch', 'x']): self.assertEqual(P.parse_args(c + ['--hot-hours', '6']).hot_hours, 6)
        for bad in ('0', '-1', '13', 'nan', 'x'): self.assertEqual(cli('run', 'x', '--hot-hours', bad)[0], 2)

    def test_a_template_of_another_window_is_not_kept_silently(self):
        from iodc import newtemplate, stages
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, 's.json'); json.dump(STAR, open(f, 'w')); S = stages.Star('HD 9407', d, d, f, quiet=True); open(S.path('template.npz'), 'w').close()
            with mock.patch.object(newtemplate, 'load', lambda p: (None, dict(night='20100928'))): stages.make_template(S, dict(template_nights={}), hot_hours=6)
            self.assertIn('--hot-hours', open(S.path('log.txt')).read())


class Blanks(unittest.TestCase):
    """A cosmic ray that overflows the counter leaves blank pixels. If one of them lies on an order, the order finder
    stopped with 'no continuous spectral orders'."""

    def setUp(self):
        from iodc import rules
        self.addCleanup(rules.use, 'v3.0'); old = os.environ.get('IODC_EXTRACT'); self.addCleanup(lambda: os.environ.pop('IODC_EXTRACT', None) if old is None else os.environ.update(IODC_EXTRACT=old))

    @staticmethod
    def frame(nr=960, n=12):
        y = np.arange(nr) / nr; x = np.arange(18 * n + 10); cen = np.array([9 + 18 * k + 5 * y + 2 * y ** 2 for k in range(n)]); rng = np.random.default_rng(5)
        return rng.poisson(20 + sum(3000 * np.exp(-.5 * ((x - c[:, None]) / 1.3) ** 2) for c in cen)) - 20.0, cen

    def test_orders_are_found_through_blank_pixels(self):
        from iodc import hires, rules
        im, cen = self.frame(); clean = hires.trace(im); self.assertEqual(len(clean), 12)
        for rows in ([200, 201], [480]):      # on an order; and in the middle, where the search for orders begins
            bad = im.copy(); bad[rows, int(cen[4, rows[0]])] = np.nan; keep = bad.copy()
            for mode in ('c', 'python'):
                os.environ['IODC_EXTRACT'] = mode; rules.use('next'); t = hires.trace(bad); self.assertEqual(len(t), 12); self.assertLess(np.abs(t - clean).max(), .05); np.testing.assert_array_equal(bad, keep)      # the image itself keeps its blanks: the extraction handles them
                for sc in ('v3.0', 'frozen'):
                    rules.use(sc)
                    with self.assertRaisesRegex(hires.FrameError, 'orders.*blank pixel.*--science next'): hires.trace(bad)

    def test_dark_frame_is_still_refused(self):
        from iodc import hires, rules
        im = np.zeros((960, 226)); im[100, 50] = np.nan
        for sc in rules.NAMES:
            rules.use(sc)
            with self.assertRaises(hires.FrameError): hires.trace(im)

    def test_nights_of_an_earlier_next_are_not_mixed_in(self):
        from iodc import nights, rules
        with tempfile.TemporaryDirectory() as d:
            for sc, old, ok in (('v3.0', 1, True), ('frozen', 1, True), ('next', 1, False), ('next', None, True)):
                rules.use(sc); json.dump(dict(files=[], frames=[], science=sc, rules=nights.revision() if old is None else old), open(os.path.join(d, '20100101.done'), 'w'))
                if ok: self.assertTrue(nights.is_done(d, '20100101'))
                else: self.assertRaises(RuntimeError, nights.is_done, d, '20100101')

    def test_line_up_with_the_hot_star(self):
        """Refraction by the air spreads the orders a little differently for two stars: a smooth tilt is not a mistaken order."""
        from iodc import hires, rules
        ref = np.linspace(15, 600, 16); refused = lambda y: self.assertRaisesRegex(hires.FrameError, 'line up', hires.line_up, y, ref)
        for sc in rules.NAMES: rules.use(sc); self.assertEqual(list(hires.line_up(np.r_[-20, ref + 1.5 + np.linspace(0, 1.9, 16)], ref)), list(range(1, 17)))
        tilt = ref + np.linspace(-.6, 2, 16); rules.use('v3.0'); refused(tilt); rules.use('next'); self.assertEqual(list(hires.line_up(tilt, ref)), list(range(16)))
        jump = ref.copy(); jump[7] += 3; refused(jump); refused(ref + np.linspace(0, 6, 16)); refused(ref + 7)


class ExposureLength(unittest.TestCase):
    """The end stamp can come some seconds after the shutter closed. That does not make two agreeing cards wrong."""

    def test_late_end_stamp(self):
        from iodc import hires, rules
        self.addCleanup(rules.use, 'v3.0'); h = lambda e, l, span: dict(EXPTIME=e, ELAPTIME=l, DATE_BEG='2015-01-01T10:00:00', DATE_END=f'2015-01-01T10:{span // 60:02d}:{span % 60:02d}')
        for q, good in ((h(600.1, 600, 623), 600.1), (h(900.1, 900, 947), 900.1), (h(1.5, 1146, 1152), 1146), (h(368.6, 308, 379), 368.6), (h(0.1, 329, 330), 329), (h(100.0, 100, 101), 100.0)):
            rules.use('next'); self.assertEqual(hires.length(q), good); rules.use('v3.0'); self.assertEqual(hires.length(q), 329 if good == 329 else q['EXPTIME'])      # default: as before
        rules.use('next')
        for q in (h(0.1, 20, 330), h(200, 200, 330), h(500, 500, 330)): self.assertRaises(hires.FrameError, hires.length, q)


if __name__ == '__main__': unittest.main()
