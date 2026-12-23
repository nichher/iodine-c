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


if __name__ == '__main__': unittest.main()
