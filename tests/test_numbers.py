"""The accuracy numbers in README.md and docs/ are those of the result files in out/, and version numbers agree. No network, no fit."""
import csv, os, re, subprocess, sys, unittest
import common  # noqa: F401

read = lambda *p: open(os.path.join(common.ROOT, *p), encoding='utf-8').read()


@unittest.skipUnless(os.path.exists(os.path.join(common.ROOT, 'out', 'v3_heldout_nights.csv')), 'needs the result files (source tree)')
class Numbers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.check = subprocess.run([sys.executable, '-I', os.path.join(common.ROOT, 'scripts', 'v3', 'heldout_check.py')], capture_output=True, text=True, check=True).stdout
        cls.preset, cls.second = read('out', 'v3_heldout_score.txt'), read('out', 'v3_heldout_second_look.txt'); cls.docs = {d: re.sub(r'\s+', ' ', read(*d.split('/'))) for d in ('README.md', 'docs/v3_heldout.md', 'docs/defaults.md', 'CHANGELOG.md')}

    def has(self, text, *docs):
        for d in docs: self.assertIn(re.sub(r'\s+', ' ', text), self.docs[d], d)

    def test_stored_output_is_current(self): self.assertEqual(self.check, read('out', 'v3_heldout_check.txt'))

    def test_steady_stars(self):
        n = 0
        for m in re.finditer(r'held-out \| (HD \d+): (\d+) nights, d (\S+ \+- \S+) m/s, z (\S+);', self.check):
            q = re.search(rf'^{m[1]}[ :(].*?nights (\d+).*?d rms (\S+ \+- [\d.]+)', self.preset, re.M); self.assertEqual((q[1], q[2]), (m[2], m[3]), m[1])      # the table of velocities gives the score written on the day
            if m[1] not in ('HD 143761', 'HD 210277', 'HD 186427'): self.has(f'| {m[1]} | {m[2]} | {m[3]} | {m[4]} |', 'README.md', 'docs/v3_heldout.md'); n += 1
        self.assertEqual(n, 6); p = re.search(r'STEADY pooled: (\d+) nights, 6 stars, d rms (\S+ \+- \S+) m/s; z rms (\S+); within 1 sigma (\d+)%, within 2 sigma (\d+)%', self.preset); self.assertIn(f'six steady stars: {p[2]} m/s, {p[1]} nights', self.check); self.assertIn(f'z {p[3]}, within 1 sigma {p[4]}%, within 2 sigma {p[5]}%', self.check)
        self.has(f'| {p[1]} | **{p[2]}** | {p[3]} |', 'README.md', 'docs/v3_heldout.md'); self.has(f'{p[4]}% of the nights lie within 1 error bar and {p[5]}% within 2', 'docs/v3_heldout.md'); self.has(p[2], 'CHANGELOG.md')

    def test_planets(self):
        for hd, name in (('143761', 'rho CrB b'), ('210277', 'HD 210277 b'), ('186427', '16 Cyg B b')):
            m = re.search(rf'HD {hd} .*?d rms (\S+ \+- [\d.]+);.*?K ours (\S+ \+- [\d.]+), K published same nights (\S+ \+- [\d.]+) \(literature ([\d.]+)\)', self.preset)
            self.has(f'| {name} | 20 | {m[2]} | {m[3]} | {m[4]} |', 'README.md'); self.has(f'| 20 | {m[1]} | {m[2]} | {m[3]} | {m[4]} |', 'docs/v3_heldout.md')
        self.assertAlmostEqual(100 * (42.25 / 38.9 - 1), 8.6, places=1)

    def test_second_looks_and_tuning(self):
        g = lambda pat: re.search(pat, self.check)
        self.has(g(r'without exposures of 16 Cyg A: (\S+ \+- \S+)')[1], 'docs/v3_heldout.md'); self.has(g(r'exposure length corrected: (\S+ \+- \S+)')[1], 'docs/v3_heldout.md')
        x = [g(p)[1] for p in (r'HD 12051.*?d (\S+) ', r'HD 12051.*corrected: (\S+)', r'HD 51419.*?d (\S+) ', r'HD 51419.*corrected: (\S+)')]; self.has(f'd {x[0]} -> {x[1]} m/s, HD 51419 {x[2]} -> {x[3]}', 'docs/defaults.md')
        t = g(r'tuning, four stars: (\S+ \+- \S+) m/s, 78 nights; with N instead of N - 1: (\S+)'); q = g(r'tuning, three steady stars: (\S+ \+- \S+) m/s, 51 nights; with N instead of N - 1: (\S+)'); v = re.search(r'pooled (\S+) steady3 (\S+)', read('out', 'v3_version2_all_nights.txt'))
        self.has(f'pooled {v[1]} m/s with version 2 (all nights), {t[2]} with version 3; three steady stars {v[2]} and {q[2]}', 'docs/v3_heldout.md'); self.has(f'{t[1]} and {q[1]}', 'docs/v3_heldout.md'); self.has(t[1], 'README.md'); self.has(f'{v[1]} with version 2, {t[2]} with version 3', 'README.md')
        s = re.search(r'HD 186427: (\d+) exposures used in 20 nights; other target name (\d+),.*?nights touched (\d+)', self.second); self.has(f'{s[2]} of its {s[1]} exposures', 'README.md'); self.has(f'{s[2]} of the {s[1]} exposures, in {s[3]} of the 20 nights', 'docs/v3_heldout.md')
        w = [float(r['change_with_corrected_time_ms']) for r in csv.DictReader(open(os.path.join(common.ROOT, 'out', 'v3_heldout_nights.csv'))) if r['group'] == 'held-out']; self.has(f'Largest change of a night: {max(map(abs, w)):.1f} m/s', 'docs/defaults.md')
        i = [float(x) for x in re.findall(r'injm10: slope (\S+)', self.preset)]; self.assertEqual(len(i), 6); self.has(f'{min(i):.3f} to {max(i):.3f}', 'docs/v3_heldout.md')

    def test_barycentric_slope(self):
        o = subprocess.run([sys.executable, '-I', os.path.join(common.ROOT, 'scripts', 'v3', 'barycentric_slope.py')], capture_output=True, text=True, check=True).stdout; self.assertEqual(o, read('out', 'v3_barycentric_slope.txt'))
        for k, row in (('six steady stars', 'six steady held-out stars'), ('tuning, four stars', 'four tuning stars'), ('HD 143761', 'HD 143761 (rho CrB)'), ('HD 210277', 'HD 210277'), ('HD 186427', '16 Cyg B, clean nights'), ('all thirteen', 'all thirteen')): m = re.search(re.escape(k) + r': (\d+) nights, slope (\S+ \+- \S+)', o); self.has(f'| {row} | {m[1]} | {m[2]} |', 'docs/v3_heldout.md')

    def test_16_cyg_b_again(self):
        m = re.search(r'scored 20 d (\S+ \+- \S+) .*\nK ours (\S+ \+- \S+),', read('out', 'v3_16cygb_default.txt')); self.has(f'd = {m[1]} m/s and an amplitude of {m[2]} m/s', 'README.md'); self.has(f'd {m[1]} m/s instead of 115.08; K {m[2]}', 'docs/v3_heldout.md'); self.has(f'115.08 -> {m[1].split()[0]} m/s', 'docs/defaults.md')
        m = re.search(r'frozen flats d (\S+), own flats d (\S+) \((\d+) nights\); change rms (\S+), max (\S+);', read('out', 'v3_flats.txt')); self.has(f'change by {float(m[4]):.1f} m/s rms, at most {float(m[5]):.1f} m/s; d {m[1]} -> {m[2]} m/s ({m[3]} nights)', 'docs/defaults.md')

    def test_selection(self):
        s = read('out', 'v3_selection.txt'); a, b = map(int, re.search(r'all: (\d+) exposures -> (\d+)', s).groups()); self.has(f'tested on {a} exposures of the 13 stars', 'docs/defaults.md'); self.has(f'{b} kept, {a - b} left out', 'docs/defaults.md'); self.assertNotIn('DIFFERENT', s); self.assertNotIn('DIFFERENT', read('out', 'v3_frozen_check.txt'))

    def test_example_55_cnc(self):
        o = read('out', 'v3_orbits.txt'); m = re.search(r'P (\S+) \+- (\S+) d, K (\S+) \+- (\S+) m/s', o); self.has(f'period {m[1]} +- {m[2]} days, amplitude {float(m[3]):.1f} +- {float(m[4]):.1f} m/s', 'README.md')

    def test_nothing_unfinished_or_private(self):
        for d, t in self.docs.items(): self.assertNotRegex(t, r'@[A-Z]+@|TODO|not released')
        for base, dirs, files in os.walk(common.ROOT):
            dirs[:] = [x for x in dirs if x not in ('.git', 'build', 'dist', '__pycache__') and not x.endswith('.egg-info') and not os.path.exists(os.path.join(base, x, 'pyvenv.cfg'))]
            for f in files:
                if f.endswith(('.py', '.md', '.txt', '.toml', '.cff', '.yml', '.json', '.csv', '.sh')) and f != 'test_numbers.py': self.assertNotRegex(open(os.path.join(base, f), encoding='utf-8').read(), r'/home/[a-z]|/root/', os.path.join(base, f))

    def test_links_and_versions(self):
        for d in ['README.md'] + ['docs/' + f for f in os.listdir(os.path.join(common.ROOT, 'docs')) if f.endswith('.md')]:
            for l in re.findall(r'\]\(([^)#:]+)\)', read(*d.split('/'))): self.assertTrue(os.path.exists(os.path.join(common.ROOT, os.path.dirname(d), l)), (d, l))
        v = re.search(r'^version = "(.+)"', read('pyproject.toml'), re.M)[1]; self.assertIn(f'\nversion: {v}\n', read('CITATION.cff')); self.assertIn(f'## {v} (', read('CHANGELOG.md'))


if __name__ == '__main__': unittest.main()
