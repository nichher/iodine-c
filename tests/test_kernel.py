"""The two loop orders of src/iodk_kernel.h (plain: the GPU; vectorised: the CPU build) must give the same bits, on this processor and, if a
cross compiler and qemu are installed, on ARM. Also the quicker median and the chunk structs of iodc.c."""
import ctypes as C, os, shutil, subprocess, tempfile, unittest, warnings
import numpy as np
from common import ROOT
from iodc import combine, core

FLAGS = ['-std=gnu11', '-O3', '-ffp-contract=off', '-fno-math-errno', '-fno-trapping-math']


def run(cc, flags, vec, before=()):
    with tempfile.TemporaryDirectory() as d:
        exe = os.path.join(d, 'k'); subprocess.run([cc, *FLAGS, *flags, f'-DIODK_VEC={vec}', '-o', exe, os.path.join(ROOT, 'tests', 'kernel_check.c'), '-lm'], check=True, capture_output=True)
        return subprocess.run([*before, exe], check=True, capture_output=True, text=True).stdout


class KernelTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cc = os.environ.get('CC') or shutil.which('gcc') or shutil.which('cc')
        if not cls.cc: raise unittest.SkipTest('needs a C compiler')
        cls.ref = run(cls.cc, [], 0)

    def test_covers_cases(self): self.assertEqual(len(self.ref.splitlines()), 91); self.assertIn('status 3', self.ref); self.assertGreater(self.ref.count('status 0'), 80)

    def test_vector_loops_same_bits(self): self.assertEqual(run(self.cc, [], 1), self.ref)

    def test_native_same_bits(self):
        for f in (['-march=native'], ['-march=native', '-mprefer-vector-width=512']):
            try: out = run(self.cc, f, 1)
            except subprocess.CalledProcessError as e:
                if e.stderr: continue      # an option this compiler does not know
                raise
            self.assertEqual(out, self.ref)

    def test_arm_same_bits(self):
        cc, q = shutil.which('aarch64-linux-gnu-gcc'), shutil.which('qemu-aarch64-static')
        if not (cc and q): self.skipTest('needs aarch64-linux-gnu-gcc and qemu-aarch64-static')
        for v in (0, 1): self.assertEqual(run(cc, ['-static'], v, [q]), self.ref)


class PythonTest(unittest.TestCase):
    def test_nanmedian(self):
        r = np.random.default_rng(1)
        for t in range(400):
            sh = tuple(r.integers(1, 9, r.integers(1, 4))) if t % 40 else (int(r.integers(1, 12)), 700); x = r.normal(size=sh)
            if t % 4 == 1: x[r.random(sh) < .4] = np.nan
            if t % 4 == 2: x[r.random(sh) < .3] = np.inf; x[r.random(sh) < .3] = -np.inf; x[r.random(sh) < .2] = np.nan
            if t % 4 == 3: x = np.round(x) + 0.0
            for ax in (None, *range(len(sh))):
                for kd in (False, True):
                    with warnings.catch_warnings(): warnings.simplefilter('ignore'); a = np.asarray(np.nanmedian(x, axis=ax, keepdims=kd))
                    b = np.asarray(combine.nanmedian(x, ax, kd)); self.assertEqual(a.shape, b.shape); np.testing.assert_array_equal(a, b)

    def test_chunk_layout(self):
        """The numpy layout of iodc_chunk is the one ctypes gives."""
        self.assertEqual(core._CHUNK.itemsize, C.sizeof(core._Chunk)); a = np.zeros(3, core._CHUNK); a['npix'] = 80; a['whi'] = 5.5; a['flux'] = 4096; k = (core._Chunk * 3).from_buffer(a)
        self.assertEqual((k[2].npix, k[2].whi, C.cast(k[2].flux, C.c_void_p).value), (80, 5.5, 4096))


if __name__ == '__main__': unittest.main()
