"""Builds the C libraries as part of `pip install` (everything else is in pyproject.toml). Needs a C compiler; OpenMP is used if it is there.
IODC_PORTABLE=1 builds without -march=native, for wheels that go to another machine."""
import os, shutil, subprocess, sys
from setuptools import setup, Distribution
from setuptools.command.build_py import build_py

NATIVE = [] if os.environ.get('IODC_PORTABLE') else ['-march=native']
LIBS = {      # name: (source, flags); the shared kernel and the extraction must be built with contraction off (see Makefile)
    'libiodc.so': ('src/iodc.c', ['-ffp-contract=fast']), 'libiodk_cpu.so': ('src/iodk_cpu.c', ['-ffp-contract=off']), 'libioex.so': ('src/ioex.c', ['-ffp-contract=off'])}


def compile_all(target):
    cc = os.environ.get('CC') or shutil.which('gcc') or shutil.which('cc') or shutil.which('clang')
    if not cc: sys.exit('iodine-c needs a C compiler (gcc or clang)')
    for name, (src, extra) in LIBS.items():
        base = [cc, '-std=gnu11', '-O3', *extra, '-fno-math-errno', '-fno-trapping-math', '-fPIC', '-shared', '-o', os.path.join(target, name), src, '-lm']
        wide = ['-mprefer-vector-width=512'] if NATIVE and 'iodk' in name else []      # whole 64-byte vectors where the processor has them; other processors' compilers refuse the option
        for opt in ([*wide, *NATIVE, '-fopenmp'], NATIVE + ['-fopenmp'], ['-fopenmp'], wide + NATIVE, NATIVE, []):      # clang on macOS has no OpenMP and may refuse -march=native
            r = subprocess.run(base[:3] + opt + base[3:], capture_output=True, text=True)
            if r.returncode == 0: break
        else: sys.exit(f'compiling {src} failed:\n{r.stderr}')


class Build(build_py):
    def run(self):
        super().run(); compile_all(os.path.join(self.build_lib, 'iodc'))


class Binary(Distribution):
    def has_ext_modules(self): return True      # the wheel holds machine code


setup(cmdclass={'build_py': Build}, distclass=Binary)
