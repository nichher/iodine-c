/* Fits invented spectra of many shapes with src/iodk_kernel.h and prints every result as bits. tests/test_kernel.py compiles this file with
 * IODK_VEC=0 (the loops the GPU runs) and IODK_VEC=1 (the loops of the CPU build) and wants the same output; the program also runs on other
 * processors, e.g. aarch64-linux-gnu-gcc -O3 -ffp-contract=off -static ... && qemu-aarch64-static. No maths library functions besides those
 * of the kernel are used, so that the input is the same everywhere. */
#include "../src/iodk_host.h"
#include <stdint.h>
#include <stdio.h>
static uint64_t seed = 88172645463325252ull;
static double rnd(void) { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; return (double)(seed >> 11) / 9007199254740992.0; }
static uint64_t bits(double v) { uint64_t b; memcpy(&b, &v, 8); return v != v ? 0x7ff8000000000000ull : b; }   /* any NaN counts as the same */
static void add(uint64_t *h, const double *v, long n) { for (long i = 0; i < n; i++) { *h ^= bits(v[i]); *h *= 1099511628211ull; } }
static double *spectrum(int n, double depth) { /* 1 with random dips, smoothed */
    double *y = (double *)malloc(n * sizeof(double)), *z = (double *)malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) y[i] = rnd() < .12 ? 1 - depth * rnd() : 1;
    for (int r = 0; r < 3; r++) { for (int i = 0; i < n; i++) z[i] = (y[i ? i - 1 : 0] + 2 * y[i] + y[i < n - 1 ? i + 1 : i]) / 4; memcpy(y, z, n * sizeof(double)); }
    free(z);
    return y;
}

int main(void) {
    static const int shape[][4] = {{4, 10, 80, 10}, {4, 10, 80, 10}, {4, 10, 80, 10}, {2, 7, 37, 9}, {6, 5, 90, 6}, {4, 6, 41, 6}, {8, 9, 64, 11}, {4, 1, 24, 2}, {2, 10, 80, 10}};
    int status[5] = {0};
    for (int run = 0; run < 90; run++) {
        const int *q = shape[run % 9];
        iodk_cfg c;
        memset(&c, 0, sizeof c);
        c.os = q[0]; c.hw = q[1]; c.npix = q[2]; c.pad = q[3]; c.maxiter = 60; c.ftol = 1e-9; c.lam0 = 1e-3;
        c.lsf_kind = (run / 9) % 3 == 2 ? IODK_LSF_FIXED : (run / 9) % 3 ? IODK_LSF_GAUSS : IODK_LSF_MULTIGAUSS;
        if (c.hw < 4 && c.lsf_kind == IODK_LSF_MULTIGAUSS) c.lsf_kind = IODK_LSF_GAUSS;
        c.nlsf = c.lsf_kind == IODK_LSF_GAUSS;
        if (c.lsf_kind == IODK_LSF_MULTIGAUSS) {
            c.ngauss = run % 2 ? 11 : 5; c.central = c.ngauss / 2; c.nlsf = c.ngauss - 1;
            for (int g = 0; g < c.ngauss; g++) { c.gpos[g] = (g - c.central) * (run % 2 ? .87 : 1.1); c.gsig[g] = g == c.central ? .75 : .55; }
        }
        int np = iodk_np(&c), nk = iodk_nk(&c), n = c.npix, na = 1500, nt = 700, first, m, st, ne = 0, i;
        double d = .0145, w0 = 5500 + 400 * rnd(), half = (n / 2 + c.pad + 4) * d, *aw = (double *)malloc(na * 8), *tw = (double *)malloc(nt * 8), *af = spectrum(na, .7), *tf = spectrum(nt, .9);
        for (i = 0; i < na; i++) aw[i] = w0 - half - .4 + (2 * half + .8) * (i + .3 * rnd()) / (na - 1);
        for (i = 0; i < nt; i++) tw[i] = w0 - half * (run % 7 == 3 ? .8 : 1.1) + 2 * half * (run % 7 == 3 ? .8 : 1.1) * i / (nt - 1);   /* sometimes too short: held at the ends */
        double *ac = (double *)malloc(4 * na * 8), *tc = (double *)malloc(4 * nt * 8), *work = (double *)malloc(5 * na * 8), win[2] = {w0 - half, w0 + half};
        double *raw = (double *)malloc((iodk_ws_size(&c) + 8) * 8), *ws = (double *)(((uintptr_t)raw + 63) / 64 * 64);
        double p[IODK_MAXP], t[IODK_MAXP], lo[IODK_MAXP], hi[IODK_MAXP], pm[IODK_MAXP], ps[IODK_MAXP], err[IODK_MAXP], chi2 = 0, flux[128], sw[128], mod[128], ltab[400], s = 0;
        unsigned char vary[IODK_MAXP];
        m = iodk_window(aw, na, tw, tf, nt, win, &first);
        if (!m || iodk_coeffs(m, aw + first, af + first, nt, tw, tf, ac, tc, work)) { printf("run %d: no window\n", run); return 1; }
        for (i = 0; i < nk; i++) { double u = (double)(i - nk / 2) / c.os; s += ltab[i] = iodk_expm(.3 * u * u); }
        for (i = 0; i < nk; i++) ltab[i] /= s;
        memset(t, 0, sizeof t);
        t[K_VEL] = 400 * (rnd() - .5); t[K_TEM] = .9 + .2 * rnd(); t[K_IOD] = .9 + .2 * rnd(); t[K_W0] = w0; t[K_W1] = d; t[K_C0] = 2e4; t[K_C1] = 20 * (rnd() - .5);
        if (run % 4 == 1) t[K_W2] = 1e-8;
        for (i = K_LSF; i < np; i++) t[i] = c.lsf_kind == IODK_LSF_GAUSS ? 3.5 : .1 + .5 * rnd();
        iodk_chunk k;
        memset(&k, 0, sizeof k);
        k.flux = flux; k.sw = sw; k.ax = aw + first; k.ac = ac; k.an = m; k.tx = tw; k.tc = tc; k.tn = nt; k.ltab = ltab; k.lo = lo; k.hi = hi; k.vary = vary;
        iodk_ws w;
        iodk_ws_init(&c, &w, ws);
        if (iodk_model(&c, &k, &w, t, mod)) { printf("run %d: no model\n", run); return 1; }
        for (i = 0; i < n; i++) { flux[i] = floor(mod[i] + 250 * (rnd() - .5)); sw[i] = run % 3 ? 1 / 141.0 : 1; if (rnd() < .03) { sw[i] = 0; if (run % 2) flux[i] = sqrt(-1.0); } }
        for (i = 0; i < np; i++) {
            vary[i] = 1; lo[i] = -1.0 / 0.0; hi[i] = 1.0 / 0.0; pm[i] = t[i]; ps[i] = 0; p[i] = t[i];
            if (i >= K_LSF) { p[i] = c.lsf_kind == IODK_LSF_GAUSS ? 4 : .3; lo[i] = run % 5 ? -.4 : .15; hi[i] = c.lsf_kind == IODK_LSF_GAUSS ? 9 : 1; ps[i] = 3; }
        }
        p[K_VEL] += 60; p[K_W0] += 2e-3; p[K_TEM] = p[K_IOD] = 1; vary[K_W2] = run % 4 == 1; vary[K_C2] = run % 4 == 2; vary[K_TEM] = run % 6 != 5;
        if (run % 5 == 0) { lo[K_IOD] = .97; hi[K_TEM] = 1.03; }                       /* parameters that end on a limit */
        if (run % 5 == 4) { k.pm = pm; k.ps = ps; }
        if (run == 40) flux[3] = sw[3] = 1.0 / 0.0;                                    /* spoilt data */
        st = iodk_fit(&c, &k, p, err, &chi2, &ne, mod, ws);
        uint64_t h = 1469598103934665603ull;
        add(&h, ac, 4 * (m - 1)); add(&h, tc, 4 * (nt - 1)); add(&h, p, np); add(&h, err, np); add(&h, mod, n); add(&h, &chi2, 1);
        printf("%d kind %d status %d evaluations %d velocity %016llx all %016llx\n", run, c.lsf_kind, st, ne, (unsigned long long)bits(p[0]), (unsigned long long)h);
        status[st]++;
        free(aw); free(tw); free(af); free(tf); free(ac); free(tc); free(work); free(raw);
    }
    printf("status counts %d %d %d %d %d\n", status[0], status[1], status[2], status[3], status[4]);
    return 0;
}
