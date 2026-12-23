/* CPU driver of the shared kernel: one chunk per OpenMP task. Same entry point as the GPU driver (iodk_cuda.cu). */
#include "iodk_host.h"
#include <stdint.h>
#ifdef _OPENMP
#include <omp.h>
#endif
const char *iodk_backend(void) { return "cpu"; }
int iodk_version(void) { return IODK_VERSION; }
#define ROW(a, s) ((a) ? (a) + (size_t)i * (s) : NULL)
int iodk_fit_many(const iodk_cfg *c, int n, const double *awave, const double *aflux, int natlas, const double *flux, const double *sw,
                  const double *twave, const double *tflux, int ntem, const double *window, const double *ltab, double *p,
                  const unsigned char *vary, const double *lo, const double *hi, const double *pm, const double *ps, double *err,
                  double *chi2, int *neval, int *status, double *model, int nth) {
    int np = iodk_np(c), nk = iodk_nk(c), npix = c->npix, fail = 0, nomem = 0;
    long nws = iodk_ws_size(c), mx = ntem > IODK_MAXATLAS ? ntem : IODK_MAXATLAS;
    if (c->pad < c->hw || npix < 4 || c->os < 2 || c->os % 2 || c->nlsf > IODK_MAXLSF) return -1;
    (void)nth;
#pragma omp parallel num_threads(nth > 0 ? nth : omp_get_max_threads())
    {
        /* per thread: scratch of the fit, atlas and template coefficients, work space of the splines */
        double *raw = (double *)malloc((nws + 4 * IODK_MAXATLAS + 4 * (size_t)ntem + 5 * mx + 8) * sizeof(double));
        double *ws = raw ? (double *)(((uintptr_t)raw + 63) / 64 * 64) : NULL, *ac = ws ? ws + nws : NULL, *tc = ws ? ac + 4 * IODK_MAXATLAS : NULL, *work = ws ? tc + 4 * (size_t)ntem : NULL;
        if (!raw) {
#pragma omp atomic write
            nomem = 1;
        }
#pragma omp for schedule(dynamic, 8)
        for (int i = 0; i < n; i++) {
            iodk_chunk k;
            const double *tw = twave + (size_t)i * ntem, *tf = tflux + (size_t)i * ntem;
            int s = IODK_NAN, j, first = 0, m = ws ? iodk_window(awave, natlas, tw, tf, ntem, window + 2 * (size_t)i, &first) : 0;
            if (m && !iodk_coeffs(m, awave + first, aflux + first, ntem, tw, tf, ac, tc, work)) {
                k.flux = flux + (size_t)i * npix; k.sw = sw + (size_t)i * npix;
                k.ax = awave + first; k.ac = ac; k.an = m;
                k.tx = tw; k.tc = tc; k.tn = ntem;
                k.ltab = ROW(ltab, nk); k.lo = lo + (size_t)i * np; k.hi = hi + (size_t)i * np; k.pm = ROW(pm, np); k.ps = ROW(ps, np);
                k.vary = vary + (size_t)i * np;
                s = iodk_fit(c, &k, p + (size_t)i * np, ROW(err, np), ROW(chi2, 1), ROW(neval, 1), ROW(model, npix), ws);
            } else {
                for (j = 0; j < np; j++) { p[(size_t)i * np + j] = NAN; if (err) err[(size_t)i * np + j] = NAN; }
                if (chi2) chi2[i] = NAN;
                if (neval) neval[i] = 0;
                if (model) for (j = 0; j < npix; j++) model[(size_t)i * npix + j] = NAN;
            }
            if (status) status[i] = s;
#pragma omp atomic
            fail += s == IODK_NOCOVER || s == IODK_NAN;
        }
        free(raw);
    }
    return nomem ? -1 : fail;
}
