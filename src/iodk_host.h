/* iodk_host.h: host-side preparation shared by the CPU and GPU drivers (plain C, valid C++). Builds, once per chunk, the
 * spline coefficients of the iodine atlas window and of the template. Runs on the CPU in both builds, so both hand the
 * kernel the same bits. */
#ifndef IODK_HOST_H
#define IODK_HOST_H
#include "iodk_kernel.h"
#include <stdlib.h>
#include <string.h>
#define IODK_MAXATLAS 8192   /* most atlas knots in the window of one chunk */

/* not-a-knot cubic spline, piecewise polynomials c[4][n-1]; work needs 5n. Only the recurrence in the middle is serial. */
static int iodk_spline_build(int n, const double *IODK_RESTRICT x, const double *IODK_RESTRICT y, double *IODK_RESTRICT c, double *IODK_RESTRICT work) {
    double *IODK_RESTRICT a = work, *IODK_RESTRICT b = work + n, *IODK_RESTRICT m = work + 2 * n, *IODK_RESTRICT hh = work + 3 * n, *IODK_RESTRICT sl = work + 4 * n;
    double *IODK_RESTRICT c0 = c, *IODK_RESTRICT c1 = c + (n - 1), *IODK_RESTRICT c2 = c + 2 * (n - 1), *IODK_RESTRICT c3 = c + 3 * (n - 1);
    double h0, h1, hl, hk, prev_b = 0, prev_a = 0;
    int i;
    if (n < 4) return -1;
    for (i = 0; i < n - 1; i++) { hh[i] = x[i + 1] - x[i]; sl[i] = (y[i + 1] - y[i]) / hh[i]; }
    h0 = hh[0]; h1 = hh[1]; hl = hh[n - 2]; hk = hh[n - 3];
    for (i = 1; i <= n - 2; i++) {
        double hm = hh[i - 1], hp = hh[i];
        double low = hm, dia = 2 * (hm + hp), up = hp, den;
        double rhs = 3 * (sl[i] - sl[i - 1]);
        if (i == 1) { dia += hm * (1 + h0 / h1); up -= hm * h0 / h1; low = 0; }
        if (i == n - 2) { dia += hp * (1 + hl / hk); low -= hp * hl / hk; up = 0; }
        den = dia - low * prev_a;
        prev_a = a[i] = up / den;
        prev_b = b[i] = (rhs - low * prev_b) / den;
    }
    m[n - 2] = b[n - 2];
    for (i = n - 3; i >= 1; i--) m[i] = b[i] - a[i] * m[i + 1];
    m[0] = (1 + h0 / h1) * m[1] - (h0 / h1) * m[2];
    m[n - 1] = (1 + hl / hk) * m[n - 2] - (hl / hk) * m[n - 3];
    for (i = 0; i < n - 1; i++) {
        c0[i] = y[i];
        c1[i] = sl[i] - hh[i] * (2 * m[i] + m[i + 1]) / 3;
        c2[i] = m[i];
        c3[i] = (m[i + 1] - m[i]) / (3 * hh[i]);
    }
    return 0;
}

/* the piece of the atlas one chunk needs: number of knots (0: chunk not usable) and the first one. win: wavelengths it must enclose */
static int iodk_window(const double *awave, int natlas, const double *tw, const double *tf, int ntem, const double *win, int *first) {
    double a = win[0], b = win[1];
    int j, m, bad = 0;
    *first = 0;
    if (!(a < b && a >= awave[0] && b <= awave[natlas - 1])) return 0;
    *first = iodk_bracket(natlas, awave, a - 0.15); /* +-0.15 A is 8 km/s: ample room for the fit to move */
    m = iodk_bracket(natlas, awave, b + 0.15) + 1 - *first + 1;
    if (m > IODK_MAXATLAS || m < 4) return 0;
    for (j = 0; j < ntem; j++) bad |= !iodk_finite(tw[j]) | !iodk_finite(tf[j]);
    return bad ? 0 : m;
}

/* spline coefficients of one chunk: atlas window (m knots) and template, each divided by its mean; work needs 5 max(m, ntem) */
static int iodk_coeffs(int m, const double *aw, const double *af, int ntem, const double *tw, const double *tf, double *ac, double *tc, double *work) {
    double s = 0;
    int j;
    for (j = 0; j < m; j++) s += af[j];
    s /= m;
    if (iodk_spline_build(m, aw, af, ac, work)) return -1;
    for (j = 0; j < 4 * (m - 1); j++) ac[j] /= s;
    s = 0;
    for (j = 0; j < ntem; j++) s += tf[j];
    s /= ntem;
    if (iodk_spline_build(ntem, tw, tf, tc, work)) return -1;
    for (j = 0; j < 4 * (ntem - 1); j++) tc[j] /= s;
    return 0;
}
#endif
