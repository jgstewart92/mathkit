#include "../include/mk_poisson.h"
#include "t.h"
#include <float.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define TP (2 * T_PI)
static unsigned long long fnv(unsigned long long h, const void *p, size_t n)
{
    const unsigned char *c = p;
    for (size_t i = 0; i < n; i++) h = (h ^ c[i]) * 1099511628211ULL;
    return h;
}
static double maxabs(const double *a, size_t n)
{
    double m = 0;
    for (size_t k = 0; k < n; k++) m = fmax(m, fabs(a[k]));
    return m;
}
static double maxdiff(const double *a, const double *b, size_t n)
{
    double m = 0;
    for (size_t k = 0; k < n; k++) {
        const double d = fabs(a[k] - b[k]);
        if (d > m || d != d) m = d;
    }
    return m;
}
/* the second-difference stencil applied to phi: periodic (wrap) or with phi = 0 one step past each end */
static void stencil(const double *phi, double *out, const int n[3], const double h[3], int periodic)
{
    for (int k = 0; k < n[2]; k++)
        for (int j = 0; j < n[1]; j++)
            for (int i = 0; i < n[0]; i++) {
                const int c[3] = {i, j, k};
                const size_t q = ((size_t)k * n[1] + j) * n[0] + i, st[3] = {1, (size_t)n[0], (size_t)n[0] * n[1]};
                double s = 0;
                for (int a = 0; a < 3; a++) {
                    if (n[a] == 1 && periodic) continue;
                    if (h[a] == 0) continue;
                    double lo, hi;
                    if (periodic) {
                        lo = phi[c[a] ? q - st[a] : q + (size_t)(n[a] - 1) * st[a]];
                        hi = phi[c[a] < n[a] - 1 ? q + st[a] : q - (size_t)(n[a] - 1) * st[a]];
                    } else lo = c[a] ? phi[q - st[a]] : 0, hi = c[a] < n[a] - 1 ? phi[q + st[a]] : 0;
                    s += (lo - 2 * phi[q] + hi) / (h[a] * h[a]);
                }
                out[q] = s;
            }
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void range_rows(void)
{
    int n[2] = {4, 4};
    double rho[16], phi[16], l[2] = {1e300, 1e-300};
    for (int i = 0; i < 16; i++) rho[i] = i % 4 == 0 ? 1 : i % 4 == 2 ? -1 : 0, phi[i] = 7;
    int r = mk_poisson_periodic(rho, phi, 2, n, l, MK_POIS_SPECTRAL);
    CHECK(r == -1 && phi[0] == 7, "periodic Poisson on lengths 1e300 and 1e-300 (no common scale): %d (-1), phi untouched (%g)", r, phi[0]);
    l[0] = 0x1p520, l[1] = 0x1p100;
    for (int i = 0; i < 16; i++) rho[i] *= 1e-20;
    r = mk_poisson_periodic(rho, phi, 2, n, l, MK_POIS_SPECTRAL);
    double expect = -(double)(1e-20L * 0x1p1040L / (4 * T_PI * T_PI));
    CHECK(r == 0 && isfinite(phi[0]) && fabs(phi[0] / expect - 1) < 1e-13, "periodic Poisson on lengths 2^520 and 2^100, a mode along the first: %d, phi %.17g (%.17g)", r, phi[0], expect);
    int n2 = 2;
    double r2[2] = {DBL_TRUE_MIN, -DBL_TRUE_MIN}, p2[2], l2 = 0x1p500;
    r = mk_poisson_periodic(r2, p2, 1, &n2, &l2, MK_POIS_SPECTRAL);
    expect = -0x1p-74 / (4 * T_PI * T_PI);
    CHECK(r == 0 && isfinite(p2[0]) && fabs(p2[0] / expect - 1) < 1e-13, "periodic Poisson, source +-2^-1074 on a length 2^500: %d, phi %.17g (%.17g)", r, p2[0], expect);
}
int main(void)
{
    /* periodic, spectral: a field of modes inside the band (the Nyquist cosine along axis 0 among them) solved to rounding */
    {
        static const int sizes[4][4] = {{3, 16, 12, 10}, {3, 7, 11, 13}, {2, 9, 16, 1}, {1, 31, 1, 1}};
        static const double lens[4][3] = {{1, 0.75, 2}, {1, 1, 1}, {0.5, 3, 1}, {2.5, 1, 1}};
        for (int c = 0; c < 4; c++) {
            const int dim = sizes[c][0], *n = sizes[c] + 1;
            const double *l = lens[c];
            const size_t N = (size_t)n[0] * n[1] * n[2];
            double *phi = malloc(sizeof(double) * 3 * N), *rho = phi + N, *got = rho + N;
            const int m0 = n[0] / 2;
            for (int k = 0; k < n[2]; k++)
                for (int j = 0; j < n[1]; j++)
                    for (int i = 0; i < n[0]; i++) {
                        const double x = i * l[0] / n[0], y = j * l[1] / n[1], z = k * l[2] / n[2];
                        const double kx1 = TP * 1 / l[0], kx2 = TP * 2 / l[0], ky = dim > 1 ? TP * (n[1] / 3) / l[1] : 0, kz = dim > 2 ? TP * 1 / l[2] : 0;
                        const double a = sin(kx2 * x) * cos(ky * y) * (dim > 2 ? sin(kz * z) + 0.5 : 1);
                        const double b = 0.5 * cos(kx1 * x + (dim > 1 ? TP * 1 / l[1] * y : 0)), nyq = n[0] % 2 ? 0 : 0.25 * (i % 2 ? -1 : 1);
                        const size_t q = ((size_t)k * n[1] + j) * n[0] + i;
                        phi[q] = a + b + nyq;
                        rho[q] = -(kx2 * kx2 + ky * ky) * sin(kx2 * x) * cos(ky * y) * (dim > 2 ? 0.5 : 1) - (kx2 * kx2 + ky * ky + kz * kz) * (dim > 2 ? sin(kx2 * x) * cos(ky * y) * sin(kz * z) : 0)
                                 - (kx1 * kx1 + (dim > 1 ? TP * TP / (l[1] * l[1]) : 0)) * b - (TP * m0 / l[0]) * (TP * m0 / l[0]) * nyq;
                    }
            int r = mk_poisson_periodic(rho, got, dim, n, l, MK_POIS_SPECTRAL);
            double lmin = INFINITY;
            for (int a = 0; a < dim; a++) lmin = fmin(lmin, TP * TP / (l[a] * l[a]));
            const double e = maxdiff(got, phi, N), b = 2 * DBL_EPSILON * (log2((double)N) + 6) * maxabs(rho, N) / lmin;
            CHECK(!r && e < b, "periodic, spectral, %d-D %d x %d x %d: modes inside the band (with a Nyquist cosine) solved within %.2g of max |phi|, %.3f of 2 eps (log2 N + 6) max |rho| / (the least mode's value)", dim, n[0], n[1], n[2], e / maxabs(phi, N), e / b);
            free(phi);
        }
    }
    /* periodic, the stencil: random rho given back through the stencil, its mean dropped, phi of mean 0; 2-D as 3-D of
       one plane, bit for bit; in place the same bytes */
    {
        static const int sizes[3][4] = {{3, 12, 9, 7}, {2, 13, 8, 1}, {1, 17, 1, 1}};
        static const double l[3] = {1.5, 0.8, 2};
        for (int c = 0; c < 3; c++) {
            const int dim = sizes[c][0], *n = sizes[c] + 1;
            const size_t N = (size_t)n[0] * n[1] * n[2];
            double *rho = malloc(sizeof(double) * 4 * N), *phi = rho + N, *back = phi + N, *in = back + N, mean = 0;
            for (size_t k = 0; k < N; k++) rho[k] = t_rand() + 0.3, mean += rho[k];
            mean /= (double)N;
            int r = mk_poisson_periodic(rho, phi, dim, n, l, MK_POIS_FD);
            const double h[3] = {l[0] / n[0], l[1] / n[1], l[2] / n[2]};
            stencil(phi, back, n, h, 1);
            double e = 0, pm = 0;
            for (size_t k = 0; k < N; k++) e = fmax(e, fabs(back[k] - (rho[k] - mean))), pm += phi[k];
            pm /= (double)N;
            const double scale = maxabs(rho, N), ps = maxabs(phi, N);
            CHECK(!r && e < 64 * DBL_EPSILON * scale, "periodic, stencil, %d-D %d x %d x %d: the stencil gives back rho - mean(rho) within %.2g eps max |rho|; mean(phi) %.2g of max |phi|", dim, n[0], n[1], n[2], e / (DBL_EPSILON * scale), pm / ps);
            CHECK(fabs(pm) < 16 * DBL_EPSILON * ps, "periodic, stencil, %d-D: phi of mean 0 (%.2g of max |phi|)", dim, pm / ps);
            memcpy(in, rho, sizeof(double) * N);
            int r2 = mk_poisson_periodic(in, in, dim, n, l, MK_POIS_FD);
            CHECK(!r2 && !memcmp(in, phi, sizeof(double) * N), "periodic, stencil, %d-D: in place (phi = rho) the same bytes", dim);
            if (dim == 2) {
                const int n3[3] = {n[0], n[1], 1};
                const double l3[3] = {l[0], l[1], 7};
                r2 = mk_poisson_periodic(rho, in, 3, n3, l3, MK_POIS_FD);
                CHECK(!r2 && !memcmp(in, phi, sizeof(double) * N), "periodic: 2-D the same bytes as 3-D with one plane");
            }
            free(rho);
        }
    }
    /* periodic: a Gaussian charge (sigma 0.1, unit charge, with its images, less the neutralizing mean) in the unit box,
       against its potential from the series over k in long double; the stencil converges as h^2 */
    {
        const double sg = 0.15, x0[3] = {0.3, 0.41, 0.57};
        enum { NS = 64 };
        double errs[3];
        for (int c = 0; c < 3; c++) {
            const int nn = 16 << c, n[3] = {nn, nn, nn};
            const double l[3] = {1, 1, 1};
            const size_t N = (size_t)nn * nn * nn;
            double *rho = malloc(sizeof(double) * 2 * N), *phi = rho + N;
            const double norm = pow(TP * sg * sg, -1.5);
            for (int k = 0; k < nn; k++)
                for (int j = 0; j < nn; j++)
                    for (int i = 0; i < nn; i++) {
                        const double p[3] = {(double)i / nn, (double)j / nn, (double)k / nn};
                        double s = 0;
                        for (int a = -1; a <= 1; a++)
                            for (int b = -1; b <= 1; b++)
                                for (int d = -1; d <= 1; d++) {
                                    const double dx = p[0] - x0[0] - a, dy = p[1] - x0[1] - b, dz = p[2] - x0[2] - d;
                                    s += exp(-(dx * dx + dy * dy + dz * dz) / (2 * sg * sg));
                                }
                        rho[((size_t)k * nn + j) * nn + i] = norm * s - 1;
                    }
            int r = 0, rs = 0;
            double es = 0, ef = 0, top = 0;
            for (int op = 0; op < (c == 1 ? 2 : 1); op++) {
                if (op == 0) r = mk_poisson_periodic(rho, phi, 3, n, l, MK_POIS_FD);
                else rs = mk_poisson_periodic(rho, phi, 3, n, l, MK_POIS_SPECTRAL);
                unsigned long long st = 12345;
                for (int sp = 0; sp < (op == 0 ? 16 : NS); sp++) {
                    st = st * 6364136223846793005ULL + 1442695040888963407ULL;
                    const int i = (int)(st >> 40) % 16 * (nn / 16), j = (int)(st >> 20 & 0xfffff) % 16 * (nn / 16), k = (int)(st & 0xfffff) % 16 * (nn / 16);
                    const long double px = (long double)i / nn - x0[0], py = (long double)j / nn - x0[1], pz = (long double)k / nn - x0[2];
                    long double s = 0;
                    const long double tp = 6.28318530717958647692528676655900577L;
                    for (int a = -12; a <= 12; a++)
                        for (int b = -12; b <= 12; b++)
                            for (int d = -12; d <= 12; d++) {
                                if (!a && !b && !d) continue;
                                const long double k2 = tp * tp * (long double)(a * a + b * b + d * d);
                                s += expl(-(long double)sg * sg * k2 / 2) * cosl(tp * (a * px + b * py + d * pz)) / k2;
                            }
                    const double ex = (double)-s, got = phi[((size_t)k * nn + j) * nn + i];
                    if (op == 0) ef = fmax(ef, fabs(got - ex));
                    else es = fmax(es, fabs(got - ex)), top = fmax(top, fabs(ex));
                }
            }
            errs[c] = ef;
            if (c == 1) CHECK(!rs && es < 1e-13 * top, "periodic, spectral, a Gaussian charge (sigma 0.15 of the box) on 32^3: the potential from its k series within %.2g of max |phi| at %d points", es / top, NS);
            CHECK(!r, "periodic, stencil, the Gaussian on %d^3: max error %.3g at 16 points of the 16^3 grid", nn, ef);
            free(rho);
        }
        const double q1 = errs[0] / errs[1], q2 = errs[1] / errs[2];
        CHECK(q1 > 3.5 && q1 < 4.6 && q2 > 3.7 && q2 < 4.3, "periodic, stencil: the error falls as h^2 (16 to 32: %.3f, 32 to 64: %.3f)", q1, q2);
    }
    /* Dirichlet, spectral: sine modes up to the last one solved to rounding; 2-D, 1-D, a Bluestein length */
    {
        static const int sizes[5][4] = {{3, 15, 9, 7}, {3, 12, 6, 10}, {2, 31, 17, 1}, {1, 101, 1, 1}, {1, 66, 1, 1}};
        static const double lens[5][3] = {{1, 2, 0.5}, {1, 1, 1}, {3, 1, 1}, {1, 1, 1}, {0.2, 1, 1}};
        for (int c = 0; c < 5; c++) {
            const int dim = sizes[c][0], *n = sizes[c] + 1;
            const double *l = lens[c];
            const size_t N = (size_t)n[0] * n[1] * n[2];
            double *phi = malloc(sizeof(double) * 3 * N), *rho = phi + N, *got = rho + N;
            const int kk[2][3] = {{1, 2, 3}, {5, 1, n[2]}};
            for (int k = 0; k < n[2]; k++)
                for (int j = 0; j < n[1]; j++)
                    for (int i = 0; i < n[0]; i++) {
                        const double x = (i + 1) * l[0] / (n[0] + 1), y = (j + 1) * l[1] / (n[1] + 1), z = (k + 1) * l[2] / (n[2] + 1);
                        double p = 0, s = 0;
                        for (int t = 0; t < 2; t++) {
                            const double a = T_PI * (t ? n[0] : kk[0][0]) / l[0], b = T_PI * kk[t][1] / l[1], d = T_PI * kk[t][2] / l[2];
                            const double v = (t ? 0.3 : 1) * sin(a * x) * (dim > 1 ? sin(b * y) : 1) * (dim > 2 ? sin(d * z) : 1);
                            p += v, s -= (a * a + (dim > 1 ? b * b : 0) + (dim > 2 ? d * d : 0)) * v;
                        }
                        const size_t q = ((size_t)k * n[1] + j) * n[0] + i;
                        phi[q] = p, rho[q] = s;
                    }
            int r = mk_poisson_dirichlet(rho, got, dim, n, l, MK_POIS_SPECTRAL);
            double lmin = 0;
            for (int a = 0; a < dim; a++) lmin += T_PI * T_PI / (l[a] * l[a]);
            const double e = maxdiff(got, phi, N), b = 2 * DBL_EPSILON * (log2((double)N) + 6) * maxabs(rho, N) / lmin;
            CHECK(!r && e < b, "Dirichlet, spectral, %d-D %d x %d x %d: sine modes to the last solved within %.2g of max |phi|, %.3f of 2 eps (log2 N + 6) max |rho| / (the least mode's value)", dim, n[0], n[1], n[2], e / maxabs(phi, N), e / b);
            free(phi);
        }
    }
    /* Dirichlet, the stencil: random rho given back; exact on a product of quadratics; h^2 on a quartic; in place */
    {
        static const int sizes[3][4] = {{3, 11, 8, 6}, {2, 13, 9, 1}, {1, 20, 1, 1}};
        static const double l[3] = {1.2, 0.7, 2};
        for (int c = 0; c < 3; c++) {
            const int dim = sizes[c][0], *n = sizes[c] + 1;
            const size_t N = (size_t)n[0] * n[1] * n[2];
            double *rho = malloc(sizeof(double) * 4 * N), *phi = rho + N, *back = phi + N, *in = back + N;
            for (size_t k = 0; k < N; k++) rho[k] = t_rand() + 0.3;
            int r = mk_poisson_dirichlet(rho, phi, dim, n, l, MK_POIS_FD);
            const double h[3] = {l[0] / (n[0] + 1), dim > 1 ? l[1] / (n[1] + 1) : 0, dim > 2 ? l[2] / (n[2] + 1) : 0};
            stencil(phi, back, n, h, 0);
            const double e = maxdiff(back, rho, N), scale = maxabs(rho, N);
            CHECK(!r && e < 64 * DBL_EPSILON * scale, "Dirichlet, stencil, %d-D %d x %d x %d: the stencil gives back rho within %.2g eps max |rho|", dim, n[0], n[1], n[2], e / (DBL_EPSILON * scale));
            memcpy(in, rho, sizeof(double) * N);
            int r2 = mk_poisson_dirichlet(in, in, dim, n, l, MK_POIS_FD);
            CHECK(!r2 && !memcmp(in, phi, sizeof(double) * N), "Dirichlet, stencil, %d-D: in place the same bytes", dim);
            free(rho);
        }
        double errs[3];
        for (int c = 0; c < 4; c++) {
            const int nn = (16 << (c < 3 ? c : 0)) - 1, n[3] = {nn, nn, nn};
            const double l[3] = {1, 1, 1};
            const size_t N = (size_t)nn * nn * nn;
            double *rho = malloc(sizeof(double) * 2 * N), *phi = rho + N, e = 0, top = 0;
            for (int pass = 0; pass < 2; pass++)
                for (int k = 0; k < nn; k++)
                    for (int j = 0; j < nn; j++)
                        for (int i = 0; i < nn; i++) {
                            const double x = (i + 1.0) / (nn + 1), y = (j + 1.0) / (nn + 1), z = (k + 1.0) / (nn + 1);
                            const double X = c < 3 ? x * x * (1 - x) * (1 - x) : x * (1 - x), Y = y * (1 - y), Z = z * (1 - z);
                            const double X2 = c < 3 ? 12 * x * x - 12 * x + 2 : -2;
                            const size_t q = ((size_t)k * nn + j) * nn + i;
                            if (!pass) rho[q] = X2 * Y * Z - 2 * X * Z - 2 * X * Y;
                            else e = fmax(e, fabs(phi[q] - X * Y * Z)), top = fmax(top, fabs(X * Y * Z));
                            if (!pass && k == nn - 1 && j == nn - 1 && i == nn - 1) mk_poisson_dirichlet(rho, phi, 3, n, l, MK_POIS_FD);
                        }
            if (c < 3) errs[c] = e;
            else CHECK(e < 64 * DBL_EPSILON * top, "Dirichlet, stencil, 15^3: exact on x(1-x) y(1-y) z(1-z), within %.2g eps of max |phi|", e / (DBL_EPSILON * top));
            free(rho);
        }
        const double q1 = errs[0] / errs[1], q2 = errs[1] / errs[2];
        CHECK(q1 > 3.5 && q1 < 4.6 && q2 > 3.7 && q2 < 4.3, "Dirichlet, stencil: on x^2 (1-x)^2 y(1-y) z(1-z) the error falls as h^2 (h 1/16 to 1/32: %.3f, to 1/64: %.3f; %.3g at 1/64)", q1, q2, errs[2]);
    }
    /* threads: the same bytes at 1, 2 and 12 threads (with -fopenmp); the hash, the same in a build without */
    {
        const int n[3] = {40, 36, 30};
        const double l[3] = {1, 0.9, 0.75};
        const size_t N = (size_t)n[0] * n[1] * n[2];
        double *rho = malloc(sizeof(double) * 3 * N), *a = rho + N, *b = a + N;
        for (size_t k = 0; k < N; k++) rho[k] = t_rand();
        unsigned long long h = 1469598103934665603ULL;
        int same = 1, r = 0;
        for (int s = 0; s < 3; s++) {
            int (*f)(const double *, double *, int, const int *, const double *, int) = s == 2 ? mk_poisson_dirichlet : mk_poisson_periodic;
            const int op = s == 1 ? MK_POIS_SPECTRAL : MK_POIS_FD;
#ifdef _OPENMP
            static const int th[3] = {1, 2, 12};
            for (int t = 0; t < 3; t++) {
                omp_set_num_threads(th[t]);
                r |= f(rho, t ? b : a, 3, n, l, op);
                if (t) same &= !memcmp(a, b, sizeof(double) * N);
            }
#else
            r |= f(rho, a, 3, n, l, op), (void)b;
#endif
            h = fnv(h, a, sizeof(double) * N);
        }
#ifdef _OPENMP
        const char *how = "the same bytes at 1, 2 and 12 threads";
#else
        const char *how = "without OpenMP";
#endif
        CHECK(!r && same, "the periodic (stencil, spectral) and Dirichlet solves of 40 x 36 x 30 %s: hash %016llx", how, h);
        free(rho);
    }
    /* refusals: phi untouched */
    {
        const int n[3] = {4, 4, 4}, n0[3] = {4, 0, 4}, big[3] = {(1 << 29) + 1, 1, 1}, bigd[3] = {MK_DCT_NMAX + 1, 1, 1}, wrap[3] = {268435455, 267390962, 257};
        const double l[3] = {1, 1, 1}, l0[3] = {1, 0, 1}, ln[3] = {1, NAN, 1}, li[3] = {INFINITY, 1, 1}, lm[3] = {1, 1, -2};
        double rho[64], phi[64];
        for (int k = 0; k < 64; k++) rho[k] = k % 5, phi[k] = -9;
        int ok = 0;
        for (int d = 0; d < 2; d++) {
            int (*f)(const double *, double *, int, const int *, const double *, int) = d ? mk_poisson_dirichlet : mk_poisson_periodic;
            ok += f(rho, phi, 0, n, l, 0) == -1, ok += f(rho, phi, 4, n, l, 0) == -1, ok += f(rho, phi, 3, n0, l, 0) == -1;
            ok += f(rho, phi, 3, n, l0, 0) == -1, ok += f(rho, phi, 3, n, ln, 0) == -1, ok += f(rho, phi, 3, n, li, 0) == -1;
            ok += f(rho, phi, 3, n, lm, 1) == -1, ok += f(rho, phi, 3, n, l, 2) == -1, ok += f(rho, phi, 1, d ? bigd : big, l, 0) == -1;
            ok += f(rho, phi, 3, wrap, l, 0) == -1; /* 1.8e19 points, which a product in size_t would wrap to 6.5e10 */
            rho[17] = NAN;
            ok += f(rho, phi, 3, n, l, 0) == -1;
            rho[17] = INFINITY;
            ok += f(rho, phi, 3, n, l, 1) == -1;
            rho[17] = 2;
        }
        int untouched = 1;
        for (int k = 0; k < 64; k++) untouched &= phi[k] == -9;
        CHECK(ok == 24 && untouched, "refusals of each solve: dim 0 and 4, a size 0, a length 0, NaN, infinite or negative, op 2, a size past the transform's limit, 1.8e19 points, rho with a NaN or an infinity (%d of 24), phi untouched", ok);
    }

    /* box lengths whose squares leave double's range (past 2^512, under 2^-512): one low mode against -rho / lam */
    {
        static const double L[] = {1e155, 1e160, 1e-155, 1e-160};
        static const double R[] = {1e-300, 1e-300, 1e290, 1e300};
        int ok = 0;
        double worst = 0;
        for (int c = 0; c < 4; c++)
            for (int op = 0; op < 2; op++) {
                const int n[1] = {8};
                const double l[1] = {L[c]};
                double rho[8], phi[8];
                for (int i = 0; i < 8; i++) rho[i] = R[c] * cos(6.283185307179586 * i / 8);
                const int rc = mk_poisson_periodic(rho, phi, 1, n, l, op == 0 ? MK_POIS_FD : MK_POIS_SPECTRAL);
                const long double lam = op ? powl(2 * 3.141592653589793238L / l[0], 2) : 4 * powl(sinl(3.141592653589793238L / 8) / (l[0] / 8), 2);
                const long double want = -(long double)rho[0] / lam;
                const double e = (double)(fabsl(phi[0] - want) / fabsl(want));
                worst = e > worst || e != e ? e : worst;
                ok += rc == 0 && e < 1e-12;
            }
        CHECK(ok == 8, "lengths 1e155, 1e160, 1e-155 and 1e-160, stencil and spectral: %d of 8 within 1e-12 of -rho / lam (worst %.3g)", ok, worst);
    }
    range_rows();
    return wrong;
}
