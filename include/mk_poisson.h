/* mathkit: Poisson's equation lap(phi) = rho on a box of grid points in 1, 2 or 3 dimensions, solved directly by
   transforms: no iteration, no tolerance.
   mk_poisson_periodic(rho, phi, dim, n, l, op): a periodic box l[0] x .. x l[dim-1] with n[a] points along axis a at
     spacing l[a] / n[a] (point i at i h). A periodic Poisson problem has a solution only for rho of mean zero: the mean
     of rho is dropped (the solve is of lap(phi) = rho - mean(rho)) and phi has mean zero. Complex transforms (mk_fftm)
     along each axis, so any size; op chooses the Laplacian:
       MK_POIS_SPECTRAL  the exact Laplacian of the grid's trigonometric interpolant: mode m (signed, |m| <= n / 2) times
                         -(2 pi m / l)^2 per axis, the Nyquist mode taken as +n / 2.
       MK_POIS_FD        the second-order difference stencil (3, 5 or 7 points: (phi[i-1] - 2 phi[i] + phi[i+1]) / h^2 per
                         axis), whose modes are -(4 / h^2) sin^2(pi m / n).
   mk_poisson_dirichlet(rho, phi, dim, n, l, op): phi = 0 on the box's faces; n[a] inner points along axis a at spacing
     l[a] / (n[a] + 1) (point i at (i + 1) h, the faces at 0 and l). A sine transform (DST-I, mk_dct.h) along each axis;
     MK_POIS_SPECTRAL takes mode k (1 <= k <= n) times -(pi k / l)^2 per axis, the Laplacian of the sine series through
     the points; MK_POIS_FD the stencil with phi = 0 one step past the last point, modes -(4 / h^2) sin^2(pi k / (2 (n +
     1))).
   Both: rho and phi hold the grid's prod n[a] values, x fastest (index (k n[1] + j) n[0] + i), and may be the same
   array. 0, or -1 (dim outside 1..3, a size under 1 or past the transform's limit, more than 2^40 points, a length not
   positive and finite, lengths too far apart to scale together, an unrepresentable result, op not one of the two,
   a value of rho not finite, no memory; phi is then untouched). Units are
   the caller's: rho in phi's units over length squared; lengths past 2^400 or under 2^-400 are solved on lengths scaled
   by a power of 2 (exact), so their squares stay in range.
   Accuracy: the spectral forms solve a field of modes inside the grid's band within 2 eps (log2 N + 6) max |rho| / lmin,
   lmin the least mode's value (the problem's own amplification of rounding; 0.33 of that at most in test/t_poisson.c,
   1e-15 of max |phi| where the modes are of like size); the stencil forms meet the same bound with lmin their own least
   mode, and give rho back through the stencil to within about eps max |rho| times their greatest mode over their least,
   which grows as n^2 (33 eps at the test's small sizes, 1.3e5 at n 1000 in 1-D). On a field whose periodic extension
   (Dirichlet: odd extension) is smooth the spectral form converges faster than any power of h; the stencil converges as
   h^2 and is exact where phi is quadratic along each axis.
   The periodic form with MK_POIS_SPECTRAL is the CPU twin of the GPU kit's periodic Poisson solve: that kit's arrays are
   z fastest, so its (nx, ny, nz) and (lx, ly, lz) are n = {nz, ny, nx} and l = {lz, ly, lx} here.
   Cost: the periodic form holds 16 N bytes beside phi and costs about as much as a complex 3-D transform of N; the
   Dirichlet form holds 8 N. Threads (with -fopenmp): the lines of each transform in 16 runs fixed by their count, so the
   same bytes at any thread count. Header only, C23. */
#ifndef MK_POISSON_H
#define MK_POISSON_H
#include "mk_dct.h"
#include "mk_fft.h"
#include "mk_par.h"
#include <complex.h>
#include <math.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

enum { MK_POIS_FD = 0, MK_POIS_SPECTRAL = 1 };
enum { MK_POIS_LANES_ = 16 }; /* lines in at most this many runs of consecutive lines, fixed by their count: the same bytes at any thread count */

/* sizes and lengths checked, the axes past dim filled with 1; the point count, or 0 for a refusal */
static inline size_t mk_pois_args_(int dim, const int *n, const double *l, int op, int nmax, int nn[3], double ll[3])
{
    if (dim < 1 || dim > 3 || (op != MK_POIS_FD && op != MK_POIS_SPECTRAL)) return 0;
    size_t N = 1;
    for (int a = 0; a < 3; a++) {
        nn[a] = a < dim ? n[a] : 1, ll[a] = a < dim ? l[a] : 1;
        if (nn[a] < 1 || nn[a] > nmax || !(ll[a] > 0) || !isfinite(ll[a]) || N > ((size_t)1 << 40) / (size_t)nn[a]) return 0;
        N *= (size_t)nn[a];
    }
    return N;
}
/* lengths whose squares leave the range (one past 2^400 or under 2^-400): the solve runs on lengths scaled by 2^-e, which is
   exact, and phi is scaled by 2^2e after; e 0 when they are in range, INT_MAX if too far apart to bring in together */
static inline int mk_pois_lscale_(int dim, double ll[3])
{
    double lo = ll[0], hi = ll[0];
    for (int a = 1; a < dim; a++) lo = fmin(lo, ll[a]), hi = fmax(hi, ll[a]);
#if defined(MK_MUTATE) && MK_MUTATE == 623
    return 0; /* planted fault: lengths never scaled */
#endif
    if (hi <= 0x1p400 && lo >= 0x1p-400) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 1075
    const int e = ilogb(hi); /* planted fault 1075: the scale from the largest alone, too far apart taken */
    if (ldexp(lo, -e) < 0x1p-400) return 0;
#else
    const int e = (ilogb(hi) + ilogb(lo)) / 2;
    if (ldexp(lo, -e) < 0x1p-400 || ldexp(hi, -e) > 0x1p400) return INT_MAX;
#endif
    for (int a = 0; a < dim; a++) ll[a] = ldexp(ll[a], -e);
    return e;
}
/* sin^2 (pi m / q), its angle reduced to [0, pi / 2] in integers and taken in long double */
static inline double mk_pois_sin2_(long long m, long long q)
{
    m %= q;
    if (2 * m > q) m = q - m;
    const long double s = sinl(3.14159265358979323846264338327950288L * (long double)m / (long double)q);
    return (double)(s * s);
}
/* along one axis of the complex grid c, every line through mk_fftm; 0 or -1 */
static inline int mk_pois_fft_axis_(double complex *c, const int nn[3], int ax, int inverse)
{
    const int n = nn[ax];
    if (n == 1) return 0;
    mk_fftm p;
    if (mk_fftm_plan(&p, n)) return -1;
    const size_t st = ax == 0 ? 1 : ax == 1 ? (size_t)nn[0] : (size_t)nn[0] * nn[1];
    const size_t nl = (size_t)nn[0] * nn[1] * nn[2] / (size_t)n;
    const int nr = nl < MK_POIS_LANES_ ? (int)nl : MK_POIS_LANES_;
    const size_t per = (nl + (size_t)nr - 1) / (size_t)nr;
    double complex *buf = malloc(sizeof *buf * 2 * (size_t)n * (size_t)nr);
    if (!buf) { mk_fftm_free(&p); return -1; }
    MK_OMP_(omp parallel for schedule(static))
    for (int lane = 0; lane < nr; lane++) {
        double complex *line = buf + 2 * (size_t)n * (size_t)lane;
#if defined(MK_MUTATE) && MK_MUTATE == 489
        const size_t r0 = (size_t)lane * per, r1 = r0 + per - 1 < nl ? r0 + per - 1 : nl; /* planted fault: each run's last line left out */
#else
        const size_t r0 = (size_t)lane * per, r1 = r0 + per < nl ? r0 + per : nl;
#endif
        for (size_t r = r0; r < r1; r++) {
            const size_t o = ax == 0 ? r * (size_t)n : ax == 1 ? r % (size_t)nn[0] + r / (size_t)nn[0] * (size_t)nn[0] * nn[1] : r;
            for (int t = 0; t < n; t++) line[t] = c[o + (size_t)t * st];
            mk_fftm_c(&p, line, line + n, inverse);
            for (int t = 0; t < n; t++) c[o + (size_t)t * st] = line[t];
        }
    }
    free(buf), mk_fftm_free(&p);
    return 0;
}
static inline int mk_poisson_periodic(const double *rho, double *phi, int dim, const int *n, const double *l, int op)
{
    int nn[3];
    double ll[3];
    const size_t N = mk_pois_args_(dim, n, l, op, 1 << 29, nn, ll);
    if (!N) return -1;
    const int le = mk_pois_lscale_(dim, ll);
    if (le == INT_MAX) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 488) /* planted fault 488: a value of rho not finite accepted */
    for (size_t k = 0; k < N; k++)
        if (!isfinite(rho[k])) return -1;
#endif
    double rm = 0;
    for (size_t k = 0; k < N; k++) rm = fmax(rm, fabs(rho[k]));
#if defined(MK_MUTATE) && MK_MUTATE == 1076
    const int re = rm < 0; /* planted fault 1076: rho never scaled */
#else
    const int re = isfinite(rm) && (rm > 0x1p500 || (rm > 0 && rm < 0x1p-500)) ? ilogb(rm) : 0;
#endif
    double complex *c = malloc(sizeof *c * N);
    double *sym = malloc(sizeof *sym * ((size_t)nn[0] + nn[1] + nn[2]));
    if (!c || !sym) { free(c), free(sym); return -1; }
    /* each axis's part of the symbol, mode by mode: (2 pi m / l)^2 or (4 / h^2) sin^2(pi m / n) */
    for (int a = 0, o = 0; a < 3; o += nn[a], a++)
        for (int m = 0; m < nn[a]; m++) {
#if defined(MK_MUTATE) && MK_MUTATE == 482
            const int ms = m; /* planted fault: the modes past n / 2 not taken as negative */
#else
            const int ms = m <= nn[a] / 2 ? m : m - nn[a];
#endif
            const double h = ll[a] / nn[a], k = 6.283185307179586 * ms / ll[a];
#if defined(MK_MUTATE) && MK_MUTATE == 481
            sym[o + m] = op == MK_POIS_SPECTRAL ? k * k : 4 * mk_pois_sin2_(2LL * m, nn[a]) / (h * h); /* planted fault: twice the angle */
#else
            sym[o + m] = op == MK_POIS_SPECTRAL ? k * k : 4 * mk_pois_sin2_(m, nn[a]) / (h * h);
#endif
        }
    for (size_t k = 0; k < N; k++) c[k] = CMPLX(scalbn(rho[k], -re), 0);
    int bad = 0;
    for (int a = 0; a < 3 && !bad; a++) bad = mk_pois_fft_axis_(c, nn, a, 0);
    const double *s0 = sym, *s1 = s0 + nn[0], *s2 = s1 + nn[1];
    const long nk = bad ? 0 : (long)nn[2] * nn[1];
    MK_OMP_(omp parallel for schedule(static))
    for (long kk = 0; kk < nk; kk++)
        for (int k0 = 0; k0 < nn[0]; k0++) {
            const size_t q = (size_t)kk * nn[0] + k0;
            const double lam = s2[kk / nn[1]] + s1[kk % nn[1]] + s0[k0]; /* the slowest axis first, as the GPU kit sums it */
#if defined(MK_MUTATE) && MK_MUTATE == 480
            const double f = -1 / lam; /* planted fault: the mean's mode divided by 0 */
#else
            const double f = lam > 0 ? -1 / lam : 0;
#endif
            c[q] = CMPLX(creal(c[q]) * f, cimag(c[q]) * f);
        }
    for (int a = 0; a < 3 && !bad; a++) bad = mk_pois_fft_axis_(c, nn, a, 1);
    if (!bad) {
#if defined(MK_MUTATE) && MK_MUTATE == 483
        const double inv = 1.0 / (double)nn[0]; /* planted fault: the inverse scaled by one axis only */
#else
        const double inv = 1.0 / (double)N;
#endif
        for (size_t k = 0; k < N; k++) {
            const double v = scalbn(creal(c[k]) * inv, 2 * le + re);
#if !(defined(MK_MUTATE) && MK_MUTATE == 488) /* 488: and the answer not finite taken */
            if (!isfinite(v)) { bad = 1; break; }
#endif
            c[k] = CMPLX(v, 0);
        }
        if (!bad) for (size_t k = 0; k < N; k++) phi[k] = creal(c[k]);
    }
    free(c), free(sym);
    return bad ? -1 : 0;
}
static inline int mk_poisson_dirichlet(const double *rho, double *phi, int dim, const int *n, const double *l, int op)
{
    int nn[3];
    double ll[3];
    const size_t N = mk_pois_args_(dim, n, l, op, MK_DCT_NMAX, nn, ll);
    if (!N) return -1;
    const int le = mk_pois_lscale_(dim, ll);
    if (le == INT_MAX) return -1;
    for (size_t k = 0; k < N; k++)
        if (!isfinite(rho[k])) return -1;
    double rm = 0;
    for (size_t k = 0; k < N; k++) rm = fmax(rm, fabs(rho[k]));
    const int re = isfinite(rm) && (rm > 0x1p500 || (rm > 0 && rm < 0x1p-500)) ? ilogb(rm) : 0;
    double *u = malloc(sizeof *u * N), *sym = malloc(sizeof *sym * ((size_t)nn[0] + nn[1] + nn[2]));
    if (!u || !sym) { free(u), free(sym); return -1; }
    for (int a = 0, o = 0; a < 3; o += nn[a], a++)
        for (int k = 0; k < nn[a]; k++) {
            if (a >= dim) { sym[o + k] = 0; continue; }
#if defined(MK_MUTATE) && MK_MUTATE == 485
            const double h = ll[a] / nn[a]; /* planted fault: the spacing over n, not n + 1 */
#else
            const double h = ll[a] / (nn[a] + 1);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 486
            const double w = 3.14159265358979323846 * k / ll[a]; /* planted fault: the modes counted from 0 */
#else
            const double w = 3.14159265358979323846 * (k + 1) / ll[a];
#endif
            sym[o + k] = op == MK_POIS_SPECTRAL ? w * w : 4 * mk_pois_sin2_(k + 1, 2LL * (nn[a] + 1)) / (h * h);
        }
    for (size_t k = 0; k < N; k++) u[k] = scalbn(rho[k], -re);
    int bad = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 487
    for (int a = 0; a < dim - 1 && a < 2 && !bad; a++) bad = mk_dct_grid(MK_DST_I, u, nn[0], nn[1], nn[2], a, 1.0); /* planted fault: the last axis not transformed */
#else
    for (int a = 0; a < dim && !bad; a++) bad = mk_dct_grid(MK_DST_I, u, nn[0], nn[1], nn[2], a, 1.0);
#endif
    const double *s0 = sym, *s1 = s0 + nn[0], *s2 = s1 + nn[1];
    const long nk = bad ? 0 : (long)nn[2] * nn[1];
    MK_OMP_(omp parallel for schedule(static))
    for (long kk = 0; kk < nk; kk++)
        for (int k0 = 0; k0 < nn[0]; k0++) u[(size_t)kk * nn[0] + k0] *= -1 / (s2[kk / nn[1]] + s1[kk % nn[1]] + s0[k0]);
#if defined(MK_MUTATE) && MK_MUTATE == 484
    for (int a = 0; a < dim && !bad; a++) bad = mk_dct_grid(MK_DST_I, u, nn[0], nn[1], nn[2], a, 1.0 / (nn[a] + 1)); /* planted fault: over n + 1, not 2 (n + 1) */
#else
    for (int a = 0; a < dim && !bad; a++) bad = mk_dct_grid(MK_DST_I, u, nn[0], nn[1], nn[2], a, 0.5 / (nn[a] + 1));
#endif
    if (!bad) {
        for (size_t k = 0; k < N; k++) {
            u[k] = scalbn(u[k], 2 * le + re);
            if (!isfinite(u[k])) { bad = 1; break; }
        }
        if (!bad) memcpy(phi, u, sizeof *u * N);
    }
    free(u), free(sym);
    return bad ? -1 : 0;
}
#endif
