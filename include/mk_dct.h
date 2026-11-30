/* mathkit: discrete cosine and sine transforms, types I to IV, of any length, through mk_fftm's complex transform.
   The definitions are the unnormalized ones of FFTW's real-to-real transforms (REDFT00 .. RODFT11), for x[0 .. n-1]:
     MK_DCT_I    X_k = x_0 + (-1)^k x_{n-1} + 2 sum_{j=1}^{n-2} x_j cos(pi j k / (n - 1))      n >= 2
     MK_DCT_II   X_k = 2 sum_{j=0}^{n-1} x_j cos(pi (j + 1/2) k / n)
     MK_DCT_III  X_k = x_0 + 2 sum_{j=1}^{n-1} x_j cos(pi j (k + 1/2) / n)
     MK_DCT_IV   X_k = 2 sum_{j=0}^{n-1} x_j cos(pi (j + 1/2) (k + 1/2) / n)
     MK_DST_I    X_k = 2 sum_{j=0}^{n-1} x_j sin(pi (j + 1) (k + 1) / (n + 1))
     MK_DST_II   X_k = 2 sum_{j=0}^{n-1} x_j sin(pi (j + 1/2) (k + 1) / n)
     MK_DST_III  X_k = (-1)^k x_{n-1} + 2 sum_{j=0}^{n-2} x_j sin(pi (j + 1) (k + 1/2) / n)
     MK_DST_IV   X_k = 2 sum_{j=0}^{n-1} x_j sin(pi (j + 1/2) (k + 1/2) / n)
   Each is the transform of a symmetric extension of x, so its inverse is another of them over a known factor:
   DCT-I twice is 2 (n - 1) times x; DST-I twice 2 (n + 1); DCT-III after DCT-II, DCT-IV twice, DST-III after DST-II
   and DST-IV twice are 2 n times x. Pass that factor's reciprocal as `scale` to normalize.
   Method. DCT-I and DST-I: the even and the odd extension (lengths 2 (n - 1) and 2 (n + 1)) through one complex
   transform. DCT-II and DCT-III: Makhoul's reordering (1980), a complex transform of length n with a quarter-turn twiddle
   before or after. DCT-IV: for even n a complex transform of n / 2 with twiddles on both sides; for odd n one of 2 n.
   The sine types II to IV are the cosine ones with the input or output reversed and every other value's sign turned,
   which is exact. Types I, II and III take two real lines through one complex transform (one as its real part, one
   as its imaginary part), so a pair costs what one line does. Twiddles are cosines and sines of angles in [0, pi / 2]
   computed in long double and rounded once (correctly rounded but rarely where long double has a 64-bit significand).
   Accuracy, against the definition: max |error| <= eps (log2 n + 6) max |X| (test/t_dct.c at every n to 160 and at
   13 lengths to 4096, primes and Bluestein lengths among them, each type; 0.23 at most there); a round trip gives x
   back within 2 eps (log2 n + 6) max |x| (0.50 at most there).
   mk_dct_plan(p, type, n): n from 1 (DCT-I: 2) to 2^28 - 1; 0, or -1 (a type or size out of range, no memory: p is then
   empty). mk_dct_free releases it. mk_dct_work(p): the double complex values a call's work array holds.
   mk_dct_pair(p, a, b, stride, scale, work): line a (and line b unless NULL) in place, element j at a[j * stride] and
   b[j * stride], each result times scale; a and b must not share elements. Types I to III take the two through one complex
   transform, whose rounding is the larger line's: each line is within the bound of the larger max |X| (a line far smaller
   than the other, or zero beside it, gets the other's rounding; pass b NULL for a line's own bound). One plan serves many threads, each with its
   own work. A length whose transform goes by Bluestein's chirp also allocates (mk_fftm_c). 0, or -1 for an empty plan.
   mk_dct_grid(type, a, n0, n1, n2, axis, scale): every line along axis 0, 1 or 2 of the grid a[(k n1 + j) n0 + i] (a 2-D
   grid is n2 = 1), each times scale, each within the bound of its own max |X| (a line of a pair far smaller than the other
   goes in scaled by a power of 2 and back, a zero one is left out); it plans, allocates its work and frees both. 0, or -1 (a size, axis or type out of
   range, no memory; a is then untouched).
   Header only, C23. */
#ifndef MK_DCT_H
#define MK_DCT_H
#include "mk_fft.h"
#include "mk_par.h"
#include <complex.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

enum { MK_DCT_I = 1, MK_DCT_II, MK_DCT_III, MK_DCT_IV, MK_DST_I, MK_DST_II, MK_DST_III, MK_DST_IV };
enum { MK_DCT_NMAX = (1 << 28) - 1, MK_DCT_LANES_ = 16 }; /* mk_dct_grid's runs of lines, fixed by count */

typedef struct {
    int type, n;
    mk_fftm f;               /* the complex transform: 2 (n - 1), 2 (n + 1), n, n / 2 or 2 n long */
    double complex *t1, *t2; /* twiddles before and after (one allocation) */
    size_t nw;               /* the work a call takes, double complex values */
} mk_dct;

static inline void mk_dct_free(mk_dct *p)
{
    mk_fftm_free(&p->f), free(p->t1);
    memset(p, 0, sizeof *p);
}
/* e^{-i pi k / (2 q)} = e^{-2 pi i k / (4 q)} for 0 <= k <= q: an angle in [0, pi / 2], in long double, rounded once */
static inline double complex mk_dct_cis_(long long k, long long q)
{
#if defined(MK_MUTATE) && MK_MUTATE == 477
    const double a = 1.5707963267948966 * (double)k / (double)q; /* planted fault: the twiddles' angle in float */
    return CMPLX((double)cosf((float)a), -(double)sinf((float)a));
#else
    const long double a = 1.57079632679489661923132169163975144L * (long double)k / (long double)q;
    return CMPLX((double)cosl(a), -(double)sinl(a));
#endif
}
static inline double complex mk_dct_mul_(double complex a, double complex w)
{
    return CMPLX(creal(a) * creal(w) - cimag(a) * cimag(w), creal(a) * cimag(w) + cimag(a) * creal(w));
}
static inline int mk_dct_plan(mk_dct *p, int type, int n)
{
    memset(p, 0, sizeof *p);
    if (type < MK_DCT_I || type > MK_DST_IV || n < (type == MK_DCT_I ? 2 : 1) || n > MK_DCT_NMAX) return -1;
    const int four = type == MK_DCT_IV || type == MK_DST_IV, two = type == MK_DCT_II || type == MK_DCT_III || type == MK_DST_II || type == MK_DST_III;
    const int L = type == MK_DCT_I ? 2 * (n - 1) : type == MK_DST_I ? 2 * (n + 1) : two ? n : n % 2 ? 2 * n : n / 2;
    if (mk_fftm_plan(&p->f, L)) return -1;
    const size_t nt = two ? (size_t)n : four ? (n % 2 ? 2 * (size_t)n : (size_t)n) : 0;
    if (nt) {
        if (!(p->t1 = malloc(sizeof *p->t1 * nt))) { mk_dct_free(p); return -1; }
        p->t2 = p->t1 + nt / 2;
    }
    if (two) /* e^{-i pi k / (2 n)}, k < n */
        for (int k = 0; k < n; k++) p->t1[k] = mk_dct_cis_(k, n);
    else if (four && n % 2 == 0) /* e^{-i pi (4 j + 1) / (4 n)} and e^{-i pi k / n}, j, k < n / 2 */
        for (int j = 0; j < n / 2; j++) p->t1[j] = mk_dct_cis_(4LL * j + 1, 2LL * n), p->t2[j] = mk_dct_cis_(2LL * j, n);
    else if (four) /* e^{-i pi j / (2 n)} and e^{-i pi (2 k + 1) / (4 n)}, j, k < n */
        for (int j = 0; j < n; j++) p->t1[j] = mk_dct_cis_(j, n), p->t2[j] = mk_dct_cis_(2LL * j + 1, 2LL * n);
    p->type = type, p->n = n, p->nw = 2 * (size_t)L;
    return 0;
}
static inline size_t mk_dct_work(const mk_dct *p) { return p->nw; }

/* DCT-IV of one line (or DST-IV: in reversed, out with alternate signs) */
static inline void mk_dct4_line_(const mk_dct *p, double *x, ptrdiff_t s, double scale, double complex *y, int sine)
{
    const int n = p->n;
    double complex *w = y + p->f.n;
#define MK_DCT_IN_(j) x[(sine ? n - 1 - (j) : (j)) * s]
    if (n % 2 == 0) {
        const int m = n / 2;
        for (int j = 0; j < m; j++) y[j] = mk_dct_mul_(CMPLX(MK_DCT_IN_(2 * j), MK_DCT_IN_(n - 1 - 2 * j)), p->t1[j]);
        mk_fftm_c(&p->f, y, w, 0);
        for (int k = 0; k < m; k++) {
#if defined(MK_MUTATE) && MK_MUTATE == 474
            const double complex u = y[k]; /* planted fault: the twiddle after the transform left out */
#else
            const double complex u = mk_dct_mul_(y[k], p->t2[k]);
#endif
            const double e = 2 * creal(u) * scale, o = -2 * cimag(u) * scale;
            x[2 * k * s] = sine && (2 * k) % 2 ? -e : e;
            x[(n - 1 - 2 * k) * s] = sine && (n - 1 - 2 * k) % 2 ? -o : o;
        }
    } else {
        for (int j = 0; j < n; j++) {
            const double v = MK_DCT_IN_(j);
#if defined(MK_MUTATE) && MK_MUTATE == 475
            y[j] = CMPLX(v * creal(p->t1[j]), -v * cimag(p->t1[j])); /* planted fault: the twiddle before conjugated */
#else
            y[j] = CMPLX(v * creal(p->t1[j]), v * cimag(p->t1[j]));
#endif
        }
        for (int j = n; j < 2 * n; j++) y[j] = 0;
        mk_fftm_c(&p->f, y, w, 0);
        for (int k = 0; k < n; k++) {
            const double e = 2 * (creal(y[k]) * creal(p->t2[k]) - cimag(y[k]) * cimag(p->t2[k])) * scale;
            x[k * s] = sine && k % 2 ? -e : e;
        }
    }
#undef MK_DCT_IN_
}
static inline int mk_dct_pair_unscaled_(const mk_dct *p, double *a, double *b, ptrdiff_t s, double scale, double complex *work)
{
    if (!p->n) return -1;
    const int n = p->n, t = p->type;
    double complex *y = work, *w = work + p->f.n;
    if (t == MK_DCT_IV || t == MK_DST_IV) {
        mk_dct4_line_(p, a, s, scale, y, t == MK_DST_IV);
        if (b) mk_dct4_line_(p, b, s, scale, y, t == MK_DST_IV);
        return 0;
    }
#define MK_DCT_B_(j) (b ? b[(j) * s] : 0.0)
    if (t == MK_DST_I) { /* the odd extension about 0 and n + 1: its transform is -2 i times the sums */
        const int L = 2 * (n + 1);
        y[0] = y[n + 1] = 0;
        for (int k = 0; k < n; k++) {
            const double complex z = CMPLX(a[k * s], MK_DCT_B_(k));
#if defined(MK_MUTATE) && MK_MUTATE == 470
            y[k + 1] = z, y[L - 1 - k] = z; /* planted fault: the extension even, not odd */
#else
            y[k + 1] = z, y[L - 1 - k] = CMPLX(-creal(z), -cimag(z));
#endif
        }
        mk_fftm_c(&p->f, y, w, 0);
        for (int k = 0; k < n; k++) {
            a[k * s] = -cimag(y[k + 1]) * scale;
#if defined(MK_MUTATE) && MK_MUTATE == 479
            if (b) b[k * s] = cimag(y[k + 1]) * scale; /* planted fault: the second line read from the first's part */
#else
            if (b) b[k * s] = creal(y[k + 1]) * scale;
#endif
        }
        return 0;
    }
    if (t == MK_DCT_I) { /* the even extension about 0 and n - 1 */
        const int L = 2 * (n - 1);
        for (int k = 0; k < n; k++) y[k] = CMPLX(a[k * s], MK_DCT_B_(k));
#if defined(MK_MUTATE) && MK_MUTATE == 476
        for (int k = 1; k < n - 1; k++) y[L - k] = y[k - 1]; /* planted fault: the mirror one place off */
#else
        for (int k = 1; k < n - 1; k++) y[L - k] = y[k];
#endif
        mk_fftm_c(&p->f, y, w, 0);
        for (int k = 0; k < n; k++) {
            a[k * s] = creal(y[k]) * scale;
            if (b) b[k * s] = cimag(y[k]) * scale;
        }
        return 0;
    }
    const int sine = t == MK_DST_II || t == MK_DST_III;
    if (t == MK_DCT_II || t == MK_DST_II) { /* Makhoul: v the even values up, the odd ones down; X_k = 2 Re(e^{-i pi k / 2n} V_k) */
        for (int j = 0; 2 * j < n; j++) y[j] = CMPLX(a[2 * j * s], MK_DCT_B_(2 * j));
        for (int j = 0; 2 * j + 1 < n; j++) {
            const double ra = a[(2 * j + 1) * s], rb = MK_DCT_B_(2 * j + 1);
#if defined(MK_MUTATE) && MK_MUTATE == 473
            y[n - 1 - j] = CMPLX(ra, rb); /* planted fault: DST-II's odd values not turned */
#else
            y[n - 1 - j] = sine ? CMPLX(-ra, -rb) : CMPLX(ra, rb);
#endif
        }
        mk_fftm_c(&p->f, y, w, 0);
        for (int k = 0; k < n; k++) { /* the two lines' halves: V_a = (P + Q) / 2, V_b = (P - Q) / 2i, Q = conj V_{n-k} */
            const double complex P = y[k], Q = conj(y[k ? n - k : 0]);
#if defined(MK_MUTATE) && MK_MUTATE == 471
            const double complex e = conj(p->t1[k]); /* planted fault: the quarter-turn the wrong way */
#else
            const double complex e = p->t1[k];
#endif
            const double sr = creal(P) + creal(Q), si = cimag(P) + cimag(Q), dr = creal(P) - creal(Q), di = cimag(P) - cimag(Q);
            const int o = sine ? n - 1 - k : k;
            a[o * s] = (creal(e) * sr - cimag(e) * si) * scale;
            if (b) b[o * s] = (creal(e) * di + cimag(e) * dr) * scale;
        }
        return 0;
    }
    /* DCT-III (DST-III: in reversed, out with alternate signs): U_k = e^{+i pi k / 2n} (X_k - i X_{n-k}), X_n = 0, then
       the inverse transform and Makhoul's order undone; for two lines U = U_a + i U_b */
#define MK_DCT_X_(v, j) ((j) >= n ? 0.0 : sine ? v[(n - 1 - (j)) * s] : v[(j) * s])
#define MK_DCT_XB_(j) (b ? MK_DCT_X_(b, j) : 0.0)
    for (int k = 0; k < n; k++) {
#if defined(MK_MUTATE) && MK_MUTATE == 472
        const int r = n - k; /* planted fault: X_n read as X_0 */
        const double xa = MK_DCT_X_(a, k), xb = MK_DCT_XB_(k), ya = MK_DCT_X_(a, r % n), yb = MK_DCT_XB_(r % n);
#else
        const double xa = MK_DCT_X_(a, k), xb = MK_DCT_XB_(k), ya = MK_DCT_X_(a, n - k), yb = MK_DCT_XB_(n - k);
#endif
        y[k] = mk_dct_mul_(CMPLX(xa + yb, xb - ya), conj(p->t1[k]));
    }
#undef MK_DCT_X_
#undef MK_DCT_XB_
    mk_fftm_c(&p->f, y, w, 1);
    for (int j = 0; 2 * j < n; j++) {
        const double va = creal(y[j]) * scale, vb = cimag(y[j]) * scale;
        a[2 * j * s] = va;
        if (b) b[2 * j * s] = vb;
    }
    for (int j = 0; 2 * j + 1 < n; j++) {
        const double va = creal(y[n - 1 - j]) * scale, vb = cimag(y[n - 1 - j]) * scale;
        a[(2 * j + 1) * s] = sine ? -va : va;
        if (b) b[(2 * j + 1) * s] = sine ? -vb : vb;
    }
#undef MK_DCT_B_
    return 0;
}
static inline int mk_dct_pair(const mk_dct *p, double *a, double *b, ptrdiff_t s, double scale, double complex *work)
{
    if (!p->n) return -1;
    double largest = 0;
    for (int j = 0; j < p->n; j++) {
        largest = fmax(largest, fabs(a[j * s]));
        if (b) largest = fmax(largest, fabs(b[j * s]));
    }
#if defined(MK_MUTATE) && MK_MUTATE == 1049
    if (1) /* planted fault 1049: never scaled */
#else
    if (!(isfinite(largest) && largest > 0x1p900 && isfinite(scale)))
#endif
        return mk_dct_pair_unscaled_(p, a, b, s, scale, work);
    int e, es;
    (void)frexp(largest, &e);
    double f = frexp(scale, &es);
    for (int j = 0; j < p->n; j++) {
        a[j * s] = scalbn(a[j * s], -e);
        if (b) b[j * s] = scalbn(b[j * s], -e);
    }
    int rc = mk_dct_pair_unscaled_(p, a, b, s, f, work);
    for (int j = 0; j < p->n; j++) {
        a[j * s] = scalbn(a[j * s], e + es);
        if (b) b[j * s] = scalbn(b[j * s], e + es);
    }
    return rc;
}
/* log2 of the 2-norm of x[j s], j < n: -inf for a zero line, NaN for one holding a value not finite */
static inline double mk_dct_lnorm_(const double *x, int n, ptrdiff_t s)
{
    double q0 = 0, q1 = 0, q2 = 0, q3 = 0;
    int j = 0;
    for (; j + 4 <= n; j += 4) {
        const double v0 = x[j * s], v1 = x[(j + 1) * s], v2 = x[(j + 2) * s], v3 = x[(j + 3) * s];
        q0 += v0 * v0, q1 += v1 * v1, q2 += v2 * v2, q3 += v3 * v3;
    }
    for (; j < n; j++) q0 += x[j * s] * x[j * s];
    const double q = (q0 + q1) + (q2 + q3);
    if (isnan(q)) return NAN;
    if (q >= 0x1p-900 && q <= 0x1p900) return 0.5 * log2(q);
    double m = 0; /* the squares overflowed or underflowed: scaled by the largest value's power of 2 */
    for (j = 0; j < n; j++) m = fabs(x[j * s]) > m ? fabs(x[j * s]) : m;
    if (!isfinite(m)) return NAN;
    if (m == 0) return -INFINITY;
    const int e = ilogb(m) < -1022 ? -1022 : ilogb(m);
    const double f = ldexp(1.0, -e);
    double r = 0;
    for (j = 0; j < n; j++) r += (x[j * s] * f) * (x[j * s] * f);
    return e + 0.5 * log2(r);
}
/* mk_dct_grid's pairs: two lines through one transform share its rounding, which is the larger line's, so a line whose
   2-norm is under 2^-1.5 of the other's is first scaled by the power of 2 nearest the ratio and scaled back after (exact
   barring underflow), and a zero line beside a nonzero one is left out of the transform: each line meets the bound at its
   own max |X|, and two lines of like size give the bytes of mk_dct_pair */
static inline int mk_dct_pairsz_(const mk_dct *p, double *a, double *b, ptrdiff_t s, double scale, double complex *work)
{
    if (!p->n) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 622
    return mk_dct_pair(p, a, b, s, scale, work); /* planted fault: the pair as it comes, the small line with the large one's rounding */
#endif
    if (!b || p->type == MK_DCT_IV || p->type == MK_DST_IV) return mk_dct_pair(p, a, b, s, scale, work);
    const int n = p->n;
    const double la = mk_dct_lnorm_(a, n, s), lb = mk_dct_lnorm_(b, n, s);
#if defined(MK_MUTATE) && MK_MUTATE == 1050
    if (0) { /* planted fault 1050: a line past 2^900 paired */
#else
    if (fmax(la, lb) > 900) {
#endif
        mk_dct_pair(p, a, NULL, s, scale, work);
        return mk_dct_pair(p, b, NULL, s, scale, work);
    }
    if (isnan(la) || isnan(lb) || fabs(la - lb) <= 1.5) return mk_dct_pair(p, a, b, s, scale, work);
    if (la == -(double)INFINITY || lb == -(double)INFINITY) {
        double *z = la == -(double)INFINITY ? a : b;
        mk_dct_pair(p, z == a ? b : a, NULL, s, scale, work);
        for (int j = 0; j < n; j++) z[j * s] *= scale;
        return 0;
    }
    const int k = (int)lround(la - lb), m = k > 0 ? k : -k;
    double *u = k > 0 ? b : a;
    if (m <= 1000) { /* by exact powers of 2 */
        const double up = ldexp(1.0, m), down = ldexp(1.0, -m);
        for (int j = 0; j < n; j++) u[j * s] *= up;
        mk_dct_pair(p, a, b, s, scale, work);
        for (int j = 0; j < n; j++) u[j * s] *= down;
    } else {
        for (int j = 0; j < n; j++) u[j * s] = ldexp(u[j * s], m);
        mk_dct_pair(p, a, b, s, scale, work);
        for (int j = 0; j < n; j++) u[j * s] = ldexp(u[j * s], -m);
    }
    return 0;
}
static inline int mk_dct_grid(int type, double *a, int n0, int n1, int n2, int axis, double scale)
{
    if (n0 < 1 || n1 < 1 || n2 < 1 || axis < 0 || axis > 2 || (double)n0 * n1 * n2 > 0x1p60) return -1;
    const int nn[3] = {n0, n1, n2};
    mk_dct p;
    if (mk_dct_plan(&p, type, nn[axis])) return -1;
    /* the lines' starts in order: along x every row; along y each (i, k); along z each (i, j); in pairs, the pairs in
       at most MK_DCT_LANES_ runs, each with its own work */
    const size_t nl = (size_t)n0 * n1 * n2 / (size_t)nn[axis], np = (nl + 1) / 2;
    const int nr = np < MK_DCT_LANES_ ? (int)np : MK_DCT_LANES_;
    const size_t per = (np + (size_t)nr - 1) / (size_t)nr;
    double complex *work = malloc(sizeof *work * mk_dct_work(&p) * (size_t)nr);
    if (!work) { mk_dct_free(&p); return -1; }
#if defined(MK_MUTATE) && MK_MUTATE == 478
    const ptrdiff_t st = axis == 0 ? 1 : axis == 1 ? (ptrdiff_t)n1 : (ptrdiff_t)n0 * n1; /* planted fault: axis 1's stride n1 */
#else
    const ptrdiff_t st = axis == 0 ? 1 : axis == 1 ? (ptrdiff_t)n0 : (ptrdiff_t)n0 * n1;
#endif
    MK_OMP_(omp parallel for schedule(static))
    for (int lane = 0; lane < nr; lane++) {
        const size_t p0 = (size_t)lane * per, p1 = p0 + per < np ? p0 + per : np;
        for (size_t l = 2 * p0; l < 2 * p1; l += 2) { /* lines l and l + 1 through one transform */
            size_t o[2];
            for (int q = 0; q < 2; q++) {
                const size_t r = l + q;
                o[q] = axis == 0 ? r * (size_t)n0 : axis == 1 ? r % (size_t)n0 + r / (size_t)n0 * (size_t)n0 * n1 : r;
            }
            mk_dct_pairsz_(&p, a + o[0], l + 1 < nl ? a + o[1] : NULL, st, scale, work + mk_dct_work(&p) * (size_t)lane);
        }
    }
    free(work), mk_dct_free(&p);
    return 0;
}
#endif
