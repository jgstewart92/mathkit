/* mathkit: a complex FFT of any length written for vector registers. The transform of mk_fftm (mk_fft.h): forward
   e^{-i}, inverse e^{+i}, neither normalized (divide by n after an inverse), the n values themselves with no padding,
   n from 1 to 2^29.
   Method: self-sorting passes (Stockham, decimation in frequency) of radices 8, 4, 2, 3, 5 and 7 written out and any
   other prime p to 61 by its pairs; a length with a larger prime factor by Bluestein's chirp z, a cyclic convolution of
   length M >= 2n - 1 whose factors are 2, 3, 5 and 7 (4 | M). The plan picks the radices and M by a fixed operation
   count. A pass works on MK_FFTV_K complex values at once, in a vector of 2 K doubles (GCC 12 or later on x86-64):
   K is 4 with AVX-512F, 2 with AVX, 1 with SSE2 alone; -DMK_FFTV_K=1, 2 or 4 sets it. Any other compiler or target,
   or MK_FFTV_PLAIN, gets a plain-C form (K 1). Every form does the same operations in the same order on each value, so
   a length gives the same bits in every form and at every K (built with -ffp-contract=off, GCC's default in its ISO
   -std modes; NaN payloads excepted); the plan does not depend on K, so plans may cross translation units built for
   different targets. The first pass runs its vector lanes along the transforms (j), the others along the batch (q), a
   batch's last s % K columns along j. With a long double no wider than double the twiddles are not correctly rounded.
   Twiddles: each e^{-2 pi i k / L} reduced in integers to an angle in [0, pi/4] and rounded from long double, as in
   mk_fftm. The bits differ from mk_fftm's (radix 8, another order of passes, twiddles of 1 multiplied in).
   Accuracy against the exact transform, eps = DBL_EPSILON: max |error| <= 2 eps (log2 n + 4) max |X| and the rms
   error <= eps (log2 n + 4) rms |X|, both directions (test/t_fftv.c checks it at every n to 520 and at chosen
   lengths to 2^20 against a long-double DFT).
   mk_fftv_plan(p, n): 0, or -1 (n out of range, no memory; p is then empty). The plan holds about 16 n bytes, a
   Bluestein length 16 (n + 2 M), and takes up to 16 n (32 M) bytes more while it is built. mk_fftv_free releases it.
   mk_fftv_c(p, a, work, inverse): a[n] in place; work[n] the caller's scratch, apart from a (NULL: the call allocates
   it), so one plan serves many threads; a Bluestein length allocates 32 M bytes for the call instead and does not use
   work, as mk_fftm_c. 0, or -1 (an empty plan, no memory; a is then untouched). Header only, C23 (also C11). */
#ifndef MK_FFTV_H
#define MK_FFTV_H
#include <complex.h>
#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#if !defined(MK_FFTV_PLAIN) && !defined(__clang__) && defined(__GNUC__) && __GNUC__ >= 12 && defined(__x86_64__) && defined(__SSE2__)
#define MK_FFTV_VEC_ 1
#else
#define MK_FFTV_VEC_ 0
#endif
#if !MK_FFTV_VEC_
#undef MK_FFTV_K
#define MK_FFTV_K 1
#elif !defined(MK_FFTV_K)
#if defined(__AVX512F__)
#define MK_FFTV_K 4
#elif defined(__AVX__)
#define MK_FFTV_K 2
#else
#define MK_FFTV_K 1
#endif
#endif
#if MK_FFTV_K != 1 && MK_FFTV_K != 2 && MK_FFTV_K != 4
#error "MK_FFTV_K must be 1, 2 or 4"
#endif
#if defined(__GNUC__) || defined(__clang__)
#define MK_FFTV_AI_ __attribute__((always_inline)) inline
#define MK_FFTV_UNROLL_ _Pragma("GCC unroll 8")
#else
#define MK_FFTV_AI_ inline
#define MK_FFTV_UNROLL_
#endif

/* The vector layer. v holds K complex values, re and im interleaved. Every operation is a macro on named values, so no
   vector is passed to a function by value. MUL(a, C, E) = a C + swap(a) E, with C = (c, c) and E = (-s, s): a times
   c + i s; ROT(a, P) = swap(a) P, with P = (-e, e): a times e i. */
#if MK_FFTV_VEC_
typedef double mk_fftv_v_ __attribute__((vector_size(16 * MK_FFTV_K)));
typedef double mk_fftv_h_ __attribute__((vector_size(16)));
#define MK_FFTV_SH_(a, ...) __builtin_shufflevector(a, a, __VA_ARGS__)
#if MK_FFTV_K == 4
#define MK_FFTV_PAIR_(x, y) ((mk_fftv_v_){x, y, x, y, x, y, x, y})
#define MK_FFTV_SWAP_(a) MK_FFTV_SH_(a, 1, 0, 3, 2, 5, 4, 7, 6)
#define MK_FFTV_EVEN_(a) MK_FFTV_SH_(a, 0, 0, 2, 2, 4, 4, 6, 6)
#define MK_FFTV_ODD_(a) MK_FFTV_SH_(a, 1, 1, 3, 3, 5, 5, 7, 7)
#elif MK_FFTV_K == 2
#define MK_FFTV_PAIR_(x, y) ((mk_fftv_v_){x, y, x, y})
#define MK_FFTV_SWAP_(a) MK_FFTV_SH_(a, 1, 0, 3, 2)
#define MK_FFTV_EVEN_(a) MK_FFTV_SH_(a, 0, 0, 2, 2)
#define MK_FFTV_ODD_(a) MK_FFTV_SH_(a, 1, 1, 3, 3)
#else
#define MK_FFTV_PAIR_(x, y) ((mk_fftv_v_){x, y})
#define MK_FFTV_SWAP_(a) MK_FFTV_SH_(a, 1, 0)
#define MK_FFTV_EVEN_(a) MK_FFTV_SH_(a, 0, 0)
#define MK_FFTV_ODD_(a) MK_FFTV_SH_(a, 1, 1)
#endif
#define MK_FFTV_ADD_(a, b) ((a) + (b))
#define MK_FFTV_SUB_(a, b) ((a) - (b))
#define MK_FFTV_SCL_(a, h) ((a) * (h))
#define MK_FFTV_PMUL_(a, b) ((a) * (b))
#define MK_FFTV_MUL_(a, C, E) ((a) * (C) + MK_FFTV_SWAP_(a) * (E))
#define MK_FFTV_ROT_(a, P) (MK_FFTV_SWAP_(a) * (P))
#define MK_FFTV_LD_(v, p) memcpy(&(v), (p), sizeof(v))
#define MK_FFTV_ST_(p, v) memcpy((p), &(v), sizeof(v))
#else
/* the plain form: the same operations member by member, values held as two doubles */
typedef struct { double r, i; } mk_fftv_v_;
#define MK_FFTV_PAIR_(x, y) ((mk_fftv_v_){(x), (y)})
#define MK_FFTV_EVEN_(a) ((mk_fftv_v_){(a).r, (a).r})
#define MK_FFTV_ODD_(a) ((mk_fftv_v_){(a).i, (a).i})
#define MK_FFTV_ADD_(a, b) ((mk_fftv_v_){(a).r + (b).r, (a).i + (b).i})
#define MK_FFTV_SUB_(a, b) ((mk_fftv_v_){(a).r - (b).r, (a).i - (b).i})
#define MK_FFTV_SCL_(a, h) ((mk_fftv_v_){(a).r * (h), (a).i * (h)})
#define MK_FFTV_PMUL_(a, b) ((mk_fftv_v_){(a).r * (b).r, (a).i * (b).i})
#define MK_FFTV_MUL_(a, C, E) ((mk_fftv_v_){(a).r * (C).r + (a).i * (E).r, (a).i * (C).i + (a).r * (E).i})
#define MK_FFTV_ROT_(a, P) ((mk_fftv_v_){(a).i * (P).r, (a).r * (P).i})
#define MK_FFTV_LD_(v, p) ((v).r = creal(*(p)), (v).i = cimag(*(p)))
#define MK_FFTV_ST_(p, v) (*(p) = CMPLX((v).r, (v).i))
#endif
/* a vector from nv < K values at p, zeros after them; the first nv values of v to p */
#define MK_FFTV_LDN_(v, p, nv) do { double complex b_[MK_FFTV_K] = {0}; memcpy(b_, (p), sizeof *b_ * (nv)); memcpy(&(v), b_, sizeof(v)); } while (0)
#define MK_FFTV_STN_(p, v, nv) do { double complex b_[MK_FFTV_K]; memcpy(b_, &(v), sizeof(v)); memcpy((p), b_, sizeof *b_ * (nv)); } while (0)

enum { MK_FFTV_GMAX_ = 61 }; /* the largest prime taken by its pairs; above it, Bluestein */

typedef struct {
    int n, nf, f[32];   /* the length; the radices of the passes over L, in their order */
    long long L;        /* the passes' length: n, or Bluestein's M */
    size_t off[33];     /* pass st's twiddles start at tw + off[st]; a pass of a prime over 7 keeps its r roots after them */
    double complex *tw; /* pass by pass, t-major: e^{-2 pi i j t s / L} at tw[off + (t - 1) m + j], j < m, 0 < t < r, for
                           m > 1; one allocation with w and bh */
    double complex *w;  /* Bluestein: the chirp e^{-i pi k^2 / n}, k < n; NULL otherwise */
    double complex *bh; /* Bluestein: the length-M transform of the chirp's conjugate laid out at k and M - k, over M */
} mk_fftv;

static inline void mk_fftv_free(mk_fftv *p)
{
    free(p->tw);
    memset(p, 0, sizeof *p);
}
/* e^{-2 pi i k / n}, 0 <= k < n: the angle reduced in integers to o eighths of a turn and a rest in [0, pi/4] */
static inline double complex mk_fftv_cis_(long long k, long long n)
{
    const long long k8 = 8 * k, o = k8 / n, r = k8 - o * n, a = o & 1 ? n - r : r;
    const long double ph = 0.78539816339744830961566084581987572L * (long double)a / (long double)n;
    const double c = (double)cosl(ph), s = (double)(o & 1 ? -sinl(ph) : sinl(ph));
    switch (((o + 1) / 2) & 3) {
    case 0: return CMPLX(c, -s);
    case 1: return CMPLX(-s, -c);
    case 2: return CMPLX(-c, s);
    default: return CMPLX(s, c);
    }
}
/* t[k] = e^{-2 pi i k / L}, k < L: an eighth of them by mk_fftv_cis_, the rest by the exact symmetries of the circle */
static inline void mk_fftv_roots_(double complex *t, long long L)
{
    for (long long k = 0; k < L; k++) {
        if (L % 4 == 0 && k >= L / 4) t[k] = CMPLX(cimag(t[k - L / 4]), -creal(t[k - L / 4]));
        else if (L % 2 == 0 && k >= L / 2) t[k] = CMPLX(-creal(t[k - L / 2]), -cimag(t[k - L / 2]));
        else if (L % 4 == 0 && 8 * k > L) t[k] = CMPLX(-cimag(t[L / 4 - k]), -creal(t[L / 4 - k]));
        else if (L % 2 == 0 && 4 * k > L) t[k] = CMPLX(-creal(t[L / 2 - k]), cimag(t[L / 2 - k]));
        else if (2 * k > L) t[k] = conj(t[L - k]);
        else t[k] = mk_fftv_cis_(k, L);
#if defined(MK_MUTATE) && MK_MUTATE == 700
        if (k == 1) t[k] = CMPLX(creal(t[k]), -cimag(t[k])); /* planted fault: one root conjugated */
#endif
    }
}
/* the plan's count of a pass of radix r, per point, in radix-4 passes (MADE UP weights, not fitted to timings; they
   decide plans, never results' accuracy) */
static inline double mk_fftv_rcost_(int r)
{
    switch (r) {
    case 2: return 0.8;
    case 3: return 1.1;
    case 4: return 1.0;
    case 5: return 1.5;
    case 7: return 1.9;
    case 8: return 1.25;
    default: return 2.5 + 0.27 * r;
    }
}
/* the radices of the passes over L: 2^a as 8s and 4s (and one 2 for a = 1) at the lowest count, then the odd primes
   upward; their count, or -1 */
static inline int mk_fftv_radices_(long long L, int *f)
{
    int a = 0, nf = 0;
    long long m = L;
    while (m % 2 == 0) m /= 2, a++;
    int b8 = 0, b4 = 0, b2 = a == 1;
    double bc = HUGE_VAL;
    for (int e8 = 0; 3 * e8 <= a; e8++)
        if ((a - 3 * e8) % 2 == 0) {
            const double c = e8 * mk_fftv_rcost_(8) + (a - 3 * e8) / 2 * mk_fftv_rcost_(4);
            if (c < bc) bc = c, b8 = e8, b4 = (a - 3 * e8) / 2;
        }
    if (a == 1) b8 = b4 = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 701
    if (b4 > 0) b4--, b2 += 2; /* planted fault: a radix 4 counted as two 2s, one pass short */
#endif
    if (b8 + b4 + b2 > 32) return -1;
    for (int i = 0; i < b8; i++) f[nf++] = 8;
    for (int i = 0; i < b4; i++) f[nf++] = 4;
    if (b2) f[nf++] = 2;
    for (long long q = 3; m > 1; q += 2) {
        if (q * q > m) q = m; /* what is left is prime */
        while (m % q == 0) {
            if (nf == 32) return -1;
            f[nf++] = (int)q, m /= q;
        }
    }
    return nf;
}
static inline double mk_fftv_count_(long long L)
{
    int f[32], nf = mk_fftv_radices_(L, f);
    if (nf < 0) return HUGE_VAL;
    double c = 0;
    for (int i = 0; i < nf; i++) c += mk_fftv_rcost_(f[i]);
    return c * (double)L;
}

/* The butterflies: the r-point transform of a[0..r) in place, sign sg (-1 forward), outputs in their natural order. Radices
   2, 3, 4, 5 and 7 do the sums of mk_fftm's passes. */
static MK_FFTV_AI_ void mk_fftv_bf_(mk_fftv_v_ *a, int r, double sg)
{
    const mk_fftv_v_ P1 = MK_FFTV_PAIR_(-1.0, 1.0), Ps = MK_FFTV_PAIR_(-sg, sg); /* times i; times sg i */
    if (r == 2) {
        const mk_fftv_v_ t0 = MK_FFTV_ADD_(a[0], a[1]), t1 = MK_FFTV_SUB_(a[0], a[1]);
        a[0] = t0, a[1] = t1;
    } else if (r == 3) {
        const double h3 = 0.866025403784438646763723170752936; /* sin(2 pi / 3) */
        const mk_fftv_v_ T = MK_FFTV_ADD_(a[1], a[2]);
#if defined(MK_MUTATE) && MK_MUTATE == 716
        const mk_fftv_v_ D = MK_FFTV_SCL_(MK_FFTV_SUB_(a[2], a[1]), sg * h3); /* planted fault: the difference's sign turned */
#else
        const mk_fftv_v_ D = MK_FFTV_SCL_(MK_FFTV_SUB_(a[1], a[2]), sg * h3);
#endif
        const mk_fftv_v_ C = MK_FFTV_SUB_(a[0], MK_FFTV_SCL_(T, 0.5)), iD = MK_FFTV_ROT_(D, P1);
        a[0] = MK_FFTV_ADD_(a[0], T), a[1] = MK_FFTV_ADD_(C, iD), a[2] = MK_FFTV_SUB_(C, iD);
    } else if (r == 4) {
        const mk_fftv_v_ p = MK_FFTV_ADD_(a[0], a[2]), mm = MK_FFTV_SUB_(a[0], a[2]), q = MK_FFTV_ADD_(a[1], a[3]);
#if defined(MK_MUTATE) && MK_MUTATE == 702
        const mk_fftv_v_ rr = MK_FFTV_ROT_(MK_FFTV_SUB_(a[1], a[3]), P1); /* planted fault: the quarter turn always +i */
#else
        const mk_fftv_v_ rr = MK_FFTV_ROT_(MK_FFTV_SUB_(a[1], a[3]), Ps);
#endif
        a[0] = MK_FFTV_ADD_(p, q), a[1] = MK_FFTV_ADD_(mm, rr), a[2] = MK_FFTV_SUB_(p, q), a[3] = MK_FFTV_SUB_(mm, rr);
    } else if (r == 5) {
        const double c1 = 0.309016994374947424102293417182819, c2 = -0.809016994374947424102293417182819;
        const double t1 = sg * 0.951056516295153572116439333379382, t2 = sg * 0.587785252292473129168705954639073;
        const mk_fftv_v_ s1 = MK_FFTV_ADD_(a[1], a[4]), s2 = MK_FFTV_ADD_(a[2], a[3]), d1 = MK_FFTV_SUB_(a[1], a[4]), d2 = MK_FFTV_SUB_(a[2], a[3]);
#if defined(MK_MUTATE) && MK_MUTATE == 717 && !MK_FFTV_VEC_
        const mk_fftv_v_ A1 = MK_FFTV_ADD_(a[0], MK_FFTV_ADD_(MK_FFTV_SCL_(s1, c1), MK_FFTV_SCL_(s2, c2))); /* planted fault: plain C sums in another order */
#else
        const mk_fftv_v_ A1 = MK_FFTV_ADD_(MK_FFTV_ADD_(a[0], MK_FFTV_SCL_(s1, c1)), MK_FFTV_SCL_(s2, c2));
#endif
        const mk_fftv_v_ A2 = MK_FFTV_ADD_(MK_FFTV_ADD_(a[0], MK_FFTV_SCL_(s1, c2)), MK_FFTV_SCL_(s2, c1));
        const mk_fftv_v_ B1 = MK_FFTV_ROT_(MK_FFTV_ADD_(MK_FFTV_SCL_(d1, t1), MK_FFTV_SCL_(d2, t2)), P1);
#if defined(MK_MUTATE) && MK_MUTATE == 703
        const mk_fftv_v_ B2 = MK_FFTV_ROT_(MK_FFTV_ADD_(MK_FFTV_SCL_(d1, t2), MK_FFTV_SCL_(d2, t1)), P1); /* planted fault: a sign of the second pair */
#else
        const mk_fftv_v_ B2 = MK_FFTV_ROT_(MK_FFTV_SUB_(MK_FFTV_SCL_(d1, t2), MK_FFTV_SCL_(d2, t1)), P1);
#endif
        a[0] = MK_FFTV_ADD_(MK_FFTV_ADD_(a[0], s1), s2);
        a[1] = MK_FFTV_ADD_(A1, B1), a[2] = MK_FFTV_ADD_(A2, B2), a[3] = MK_FFTV_SUB_(A2, B2), a[4] = MK_FFTV_SUB_(A1, B1);
    } else if (r == 7) {
        const double c1 = 0.623489801858733530525004884004240, c2 = -0.222520933956314404288902564496795,
                     c3 = -0.900968867902419126236102319507445;
        const double t1 = sg * 0.781831482468029808708444526674057, t2 = sg * 0.974927912181823607018131682993931,
                     t3 = sg * 0.433883739117558120475768332848358;
        const mk_fftv_v_ s1 = MK_FFTV_ADD_(a[1], a[6]), d1 = MK_FFTV_SUB_(a[1], a[6]), s2 = MK_FFTV_ADD_(a[2], a[5]), d2 = MK_FFTV_SUB_(a[2], a[5]);
        const mk_fftv_v_ s3 = MK_FFTV_ADD_(a[3], a[4]), d3 = MK_FFTV_SUB_(a[3], a[4]);
        const mk_fftv_v_ A1 = MK_FFTV_ADD_(MK_FFTV_ADD_(MK_FFTV_ADD_(a[0], MK_FFTV_SCL_(s1, c1)), MK_FFTV_SCL_(s2, c2)), MK_FFTV_SCL_(s3, c3));
#if defined(MK_MUTATE) && MK_MUTATE == 704
        const mk_fftv_v_ A2 = MK_FFTV_ADD_(MK_FFTV_ADD_(MK_FFTV_ADD_(a[0], MK_FFTV_SCL_(s1, c2)), MK_FFTV_SCL_(s2, c1)), MK_FFTV_SCL_(s3, c3)); /* planted fault: two cosines swapped */
#else
        const mk_fftv_v_ A2 = MK_FFTV_ADD_(MK_FFTV_ADD_(MK_FFTV_ADD_(a[0], MK_FFTV_SCL_(s1, c2)), MK_FFTV_SCL_(s2, c3)), MK_FFTV_SCL_(s3, c1));
#endif
        const mk_fftv_v_ A3 = MK_FFTV_ADD_(MK_FFTV_ADD_(MK_FFTV_ADD_(a[0], MK_FFTV_SCL_(s1, c3)), MK_FFTV_SCL_(s2, c1)), MK_FFTV_SCL_(s3, c2));
        const mk_fftv_v_ B1 = MK_FFTV_ROT_(MK_FFTV_ADD_(MK_FFTV_ADD_(MK_FFTV_SCL_(d1, t1), MK_FFTV_SCL_(d2, t2)), MK_FFTV_SCL_(d3, t3)), P1);
        const mk_fftv_v_ B2 = MK_FFTV_ROT_(MK_FFTV_SUB_(MK_FFTV_SUB_(MK_FFTV_SCL_(d1, t2), MK_FFTV_SCL_(d2, t3)), MK_FFTV_SCL_(d3, t1)), P1);
        const mk_fftv_v_ B3 = MK_FFTV_ROT_(MK_FFTV_ADD_(MK_FFTV_SUB_(MK_FFTV_SCL_(d1, t3), MK_FFTV_SCL_(d2, t1)), MK_FFTV_SCL_(d3, t2)), P1);
        a[0] = MK_FFTV_ADD_(MK_FFTV_ADD_(MK_FFTV_ADD_(a[0], s1), s2), s3);
        a[1] = MK_FFTV_ADD_(A1, B1), a[2] = MK_FFTV_ADD_(A2, B2), a[3] = MK_FFTV_ADD_(A3, B3);
        a[4] = MK_FFTV_SUB_(A3, B3), a[5] = MK_FFTV_SUB_(A2, B2), a[6] = MK_FFTV_SUB_(A1, B1);
    } else { /* r == 8: halves, the odd half times w8^k, then two of 4 */
        const double h = 0.707106781186547524400844362104849; /* sqrt(1/2) */
        const mk_fftv_v_ s0 = MK_FFTV_ADD_(a[0], a[4]), d0 = MK_FFTV_SUB_(a[0], a[4]), s1 = MK_FFTV_ADD_(a[1], a[5]), d1 = MK_FFTV_SUB_(a[1], a[5]);
        const mk_fftv_v_ s2 = MK_FFTV_ADD_(a[2], a[6]), d2 = MK_FFTV_SUB_(a[2], a[6]), s3 = MK_FFTV_ADD_(a[3], a[7]), d3 = MK_FFTV_SUB_(a[3], a[7]);
        const mk_fftv_v_ p = MK_FFTV_ADD_(s0, s2), mm = MK_FFTV_SUB_(s0, s2), q = MK_FFTV_ADD_(s1, s3), rr = MK_FFTV_ROT_(MK_FFTV_SUB_(s1, s3), Ps);
        const mk_fftv_v_ e1 = MK_FFTV_SCL_(MK_FFTV_ADD_(d1, MK_FFTV_ROT_(d1, Ps)), h), e2 = MK_FFTV_ROT_(d2, Ps);
#if defined(MK_MUTATE) && MK_MUTATE == 705
        const mk_fftv_v_ e3 = MK_FFTV_SCL_(MK_FFTV_ADD_(MK_FFTV_ROT_(d3, Ps), d3), h); /* planted fault: w8^3 as w8^1 times i */
#else
        const mk_fftv_v_ e3 = MK_FFTV_SCL_(MK_FFTV_SUB_(MK_FFTV_ROT_(d3, Ps), d3), h);
#endif
        const mk_fftv_v_ p2 = MK_FFTV_ADD_(d0, e2), m2 = MK_FFTV_SUB_(d0, e2), q2 = MK_FFTV_ADD_(e1, e3), r2 = MK_FFTV_ROT_(MK_FFTV_SUB_(e1, e3), Ps);
        a[0] = MK_FFTV_ADD_(p, q), a[2] = MK_FFTV_ADD_(mm, rr), a[4] = MK_FFTV_SUB_(p, q), a[6] = MK_FFTV_SUB_(mm, rr);
        a[1] = MK_FFTV_ADD_(p2, q2), a[3] = MK_FFTV_ADD_(m2, r2), a[5] = MK_FFTV_SUB_(p2, q2), a[7] = MK_FFTV_SUB_(m2, r2);
    }
}
/* any other odd prime r <= MK_FFTV_GMAX_, by its pairs: y_t, y_{r - t} = a0 + sum S_u cos(2 pi u t / r) +- i sg sum D_u
   sin(2 pi u t / r), S_u and D_u the sum and difference of a_u and a_{r - u}; cs and sn (sg sin) from the plan's roots */
static inline void mk_fftv_bfg_(mk_fftv_v_ *a, int r, const double *cs, const double *sn)
{
    const int h = (r - 1) / 2;
    const mk_fftv_v_ P1 = MK_FFTV_PAIR_(-1.0, 1.0);
    mk_fftv_v_ S[MK_FFTV_GMAX_ / 2 + 1], D[MK_FFTV_GMAX_ / 2 + 1], y0 = a[0];
    for (int u = 1; u <= h; u++) {
        S[u] = MK_FFTV_ADD_(a[u], a[r - u]), D[u] = MK_FFTV_SUB_(a[u], a[r - u]);
        y0 = MK_FFTV_ADD_(y0, S[u]);
    }
    for (int t = 1; t <= h; t++) {
        mk_fftv_v_ A = a[0], B = MK_FFTV_PAIR_(0.0, 0.0);
        for (int u = 1, k = t; u <= h; u++, k = k + t < r ? k + t : k + t - r) {
#if defined(MK_MUTATE) && MK_MUTATE == 706
            const int kk = k + 1 < r ? k + 1 : 0; /* planted fault: the roots read one place on */
#else
            const int kk = k;
#endif
            A = MK_FFTV_ADD_(A, MK_FFTV_SCL_(S[u], cs[kk])), B = MK_FFTV_ADD_(B, MK_FFTV_SCL_(D[u], sn[kk]));
        }
        B = MK_FFTV_ROT_(B, P1);
        a[t] = MK_FFTV_ADD_(A, B), a[r - t] = MK_FFTV_SUB_(A, B);
    }
    a[0] = y0;
}

/* One pass of radix r <= 8, along the batch: the r-point transforms of x[q + s (j + m u)], u < r, each output t times
   e^{sg 2 pi i j t / (m r)} (for m > 1), to y[q + s (t + r j)]. W: the pass's twiddles, t-major (forward); sg -1
   forward, +1 inverse. The last pass (m = 1) may run in place (y = x): each transform reads all its inputs before it
   writes. */
#if MK_FFTV_K > 1
/* K values at p, p + st, p + 2 st ...; a vector's K values to p, p + st ... (st in complex values) */
#if MK_FFTV_K == 4
#define MK_FFTV_GATHER_(v, p, st) do { mk_fftv_h_ g0_, g1_, g2_, g3_; memcpy(&g0_, (p), 16), memcpy(&g1_, (p) + (st), 16); \
    memcpy(&g2_, (p) + 2 * (st), 16), memcpy(&g3_, (p) + 3 * (st), 16); \
    (v) = __builtin_shufflevector(__builtin_shufflevector(g0_, g1_, 0, 1, 2, 3), __builtin_shufflevector(g2_, g3_, 0, 1, 2, 3), 0, 1, 2, 3, 4, 5, 6, 7); } while (0)
#if defined(MK_MUTATE) && MK_MUTATE == 709
#define MK_FFTV_SCATTER_(p, st, v) do { const mk_fftv_h_ h0_ = MK_FFTV_SH_(v, 0, 1), h1_ = MK_FFTV_SH_(v, 2, 3), h2_ = MK_FFTV_SH_(v, 4, 5), h3_ = MK_FFTV_SH_(v, 6, 7); \
    memcpy((p), &h0_, 16), memcpy((p) + (st), &h2_, 16), memcpy((p) + 2 * (st), &h1_, 16), memcpy((p) + 3 * (st), &h3_, 16); } while (0) /* planted fault: two lanes swapped */
#else
#define MK_FFTV_SCATTER_(p, st, v) do { const mk_fftv_h_ h0_ = MK_FFTV_SH_(v, 0, 1), h1_ = MK_FFTV_SH_(v, 2, 3), h2_ = MK_FFTV_SH_(v, 4, 5), h3_ = MK_FFTV_SH_(v, 6, 7); \
    memcpy((p), &h0_, 16), memcpy((p) + (st), &h1_, 16), memcpy((p) + 2 * (st), &h2_, 16), memcpy((p) + 3 * (st), &h3_, 16); } while (0)
#endif
#else
#define MK_FFTV_GATHER_(v, p, st) do { mk_fftv_h_ g0_, g1_; memcpy(&g0_, (p), 16), memcpy(&g1_, (p) + (st), 16); (v) = __builtin_shufflevector(g0_, g1_, 0, 1, 2, 3); } while (0)
#if defined(MK_MUTATE) && MK_MUTATE == 709
#define MK_FFTV_SCATTER_(p, st, v) do { const mk_fftv_h_ h0_ = MK_FFTV_SH_(v, 0, 1), h1_ = MK_FFTV_SH_(v, 2, 3); memcpy((p), &h1_, 16), memcpy((p) + (st), &h0_, 16); } while (0)
#else
#define MK_FFTV_SCATTER_(p, st, v) do { const mk_fftv_h_ h0_ = MK_FFTV_SH_(v, 0, 1), h1_ = MK_FFTV_SH_(v, 2, 3); memcpy((p), &h0_, 16), memcpy((p) + (st), &h1_, 16); } while (0)
#endif
#endif
/* Column q of a pass with its lanes along j: the transforms of x[q + s (j + m u)] for K j in a row (the values s apart,
   or in a row when s is 1), each lane its own twiddles (K in a row of the t-major table), output t of lane j to
   y[q + s (t + r j)] (r s apart). The first pass (s 1) is all one column; a later pass takes its last s % K columns this
   way. Each group of K transforms reads all its inputs before it writes, so y may be x when m is 1. */
static MK_FFTV_AI_ void mk_fftv_passj_(const double complex *x, double complex *y, size_t m, size_t s, size_t q, const double complex *W, int r, double sg)
{
    const int tw = m > 1;
    const size_t sm = s * m, os = (size_t)r * s;
    const mk_fftv_v_ PE = MK_FFTV_PAIR_(sg, -sg); /* E from a lane's (c, d): (d, d) times (sg, -sg) = (-wi, wi), wi = -sg d */
    for (size_t j0 = 0; j0 < m; j0 += MK_FFTV_K) {
        const size_t nv = m - j0 < MK_FFTV_K ? m - j0 : MK_FFTV_K;
        const double complex *in = x + q + s * j0;
        double complex *o = y + q + os * j0;
        mk_fftv_v_ a[8];
        if (nv == MK_FFTV_K) {
            MK_FFTV_UNROLL_
            for (int u = 0; u < r; u++) {
                if (s == 1) MK_FFTV_LD_(a[u], in + (size_t)u * sm);
                else MK_FFTV_GATHER_(a[u], in + (size_t)u * sm, s);
            }
        } else {
            MK_FFTV_UNROLL_
            for (int u = 0; u < r; u++) {
                double complex b[MK_FFTV_K] = {0};
                for (size_t k = 0; k < nv; k++) b[k] = in[(size_t)u * sm + s * k];
                memcpy(&a[u], b, sizeof a[u]);
            }
        }
        mk_fftv_bf_(a, r, sg);
        if (tw) {
            MK_FFTV_UNROLL_
            for (int t = 1; t < r; t++) {
                mk_fftv_v_ w;
                if (nv == MK_FFTV_K) MK_FFTV_LD_(w, W + (size_t)(t - 1) * m + j0);
                else MK_FFTV_LDN_(w, W + (size_t)(t - 1) * m + j0, nv);
#if defined(MK_MUTATE) && MK_MUTATE == 708
                a[t] = MK_FFTV_MUL_(a[t], MK_FFTV_EVEN_(w), MK_FFTV_ODD_(w)); /* planted fault: the lane twiddles' sines unsigned */
                (void)PE;
#else
                a[t] = MK_FFTV_MUL_(a[t], MK_FFTV_EVEN_(w), MK_FFTV_PMUL_(MK_FFTV_ODD_(w), PE));
#endif
            }
        }
        if (nv == MK_FFTV_K) {
            MK_FFTV_UNROLL_
            for (int t = 0; t < r; t++) MK_FFTV_SCATTER_(o + (size_t)t * s, os, a[t]);
        } else {
            MK_FFTV_UNROLL_
            for (int t = 0; t < r; t++) {
                double complex b[MK_FFTV_K];
                memcpy(b, &a[t], sizeof a[t]);
                for (size_t k = 0; k < nv; k++) o[(size_t)t * s + os * k] = b[k];
            }
        }
    }
}
#endif
static MK_FFTV_AI_ void mk_fftv_passq_(const double complex *x, double complex *y, size_t m, size_t s, const double complex *W, int r, double sg)
{
    const size_t sm = s * m, sv = s - s % MK_FFTV_K;
    const int tw = m > 1;
    if (sv)
        for (size_t j = 0; j < m; j++) {
            mk_fftv_v_ C[7], E[7], a[8];
            if (tw) {
                MK_FFTV_UNROLL_
                for (int t = 1; t < r; t++) {
                    const double complex w = W[(size_t)(t - 1) * m + j];
                    const double wi = -sg * cimag(w);
                    C[t - 1] = MK_FFTV_PAIR_(creal(w), creal(w)), E[t - 1] = MK_FFTV_PAIR_(-wi, wi);
                }
            }
            const double complex *in = x + s * j;
            double complex *out = y + (size_t)r * s * j;
            for (size_t q = 0; q < sv; q += MK_FFTV_K) {
                MK_FFTV_UNROLL_
                for (int u = 0; u < r; u++) MK_FFTV_LD_(a[u], in + q + (size_t)u * sm);
                mk_fftv_bf_(a, r, sg);
                MK_FFTV_ST_(out + q, a[0]);
                MK_FFTV_UNROLL_
                for (int t = 1; t < r; t++) {
#if defined(MK_MUTATE) && MK_MUTATE == 707
                    if (tw && t > 1) a[t] = MK_FFTV_MUL_(a[t], C[t - 1], E[t - 1]); /* planted fault: the batch's first twiddle left out */
#else
                    if (tw) a[t] = MK_FFTV_MUL_(a[t], C[t - 1], E[t - 1]);
#endif
                    MK_FFTV_ST_(out + q + (size_t)t * s, a[t]);
                }
            }
        }
#if MK_FFTV_K > 1
    for (size_t q = sv; q < s; q++) mk_fftv_passj_(x, y, m, s, q, W, r, sg);
#endif
}
/* a pass of a prime 11 <= r <= MK_FFTV_GMAX_ by its pairs, its r roots after its twiddles: along the batch where it
   holds K columns, its last s % K columns (all of the first pass) with their lanes along j, as mk_fftv_passj_ */
static inline void mk_fftv_passg_(const double complex *x, double complex *y, size_t m, size_t s, const double complex *W, int r, double sg)
{
    const size_t sm = s * m, sv = s - s % MK_FFTV_K;
    const int tw = m > 1;
    const double complex *R = W + (tw ? m * (size_t)(r - 1) : 0);
    double cs[MK_FFTV_GMAX_], sn[MK_FFTV_GMAX_];
    for (int k = 0; k < r; k++) cs[k] = creal(R[k]), sn[k] = -sg * cimag(R[k]);
    mk_fftv_v_ a[MK_FFTV_GMAX_];
    for (size_t j = 0; sv && j < m; j++) {
        const double complex *in = x + s * j;
        double complex *out = y + (size_t)r * s * j;
        for (size_t q = 0; q < sv; q += MK_FFTV_K) {
            for (int u = 0; u < r; u++) MK_FFTV_LD_(a[u], in + q + (size_t)u * sm);
            mk_fftv_bfg_(a, r, cs, sn);
            for (int t = 0; t < r; t++) {
                if (tw && t) {
                    const double complex w = W[(size_t)(t - 1) * m + j];
                    const double wi = -sg * cimag(w);
                    a[t] = MK_FFTV_MUL_(a[t], MK_FFTV_PAIR_(creal(w), creal(w)), MK_FFTV_PAIR_(-wi, wi));
                }
                MK_FFTV_ST_(out + q + (size_t)t * s, a[t]);
            }
        }
    }
#if MK_FFTV_K > 1
    const size_t os = (size_t)r * s;
    const mk_fftv_v_ PE = MK_FFTV_PAIR_(sg, -sg);
    for (size_t q = sv; q < s; q++)
        for (size_t j0 = 0; j0 < m; j0 += MK_FFTV_K) {
            const size_t nv = m - j0 < MK_FFTV_K ? m - j0 : MK_FFTV_K;
            const double complex *in = x + q + s * j0;
            double complex *o = y + q + os * j0;
            for (int u = 0; u < r; u++) {
                if (nv < MK_FFTV_K) {
                    double complex b[MK_FFTV_K] = {0};
                    for (size_t k = 0; k < nv; k++) b[k] = in[(size_t)u * sm + s * k];
                    memcpy(&a[u], b, sizeof a[u]);
                } else if (s == 1) MK_FFTV_LD_(a[u], in + (size_t)u * sm);
                else MK_FFTV_GATHER_(a[u], in + (size_t)u * sm, s);
            }
            mk_fftv_bfg_(a, r, cs, sn);
            for (int t = 0; t < r; t++) {
                if (tw && t) {
                    mk_fftv_v_ w;
                    if (nv == MK_FFTV_K) MK_FFTV_LD_(w, W + (size_t)(t - 1) * m + j0);
                    else MK_FFTV_LDN_(w, W + (size_t)(t - 1) * m + j0, nv);
#if defined(MK_MUTATE) && MK_MUTATE == 718
                    a[t] = MK_FFTV_MUL_(a[t], MK_FFTV_EVEN_(w), MK_FFTV_PMUL_(MK_FFTV_ODD_(w), MK_FFTV_PAIR_(-sg, sg))); /* planted fault: the lanes' twiddles conjugated */
                    (void)PE;
#else
                    a[t] = MK_FFTV_MUL_(a[t], MK_FFTV_EVEN_(w), MK_FFTV_PMUL_(MK_FFTV_ODD_(w), PE));
#endif
                }
                if (nv == MK_FFTV_K) MK_FFTV_SCATTER_(o + (size_t)t * s, os, a[t]);
                else {
                    double complex b[MK_FFTV_K];
                    memcpy(b, &a[t], sizeof a[t]);
                    for (size_t k = 0; k < nv; k++) o[(size_t)t * s + os * k] = b[k];
                }
            }
        }
#endif
}
/* the passes over L in place on a[L], w[L] the scratch */
static inline void mk_fftv_run_(const mk_fftv *p, double complex *a, double complex *w, int inverse)
{
#if defined(MK_MUTATE) && MK_MUTATE == 710
    const double sg = -1; /* planted fault: the inverse runs forward */
    (void)inverse;
#else
    const double sg = inverse ? 1 : -1;
#endif
    double complex *x = a, *y = w;
    size_t l = (size_t)p->L, s = 1;
    for (int st = 0; st < p->nf; st++) {
        const int r = p->f[st];
        const size_t m = l / (size_t)r;
        const double complex *W = p->tw + p->off[st];
        double complex *out = st == p->nf - 1 && p->nf % 2 ? x : y; /* an odd count of passes: the last one (m = 1) in place */
#if MK_FFTV_K > 1
        if (s == 1 && r <= 8) {
            switch (r) {
            case 2: mk_fftv_passj_(x, out, m, 1, 0, W, 2, sg); break;
            case 3: mk_fftv_passj_(x, out, m, 1, 0, W, 3, sg); break;
            case 4: mk_fftv_passj_(x, out, m, 1, 0, W, 4, sg); break;
            case 5: mk_fftv_passj_(x, out, m, 1, 0, W, 5, sg); break;
            case 7: mk_fftv_passj_(x, out, m, 1, 0, W, 7, sg); break;
            default: mk_fftv_passj_(x, out, m, 1, 0, W, 8, sg); break;
            }
        } else
#endif
            switch (r) {
            case 2: mk_fftv_passq_(x, out, m, s, W, 2, sg); break;
            case 3: mk_fftv_passq_(x, out, m, s, W, 3, sg); break;
            case 4: mk_fftv_passq_(x, out, m, s, W, 4, sg); break;
            case 5: mk_fftv_passq_(x, out, m, s, W, 5, sg); break;
            case 7: mk_fftv_passq_(x, out, m, s, W, 7, sg); break;
            case 8: mk_fftv_passq_(x, out, m, s, W, 8, sg); break;
            default: mk_fftv_passg_(x, out, m, s, W, r, sg); break;
            }
        if (out == y) y = x, x = out;
        l = m, s *= (size_t)r;
    }
}
/* the passes' length for n (n itself, or Bluestein's M at the lowest count from 2n - 1 to the next power of 2, 4 | M)
   and, in *cost, the count of a transform */
static inline long long mk_fftv_len_(int n, double *cost)
{
    int f[32], nf = mk_fftv_radices_(n, f), big = 1;
    for (int i = 0; i < nf; i++) big = f[i] > big ? f[i] : big;
    const double cd = big > MK_FFTV_GMAX_ || nf < 0 ? HUGE_VAL : mk_fftv_count_(n);
    long long L = n;
    double c0 = cd;
    if (big > 7) { /* the pairs, or Bluestein */
#if defined(MK_MUTATE) && MK_MUTATE == 711
        const long long lo = n; /* planted fault: a convolution only as long as the transform */
#else
        const long long lo = 2LL * n - 1;
#endif
        long long hi = 4, best = 0;
        double cb = HUGE_VAL;
        while (hi < lo) hi *= 2;
        for (long long o7 = 4; o7 <= hi; o7 *= 7)
            for (long long o5 = o7; o5 <= hi; o5 *= 5)
                for (long long o3 = o5; o3 <= hi; o3 *= 3) {
                    long long M = o3;
                    while (M < lo) M *= 2;
                    /* two transforms of M; the chirp in and out, the product and the zeros: 3 n + M at 0.6 each (MADE UP) */
                    const double c = M > hi ? HUGE_VAL : 2 * mk_fftv_count_(M) + 0.6 * (3.0 * n + (double)M);
                    if (c < cb || (c == cb && M < best)) cb = c, best = M;
                }
        if (cb < cd) L = best, c0 = cb;
    }
    if (cost) *cost = c0;
    return L;
}
static inline int mk_fftv_plan(mk_fftv *p, int n)
{
    memset(p, 0, sizeof *p);
    if (n < 1 || n > (1 << 29)) return -1;
    int f[32];
    const long long L = mk_fftv_len_(n, NULL);
    if ((unsigned long long)L > SIZE_MAX / 64) return -1; /* a 32-bit size_t: the byte counts below would wrap */
    const int nf = mk_fftv_radices_(L, f);
    if (nf < 0) return -1;
    size_t nt = 0;
    for (long long st = 0, l = L; st < nf; st++) {
        const size_t m = (size_t)(l / f[st]);
        nt += (m > 1 ? m * (size_t)(f[st] - 1) : 0) + (f[st] > 8 ? (size_t)f[st] : 0), l /= f[st];
    }
    const size_t nb = L != n ? (size_t)n + (size_t)L : 0, nr = L != n ? 2 * (size_t)L : (size_t)L;
    const size_t bytes = (sizeof(double complex) * (nt + nb + 1) + 63) / 64 * 64;
    double complex *tw = aligned_alloc(64, bytes), *t = malloc(sizeof *t * nr);
    if (!tw || !t) { free(tw), free(t); return -1; }
    p->tw = tw, p->n = n, p->nf = nf, p->L = L;
    memcpy(p->f, f, sizeof f);
    if (L != n) { /* the chirp from the 2n-th roots: e^{-i pi k^2 / n} = e^{-2 pi i (k^2 mod 2n) / 2n} */
        p->w = tw + nt, p->bh = p->w + n;
        mk_fftv_roots_(t, 2LL * n);
        for (long long k = 0; k < n; k++) {
#if defined(MK_MUTATE) && MK_MUTATE == 712
            p->w[k] = t[k * k % n]; /* planted fault: the square taken mod n */
#else
            p->w[k] = t[k * k % (2LL * n)];
#endif
        }
    }
    mk_fftv_roots_(t, L);
    size_t o = 0, sl = 1;
    for (int st = 0; st < nf; st++) {
        const size_t r = (size_t)f[st], m = (size_t)L / sl / r;
        p->off[st] = o;
        if (m > 1)
            for (size_t u = 1; u < r; u++)
                for (size_t j = 0; j < m; j++) {
#if defined(MK_MUTATE) && MK_MUTATE == 713
                    tw[o++] = t[j * sl]; /* planted fault: every output's twiddle the first one's */
#else
                    tw[o++] = t[j * u * sl];
#endif
                }
        if (r > 8)
            for (size_t k = 0; k < r; k++) tw[o++] = t[k * ((size_t)L / r)];
        sl *= r;
    }
    p->off[nf] = o;
    if (L != n) { /* the chirp's conjugate at k and M - k, transformed and divided by M */
        double complex *B = t, *S = t + L;
        for (long long k = 0; k < L; k++) B[k] = 0;
        for (long long k = 0; k < n; k++) B[k] = conj(p->w[k]), B[k ? L - k : 0] = conj(p->w[k]);
        mk_fftv_run_(p, B, S, 0);
        for (long long k = 0; k < L; k++) {
#if defined(MK_MUTATE) && MK_MUTATE == 714
            p->bh[k] = B[k]; /* planted fault: not divided by M */
#else
            p->bh[k] = CMPLX(creal(B[k]) / (double)L, cimag(B[k]) / (double)L);
#endif
        }
    }
    free(t);
    return 0;
}
/* y[k] = x[k] times z[k] (conjugated first when cx is -1, the product conjugated after when cz is -1), k < n; the
   products of mk_fftm's chirp steps */
static inline void mk_fftv_chirp_(double complex *y, const double complex *x, const double complex *z, size_t n, double cx, double cz)
{
    const mk_fftv_v_ Px = MK_FFTV_PAIR_(1.0, cx), Pz = MK_FFTV_PAIR_(1.0, cz), P1 = MK_FFTV_PAIR_(-1.0, 1.0);
    const size_t nv = n - n % MK_FFTV_K;
    for (size_t k = 0; k < nv; k += MK_FFTV_K) {
        mk_fftv_v_ a, w;
        MK_FFTV_LD_(a, x + k), MK_FFTV_LD_(w, z + k);
        a = MK_FFTV_PMUL_(MK_FFTV_MUL_(MK_FFTV_PMUL_(a, Px), MK_FFTV_EVEN_(w), MK_FFTV_PMUL_(MK_FFTV_ODD_(w), P1)), Pz);
        MK_FFTV_ST_(y + k, a);
    }
    if (nv < n) {
        mk_fftv_v_ a, w;
        MK_FFTV_LDN_(a, x + nv, n - nv);
        MK_FFTV_LDN_(w, z + nv, n - nv);
        a = MK_FFTV_PMUL_(MK_FFTV_MUL_(MK_FFTV_PMUL_(a, Px), MK_FFTV_EVEN_(w), MK_FFTV_PMUL_(MK_FFTV_ODD_(w), P1)), Pz);
        MK_FFTV_STN_(y + nv, a, n - nv);
    }
}
static inline int mk_fftv_c(const mk_fftv *p, double complex *a, double complex *work, int inverse)
{
    if (!p->tw || !a) return -1;
    double largest = 0;
    for (int i = 0; i < p->n; i++) largest = fmax(largest, fmax(fabs(creal(a[i])), fabs(cimag(a[i]))));
    int e = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 1057
    (void)largest; /* planted fault 1057: never scaled */
#else
    if (isfinite(largest) && largest > 0x1p900) (void)frexp(largest, &e);
#endif
    if (!p->w) { /* the passes, in place on a with work (or n values of its own) */
        double complex *buf = work;
        if (!buf && !(buf = aligned_alloc(64, (sizeof *buf * (size_t)p->n + 63) / 64 * 64))) return -1;
        if (e) for (int i = 0; i < p->n; i++) a[i] = CMPLX(scalbn(creal(a[i]), -e), scalbn(cimag(a[i]), -e));
        mk_fftv_run_(p, a, buf, inverse);
        if (e) for (int i = 0; i < p->n; i++) a[i] = CMPLX(scalbn(creal(a[i]), e), scalbn(cimag(a[i]), e));
        if (!work) free(buf);
        return 0;
    }
    const size_t n = (size_t)p->n, M = (size_t)p->L;
    double complex *A = aligned_alloc(64, (sizeof *A * 2 * M + 63) / 64 * 64); /* Bluestein's scratch, as mk_fftm_c's; work is not used */
    if (!A) return -1;
    if (e) for (int i = 0; i < p->n; i++) a[i] = CMPLX(scalbn(creal(a[i]), -e), scalbn(cimag(a[i]), -e));
    double complex *S = A + M; /* after the test: an offset from NULL is undefined */
#if defined(MK_MUTATE) && MK_MUTATE == 715
    const double cj = 1; /* planted fault: the inverse without its conjugates */
#else
    const double cj = inverse ? -1 : 1; /* the inverse is the conjugate of the forward transform of the conjugate */
#endif
    mk_fftv_chirp_(A, a, p->w, n, cj, 1);
    memset(A + n, 0, sizeof *A * (M - n));
    mk_fftv_run_(p, A, S, 0);
    mk_fftv_chirp_(A, A, p->bh, M, 1, 1);
    mk_fftv_run_(p, A, S, 1);
    mk_fftv_chirp_(a, A, p->w, n, 1, cj);
    if (e) for (int i = 0; i < p->n; i++) a[i] = CMPLX(scalbn(creal(a[i]), e), scalbn(cimag(a[i]), e));
    free(A);
    return 0;
}
#endif
