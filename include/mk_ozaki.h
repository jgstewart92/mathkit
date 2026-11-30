/* mathkit: Ozaki scheme II, C = A B from exact INT8 products and a Chinese remainder reconstruction.
   Binary64, 53-bit truncated operands; header only, C23 (also C11 and C17).

   mk_ozaki_make_plan(p, k) chooses the fewest pairwise-coprime moduli <= 256 satisfying P > k 2^107,
   then the greatest k_max allowed by that window and INT32 accumulation. k must be 1..1109237.
   The plan is allocation-free and immutable after construction; share it between calls. The 16-channel plan
   has k_max 151647. The precomputed optima use exact subset dynamic programming, never floating logarithms.
   mk_ozaki_scales picks an unscale exponent per row (by_column=0) or column (1): ilogb(maxabs)+1-53,
   or 0 for an all-zero vector. Integer exponents can describe scales outside binary64's finite range.
   mk_ozaki_encode emits one row-major plane: trunc(x * 2^-exponent) modulo the channel's modulus,
   represented in [-floor(m/2), ceil(m/2)-1]. The conversion uses bits, so even subnormal inputs are exact.
   Keep scales chosen over the entire original row/column when encoding slabs. Scales/encode return -1 on
   bad dimensions, NaN/Inf, or an exponent outside [-1126,971] or too small for a 53-bit integer.

   mk_ozaki_gemm_ref is the plain-C INT8 x INT8 -> INT32 callback. It uses independent output tiles and
   mk_par.h's OpenMP switch. The caller guarantees every partial sum fits INT32 (k*r_a*r_b <= INT32_MAX
   suffices); no check scans the planes. A replacement callback has exactly the same row-major contract,
   finishes all writes before returning, and returns 0 on success. It receives ctx unchanged. A nonzero
   callback result fails the whole call. NULL selects the reference. No device backend is supplied here.
   mk_ozaki_decode reconstructs a single slab's channel-major INT32 planes, with ldplanes as their row
   stride and plane_stride between planes, then rounds with the supplied row/column unscale exponents.
   plane_stride covers a whole plane. Planes must be exact products of <=k_max encoded terms with those
   scales. The call allocates nothing; it returns -1 for bad shapes/pointers/exponents, with C unchanged.

   mk_ozaki_work_size(p,m,n,k,slab) gives bytes, SIZE_MAX on invalid dimensions/plan/slab or overflow.
   slab=0 means min(k,p->k_max); otherwise 1..p->k_max. mk_ozaki_dgemm uses the caller's malloc-aligned
   workspace, no hidden allocation. Bytes = mn*(sizeof(mk_ozaki_cell_)+sizeof(int32_t)) +
   (m+n)*sizeof(int) + (m+n)*min(k,slab_or_k_max). Plan storage is sizeof(mk_ozaki_plan).
   Input, output and workspace do not overlap. A/b/c extents must fit size_t, with leading dimensions at
   least their column counts. No input padding is read and no output padding is written. Empty m or n is
   a no-op; k=0 writes +0 and needs neither inputs nor workspace. All calls require a constructed plan.
   dgemm returns 0, or -1 for bad arguments, nonfinite input, insufficient workspace or callback failure;
   C is unchanged on -1. Caller must not modify a plan's fields or supply overlapping arrays.

   Row/column scales are fixed before splitting K. Every slab is reconstructed as a signed integer,
   added exactly, then the whole sum is rounded once directly into its final binary64 exponent, nearest
   even, including subnormals and overflow to infinity. An exact zero is +0; a negative value rounded to
   zero is -0. The rounding mode and thread count do not change this conversion. Requires IEEE binary64
   bit layout and exact-width integer types; do not build with fast-math or enable denormal flushing.
   This returns fl(A' B' * 2^(e_a+e_b)), not necessarily fl(A B): low bits more than 53 below the largest
   entry in a row/column are truncated. Before final rounding, the absolute truncation error is bounded
   by K*(max|A_i|*2^e_b + max|B_j|*2^e_a); cancellation can make relative error arbitrarily large.
   Extra operand bits and GPU kernels are not implemented. */
#ifndef MK_OZAKI_H
#define MK_OZAKI_H
#include "mk_par.h"
#include <float.h>
#include <limits.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

_Static_assert(sizeof(double) == 8 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 && DBL_MIN_EXP == -1021,
               "mk_ozaki requires IEEE binary64");
enum { MK_OZAKI_CHANNELS = 32, MK_OZAKI_LIMBS_ = 8 };
typedef struct { uint32_t v[MK_OZAKI_LIMBS_]; } mk_ozaki_uint_;
typedef struct {
    size_t k_max;
    int nmod;
    unsigned mod[MK_OZAKI_CHANNELS], inv[MK_OZAKI_CHANNELS];
    mk_ozaki_uint_ prefix[MK_OZAKI_CHANNELS], product;
    unsigned ready_;
} mk_ozaki_plan;
typedef int (*mk_ozaki_gemm_fn)(void *, size_t, size_t, size_t, const int8_t *, size_t,
                              const int8_t *, size_t, int32_t *, size_t);

static inline int mk_ozaki_cmp_(const mk_ozaki_uint_ *a, const mk_ozaki_uint_ *b)
{
    for (int i = MK_OZAKI_LIMBS_; i-- > 0;) if (a->v[i] != b->v[i]) return a->v[i] > b->v[i] ? 1 : -1;
    return 0;
}
static inline void mk_ozaki_add_(mk_ozaki_uint_ *a, const mk_ozaki_uint_ *b)
{
    uint64_t carry = 0;
    for (int i = 0; i < MK_OZAKI_LIMBS_; i++) {
        carry += (uint64_t)a->v[i] + b->v[i]; a->v[i] = (uint32_t)carry; carry >>= 32;
    }
}
static inline void mk_ozaki_sub_(mk_ozaki_uint_ *a, const mk_ozaki_uint_ *b)
{
    uint64_t borrow = 0;
    for (int i = 0; i < MK_OZAKI_LIMBS_; i++) {
        const uint64_t x = a->v[i], y = (uint64_t)b->v[i] + borrow;
        a->v[i] = (uint32_t)(x - y); borrow = x < y;
    }
}
static inline void mk_ozaki_mul_(mk_ozaki_uint_ *a, unsigned m)
{
    uint64_t carry = 0;
    for (int i = 0; i < MK_OZAKI_LIMBS_; i++) {
        carry += (uint64_t)a->v[i] * m; a->v[i] = (uint32_t)carry; carry >>= 32;
    }
}
static inline unsigned mk_ozaki_mod_(const mk_ozaki_uint_ *a, unsigned m)
{
    uint64_t r = 0;
    for (int i = MK_OZAKI_LIMBS_; i-- > 0;) r = ((r << 32) + a->v[i]) % m;
    return (unsigned)r;
}
static inline int mk_ozaki_high_(const mk_ozaki_uint_ *a)
{
    for (int i = MK_OZAKI_LIMBS_; i-- > 0;) if (a->v[i]) {
        uint32_t x = a->v[i]; int h = 0;
        while (x >>= 1) h++;
        return 32 * i + h;
    }
    return -1;
}
static inline int mk_ozaki_bit_(const mk_ozaki_uint_ *a, int i)
{
    return i >= 0 && i < 32 * MK_OZAKI_LIMBS_ ? (int)((a->v[i / 32] >> (i % 32)) & 1) : 0;
}
static inline int mk_ozaki_low_(const mk_ozaki_uint_ *a, int n)
{
    if (n > 32 * MK_OZAKI_LIMBS_) n = 32 * MK_OZAKI_LIMBS_;
    for (int i = 0; i < n / 32; i++) if (a->v[i]) return 1;
    return n > 0 && n % 32 && (a->v[n / 32] & ((UINT32_C(1) << (n % 32)) - 1));
}
static inline uint64_t mk_ozaki_bits_(double x) { uint64_t b; memcpy(&b, &x, sizeof b); return b; }
static inline double mk_ozaki_double_(uint64_t b) { double x; memcpy(&x, &b, sizeof x); return x; }

/* Pack after integer rounding: no floating intermediate, including at the normal/subnormal boundary. */
static inline double mk_ozaki_round_(const mk_ozaki_uint_ *a, int neg, int scale)
{
    const int h = mk_ozaki_high_(a);
    if (h < 0) return 0;
    int e = h + scale;
    uint64_t sign = neg ? UINT64_C(1) << 63 : 0;
    if (e > 1023) return mk_ozaki_double_(sign | UINT64_C(0x7ff0000000000000));
    const int shift = e < -1022 ? -1074 - scale : h - 52;
    uint64_t q = 0;
    for (int i = 0; i < 54; i++) if (mk_ozaki_bit_(a, shift + i)) q |= UINT64_C(1) << i;
    int sticky = mk_ozaki_low_(a, shift - 1);
#if defined(MK_MUTATE) && MK_MUTATE == 1018
    sticky = 0; /* planted fault: discard the sticky bits */
#endif
    int up = mk_ozaki_bit_(a, shift - 1) && (sticky || (q & 1));
#if defined(MK_MUTATE) && MK_MUTATE == 1017
    up = mk_ozaki_bit_(a, shift - 1); /* planted fault: ties away from zero */
#endif
    q += (unsigned)up;
#if defined(MK_MUTATE) && MK_MUTATE == 1020
    if (!q) sign = 0; /* planted fault: lose negative underflow's sign */
#endif
    if (e < -1022) return mk_ozaki_double_(sign | q);
    if (q == (UINT64_C(1) << 53)) { q >>= 1; e++; }
    if (e > 1023) return mk_ozaki_double_(sign | UINT64_C(0x7ff0000000000000));
    return mk_ozaki_double_(sign | ((uint64_t)(e + 1023) << 52) | (q & UINT64_C(0xfffffffffffff)));
}
static inline int mk_ozaki_valid_(const mk_ozaki_plan *p)
{
    return p && p->ready_ == UINT32_C(0x4f5a414b) && p->nmod > 0 && p->nmod <= MK_OZAKI_CHANNELS && p->k_max > 0;
}

static inline int mk_ozaki_make_plan(mk_ozaki_plan *p, size_t k)
{
    static const struct { int n; size_t cap; unsigned m[24]; } plans[] = {
        {14, 10, {247,253,217,235,249,254,211,223,227,229,233,239,241,251}},
        {15, 2052, {247,253,217,235,249,199,211,223,227,229,233,239,241,251,256}},
        {16, 151647, {221,209,217,235,236,237,191,193,197,199,211,223,227,229,233,239}},
        {17, 248292, {187,161,185,183,178,131,137,139,149,151,157,163,167,169,173,179,181}},
        {18, 352972, {153,133,155,148,97,101,103,107,109,113,127,131,137,139,143,149,151,157}},
        {19, 508280, {119,129,67,71,73,79,83,89,97,101,103,107,109,113,121,125,127,128,131}},
        {20, 684784, {95,92,111,47,53,59,61,67,71,73,79,83,89,91,97,101,103,107,109,113}},
        {21, 825637, {95,92,31,37,41,43,47,53,59,61,67,71,73,79,83,89,91,97,99,101,103}},
        {22, 932067, {85,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,81,83,88,89,91,97}},
        {24, 1109237, {11,13,17,19,23,25,29,31,37,41,43,47,49,53,59,61,64,67,71,73,79,81,83,89}}
    };
    if (!p) return -1;
    memset(p, 0, sizeof *p);
    if (!k) return -1;
    size_t s = 0;
    while (s < sizeof plans / sizeof plans[0] && k > plans[s].cap) s++;
    if (s == sizeof plans / sizeof plans[0]) return -1;
    p->nmod = plans[s].n; p->k_max = plans[s].cap;
    for (int i = 0; i < p->nmod; i++) p->mod[i] = plans[s].m[i];
#if defined(MK_MUTATE) && MK_MUTATE == 1010
    p->mod[1] = p->mod[0]; /* planted fault: not coprime */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 1011
    p->k_max++; /* planted fault: admit one too many terms */
#endif
    p->product.v[0] = 1;
    for (int i = 0; i < p->nmod; i++) {
        p->prefix[i] = p->product;
        const unsigned m = p->mod[i], r = mk_ozaki_mod_(&p->product, m);
        unsigned j = 1;
        while (j < m && (r * j) % m != 1) j++;
        p->inv[i] = j; mk_ozaki_mul_(&p->product, m);
    }
#if defined(MK_MUTATE) && MK_MUTATE == 1013
    p->inv[1] = (p->inv[1] + 1) % p->mod[1]; /* planted fault: wrong CRT constant */
#endif
    p->ready_ = UINT32_C(0x4f5a414b);
    return 0;
}

static inline int mk_ozaki_extent_(size_t r, size_t c, size_t ld, size_t bytes)
{
    if (!r || !c) return 1;
    return ld >= c && c <= SIZE_MAX / bytes && r - 1 <= (SIZE_MAX / bytes - c) / ld;
}
static inline int mk_ozaki_scales(size_t rows, size_t cols, const double *x, size_t ldx,
                                 int by_column, int *exps)
{
    if ((by_column != 0 && by_column != 1) || !mk_ozaki_extent_(rows, cols, ldx, sizeof(double))) return -1;
    const size_t n = by_column ? cols : rows, count = by_column ? rows : cols;
    if (n > SIZE_MAX / sizeof(int)) {
#if defined(MK_MUTATE) && MK_MUTATE == 1021
        return 0; /* planted fault: report success for an impossible exponent array */
#else
        return -1;
#endif
    }
    if (n && !exps) return -1;
    if (rows && cols && !x) return -1;
    for (size_t i = 0; i < n; i++) {
        uint64_t largest = 0;
        for (size_t j = 0; j < count; j++) {
            const uint64_t b = mk_ozaki_bits_(x[by_column ? j * ldx + i : i * ldx + j]) & UINT64_C(0x7fffffffffffffff);
            if (b >= UINT64_C(0x7ff0000000000000)) return -1;
            if (b > largest) largest = b;
        }
        int e = 0;
        if (largest) {
            const int be = (int)(largest >> 52);
            if (be) e = be - 1023 - 52;
            else { uint64_t v = largest; int h = 0; while (v >>= 1) h++; e = h - 1074 - 52; }
        }
#if defined(MK_MUTATE) && MK_MUTATE == 1015
        e++; /* planted fault: wrong row/column scale */
#endif
        exps[i] = e;
    }
    return 0;
}
static inline int mk_ozaki_integer_(double x, int scale, uint64_t *u, int *neg)
{
    const uint64_t b = mk_ozaki_bits_(x), be = (b >> 52) & 2047;
    if (be == 2047 || scale < -1126 || scale > 971) return -1;
    uint64_t v = b & UINT64_C(0xfffffffffffff);
    if (be) v |= UINT64_C(1) << 52;
    const int e = be ? (int)be - 1023 - 52 : -1074;
    const int d = e - scale;
    if (d >= 0) {
        if (v && (d >= 53 || v >= (UINT64_C(1) << (53 - d)))) return -1;
        v = v ? v << d : 0;
    } else v = d <= -64 ? 0 : v >> -d;
    *u = v; *neg = (int)(b >> 63);
    return 0;
}
static inline int mk_ozaki_encode(const mk_ozaki_plan *p, int channel, size_t rows, size_t cols,
                                 const double *x, size_t ldx, const int *exps, int by_column,
                                 int8_t *out, size_t ldout)
{
    if (!mk_ozaki_valid_(p) || channel < 0 || channel >= p->nmod || (by_column != 0 && by_column != 1) ||
        !mk_ozaki_extent_(rows, cols, ldx, sizeof(double)) || !mk_ozaki_extent_(rows, cols, ldout, sizeof(int8_t))) return -1;
    if (!rows || !cols) return 0;
    if (!x || !exps || !out) return -1;
    const unsigned m = p->mod[channel];
    for (size_t i = 0; i < rows; i++) for (size_t j = 0; j < cols; j++) {
        uint64_t u; int neg;
        if (mk_ozaki_integer_(x[i * ldx + j], exps[by_column ? j : i], &u, &neg)) return -1;
        unsigned r = (unsigned)(u % m);
        if (neg && r) r = m - r;
        int v = (int)r;
        if (r >= (m + 1) / 2) v -= (int)m;
#if defined(MK_MUTATE) && MK_MUTATE == 1012
        v = (int)r; /* planted fault: nonnegative rather than balanced residues */
        if (v > 127) v -= 256;
#endif
        out[i * ldout + j] = (int8_t)v;
    }
    return 0;
}

static inline int mk_ozaki_gemm_ref(void *ctx, size_t m, size_t n, size_t k, const int8_t *a, size_t lda,
                                   const int8_t *b, size_t ldb, int32_t *c, size_t ldc)
{
    (void)ctx;
    if (!mk_ozaki_extent_(m, k, lda, 1) || !mk_ozaki_extent_(k, n, ldb, 1) ||
        !mk_ozaki_extent_(m, n, ldc, sizeof(int32_t))) return -1;
    if (!m || !n) return 0;
    if (!c || (k && (!a || !b))) return -1;
    const size_t nt = n / 32 + (n % 32 != 0), tiles = m * nt;
    MK_OMP_(omp parallel for schedule(static) if(tiles > 1))
    for (size_t t = 0; t < tiles; t++) {
        const size_t i = t / nt, j0 = (t % nt) * 32, nj = n - j0 < 32 ? n - j0 : 32;
        int32_t s[32] = {0};
        for (size_t h = 0; h < k; h++) {
            const int32_t av = a[i * lda + h];
            for (size_t j = 0; j < nj; j++) s[j] += av * (int32_t)b[h * ldb + j0 + j];
        }
        for (size_t j = 0; j < nj; j++) c[i * ldc + j0 + j] = s[j];
    }
    return 0;
}

typedef struct { mk_ozaki_uint_ crt, sum; int neg; } mk_ozaki_cell_;
static inline size_t mk_ozaki_work_size(const mk_ozaki_plan *p, size_t m, size_t n, size_t k, size_t slab)
{
    if (!mk_ozaki_valid_(p) || slab > p->k_max) return SIZE_MAX;
    if (!m || !n || !k) return 0;
    if (!slab) slab = p->k_max;
    if (slab > k) slab = k;
    if (m > SIZE_MAX / n || m > SIZE_MAX - n) return SIZE_MAX;
    const size_t mn = m * n, both = m + n, unit = sizeof(mk_ozaki_cell_) + sizeof(int32_t);
    if (mn > SIZE_MAX / unit || slab > SIZE_MAX - sizeof(int)) return SIZE_MAX;
    const size_t first = mn * unit;
    if (both > (SIZE_MAX - first) / (slab + sizeof(int))) return SIZE_MAX;
    return first + both * (slab + sizeof(int));
}
/* Incremental CRT, x in [0, product_so_far). Prefix inverses are part of the immutable plan. */
static inline void mk_ozaki_crt_(mk_ozaki_uint_ *x, const mk_ozaki_plan *p, int channel, int32_t v)
{
    const unsigned m = p->mod[channel];
    int r = v % (int)m;
    if (r < 0) r += (int)m;
    const unsigned t = (((unsigned)r + m - mk_ozaki_mod_(x, m)) * p->inv[channel]) % m;
    mk_ozaki_uint_ term = p->prefix[channel]; mk_ozaki_mul_(&term, t); mk_ozaki_add_(x, &term);
}
static inline void mk_ozaki_accumulate_(mk_ozaki_cell_ *c, const mk_ozaki_plan *p)
{
    mk_ozaki_uint_ other = p->product;
    mk_ozaki_sub_(&other, &c->crt);
    int neg = mk_ozaki_cmp_(&c->crt, &other) > 0;
#if defined(MK_MUTATE) && MK_MUTATE == 1019
    neg = 0; /* planted fault: never take the signed representative */
#endif
    mk_ozaki_uint_ val = neg ? other : c->crt;
    if (c->neg == neg) mk_ozaki_add_(&c->sum, &val);
    else if (mk_ozaki_cmp_(&c->sum, &val) >= 0) mk_ozaki_sub_(&c->sum, &val);
    else { mk_ozaki_sub_(&val, &c->sum); c->sum = val; c->neg = neg; }
}
static inline int mk_ozaki_decode(const mk_ozaki_plan *p, size_t m, size_t n, const int32_t *planes,
                                  size_t plane_stride, size_t ldplanes, const int *ea, const int *eb,
                                  double *c, size_t ldc)
{
    if (!mk_ozaki_valid_(p) || !mk_ozaki_extent_(m, n, ldplanes, sizeof(int32_t)) ||
        !mk_ozaki_extent_(m, n, ldc, sizeof(double))) return -1;
    if (!m || !n) return 0;
    const size_t extent = (m - 1) * ldplanes + n;
    if (!planes || !ea || !eb || !c || plane_stride < extent ||
        (size_t)(p->nmod - 1) > (SIZE_MAX / sizeof(int32_t) - extent) / plane_stride) return -1;
    for (size_t i = 0; i < m; i++) if (ea[i] < -1126 || ea[i] > 971) return -1;
    for (size_t j = 0; j < n; j++) if (eb[j] < -1126 || eb[j] > 971) return -1;
    MK_OMP_(omp parallel for schedule(static) if(m > 1))
    for (size_t i = 0; i < m; i++) for (size_t j = 0; j < n; j++) {
        mk_ozaki_cell_ cell = {0};
        for (int q = 0; q < p->nmod; q++) mk_ozaki_crt_(&cell.crt, p, q, planes[(size_t)q * plane_stride + i * ldplanes + j]);
        mk_ozaki_accumulate_(&cell, p);
        double v = mk_ozaki_round_(&cell.sum, cell.neg, ea[i] + eb[j]);
#if defined(MK_MUTATE) && MK_MUTATE == 1014
        v = scalbn(mk_ozaki_round_(&cell.sum, cell.neg, 0), ea[i] + eb[j]); /* planted fault: double rounding */
#endif
        c[i * ldc + j] = v;
    }
    return 0;
}
static inline int mk_ozaki_dgemm(const mk_ozaki_plan *p, size_t m, size_t n, size_t k,
                                const double *a, size_t lda, const double *b, size_t ldb,
                                double *c, size_t ldc, size_t slab, mk_ozaki_gemm_fn gemm,
                                void *ctx, void *work, size_t bytes)
{
    const size_t need = mk_ozaki_work_size(p, m, n, k, slab);
    if (need == SIZE_MAX || !mk_ozaki_extent_(m, n, ldc, sizeof(double))) return -1;
    if (!m || !n) return 0;
    if (!c) return -1;
    if (!k) { for (size_t i = 0; i < m; i++) for (size_t j = 0; j < n; j++) c[i * ldc + j] = 0; return 0; }
    if (!a || !b || !work || bytes < need || (uintptr_t)work % _Alignof(mk_ozaki_cell_) ||
        !mk_ozaki_extent_(m, k, lda, sizeof(double)) || !mk_ozaki_extent_(k, n, ldb, sizeof(double))) return -1;
    if (!slab) slab = p->k_max;
    if (slab > k) slab = k;
    const size_t mn = m * n;
    mk_ozaki_cell_ *cells = (mk_ozaki_cell_ *)work;
    int32_t *d = (int32_t *)(cells + mn);
    int *ea = (int *)(d + mn), *eb = ea + m;
    int8_t *a8 = (int8_t *)(eb + n), *b8 = a8 + m * slab;
    if (mk_ozaki_scales(m, k, a, lda, 0, ea) || mk_ozaki_scales(k, n, b, ldb, 1, eb)) return -1;
    memset(cells, 0, mn * sizeof *cells);
    if (!gemm) gemm = mk_ozaki_gemm_ref;
    for (size_t start = 0; start < k;) {
        const size_t nk = k - start < slab ? k - start : slab;
        for (size_t i = 0; i < mn; i++) memset(&cells[i].crt, 0, sizeof cells[i].crt);
        for (int q = 0; q < p->nmod; q++) {
            if (mk_ozaki_encode(p, q, m, nk, a + start, lda, ea, 0, a8, nk) ||
                mk_ozaki_encode(p, q, nk, n, b + start * ldb, ldb, eb, 1, b8, n)) return -1;
            if (gemm(ctx, m, n, nk, a8, nk, b8, n, d, n)) return -1;
            MK_OMP_(omp parallel for schedule(static) if(mn > 4096))
            for (size_t i = 0; i < mn; i++) mk_ozaki_crt_(&cells[i].crt, p, q, d[i]);
        }
        MK_OMP_(omp parallel for schedule(static) if(mn > 4096))
        for (size_t i = 0; i < mn; i++) {
#if defined(MK_MUTATE) && MK_MUTATE == 1016
            /* planted fault: round each slab, then accumulate in double (stored in the sum's bytes). */
            double old; memcpy(&old, &cells[i].sum, sizeof old);
            memset(&cells[i].sum, 0, sizeof cells[i].sum); cells[i].neg = 0;
            mk_ozaki_accumulate_(&cells[i], p);
            old += mk_ozaki_round_(&cells[i].sum, cells[i].neg, ea[i / n] + eb[i % n]);
            memcpy(&cells[i].sum, &old, sizeof old);
#else
            mk_ozaki_accumulate_(&cells[i], p);
#endif
        }
        start += nk;
    }
    MK_OMP_(omp parallel for schedule(static) if(mn > 4096))
    for (size_t i = 0; i < mn; i++) {
        const int scale = ea[i / n] + eb[i % n];
        double value = mk_ozaki_round_(&cells[i].sum, cells[i].neg, scale);
#if defined(MK_MUTATE) && MK_MUTATE == 1014
        value = scalbn(mk_ozaki_round_(&cells[i].sum, cells[i].neg, 0), scale); /* planted fault: double rounding */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 1016
        memcpy(&value, &cells[i].sum, sizeof value);
#endif
        c[(i / n) * ldc + i % n] = value;
    }
    return 0;
}
#endif
