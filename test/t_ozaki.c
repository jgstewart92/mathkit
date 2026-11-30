/* Exact products of independently truncated operands, final-exponent rounding, residue planes, slab and thread
   independence, limits of truncation, and refusals. The oracle uses base-65536 digits, not the CRT implementation. */
#include "../include/mk_ozaki.h"
#include "t.h"
#include <float.h>
#include <fenv.h>
#include <inttypes.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct { uint16_t v[16]; } exact;
static uint64_t fingerprint = UINT64_C(1469598103934665603);
static uint64_t bits(double x) { uint64_t u; memcpy(&u, &x, sizeof u); return u; }
static double from_bits(uint64_t u) { double x; memcpy(&x, &u, sizeof x); return x; }
static void digest(double x) { fingerprint ^= bits(x); fingerprint *= UINT64_C(1099511628211); }
static int cmp(const exact *a, const exact *b)
{
    for (int i = 15; i >= 0; --i) if (a->v[i] != b->v[i]) return a->v[i] > b->v[i] ? 1 : -1;
    return 0;
}
static void add(exact *a, const exact *b)
{
    uint32_t c = 0;
    for (int i = 0; i < 16; ++i) { c += (uint32_t)a->v[i] + b->v[i]; a->v[i] = (uint16_t)c; c >>= 16; }
}
static void sub(exact *a, const exact *b)
{
    uint32_t borrow = 0;
    for (int i = 0; i < 16; ++i) {
        uint32_t av = a->v[i], bv = (uint32_t)b->v[i] + borrow;
        a->v[i] = (uint16_t)(av - bv); borrow = av < bv;
    }
}
static void times(exact *a, unsigned b)
{
    uint32_t c = 0;
    for (int i = 0; i < 16; ++i) { c += (uint32_t)a->v[i] * b; a->v[i] = (uint16_t)c; c >>= 16; }
}
static exact product(uint64_t a, uint64_t b)
{
    exact z = {{0}};
    for (int i = 0; i < 4; ++i) {
        uint64_t carry = 0, av = (a >> (16 * i)) & UINT64_C(65535);
        for (int j = 0; j < 4; ++j) {
            uint64_t x = av * ((b >> (16 * j)) & UINT64_C(65535)) + z.v[i + j] + carry;
            z.v[i + j] = (uint16_t)x; carry = x >> 16;
        }
        z.v[i + 4] = (uint16_t)carry;
    }
    return z;
}
static int bit(const exact *x, int b) { return b >= 0 && b < 256 ? (x->v[b / 16] >> (b % 16)) & 1 : 0; }
static int high(const exact *x) { for (int b = 255; b >= 0; --b) if (bit(x, b)) return b; return -1; }
static double rounded(const exact *x, int negative, int scale)
{
    int h = high(x);
    if (h < 0) return 0.0;
    int e = h + scale, shift = e < -1022 ? -1074 - scale : h - 52;
    uint64_t q = 0;
    for (int b = 0; b < 53; ++b) if (bit(x, shift + b)) q |= UINT64_C(1) << b;
    int sticky = 0;
    for (int b = 0; b < shift - 1 && b < 256; ++b) sticky |= bit(x, b);
    if (bit(x, shift - 1) && (sticky || (q & 1))) ++q;
    uint64_t s = negative ? UINT64_C(1) << 63 : 0;
    if (e < -1022) return from_bits(s | q);
    if (q == (UINT64_C(1) << 53)) { q >>= 1; ++e; }
    if (e > 1023) return from_bits(s | UINT64_C(0x7ff0000000000000));
    return from_bits(s | (uint64_t)(e + 1023) << 52 | (q & UINT64_C(0xfffffffffffff)));
}
static int row_scale(const double *a, size_t n, size_t stride)
{
    double ma = 0;
    for (size_t k = 0; k < n; ++k) if (fabs(a[k * stride]) > ma) ma = fabs(a[k * stride]);
    if (ma == 0) return 0;
    int e; (void)frexp(ma, &e); return e - 53;
}
static int64_t integer(double x, int e) { return (int64_t)ldexp(x, -e); }
static double oracle(const double *a, size_t ast, const double *b, size_t bst, size_t k)
{
    int ae = row_scale(a, k, ast), be = row_scale(b, k, bst), sign = 0;
    exact z = {{0}};
    for (size_t h = 0; h < k; ++h) {
        int64_t av = integer(a[h * ast], ae), bv = integer(b[h * bst], be);
        int neg = (av < 0) != (bv < 0);
        exact p = product((uint64_t)(av < 0 ? -av : av), (uint64_t)(bv < 0 ? -bv : bv));
        if (neg == sign) add(&z, &p);
        else if (cmp(&z, &p) >= 0) sub(&z, &p);
        else { sub(&p, &z); z = p; sign = neg; }
    }
    return rounded(&z, sign, ae + be);
}
static unsigned gcd_(unsigned a, unsigned b) { while (b) { unsigned r = a % b; a = b; b = r; } return a; }
static int plan_valid(const mk_ozaki_plan *p, size_t requested)
{
    exact prod = {{1}};
    if (p->nmod < 1 || p->nmod > 32) return 0;
    unsigned radius = 0;
    for (int i = 0; i < p->nmod; ++i) {
        unsigned m = p->mod[i];
        if (m < 2 || m > 256) return 0;
        for (int j = 0; j < i; ++j) if (gcd_(m, p->mod[j]) != 1) return 0;
        if (m / 2 > radius) radius = m / 2;
        times(&prod, m);
    }
    size_t cap = (size_t)INT32_MAX / (radius * radius);
    uint64_t rec = 0;
    if (high(&prod) < 171) {
        for (int b = 0; b < 64; ++b) if (bit(&prod, 107 + b)) rec |= UINT64_C(1) << b;
        int low = 0; for (int b = 0; b < 107; ++b) low |= bit(&prod, b);
        if (!low && rec) --rec;
        if (rec < cap) cap = (size_t)rec;
    }
    return p->k_max == cap && requested <= cap;
}
typedef struct { size_t calls, max_k; int failed; } cb_state;
static int reverse_gemm(void *ctx, size_t m, size_t n, size_t k, const int8_t *a, size_t lda,
                        const int8_t *b, size_t ldb, int32_t *c, size_t ldc)
{
    cb_state *s = ctx;
    if (s) { ++s->calls; if (k > s->max_k) s->max_k = k; }
    for (size_t i = 0; i < m; ++i) for (size_t j = 0; j < n; ++j) {
        int64_t z = 0;
        for (size_t h = k; h > 0; --h) z += (int64_t)a[i * lda + h - 1] * b[(h - 1) * ldb + j];
        if (z < INT32_MIN || z > INT32_MAX) { if (s) s->failed = 1; return -1; }
        c[i * ldc + j] = (int32_t)z;
    }
    return 0;
}
static int fail_gemm(void *ctx, size_t m, size_t n, size_t k, const int8_t *a, size_t lda,
                     const int8_t *b, size_t ldb, int32_t *c, size_t ldc)
{
    (void)ctx; (void)m; (void)n; (void)k; (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    return -1;
}
static size_t case_diff(const mk_ozaki_plan *p, size_t m, size_t n, size_t k, const double *a, size_t lda,
                        const double *b, size_t ldb, size_t slab, mk_ozaki_gemm_fn fn, cb_state *ctx,
                        int check_native)
{
    const size_t ldc = n + 3;
    size_t bytes = mk_ozaki_work_size(p, m, n, k, slab), bad = 0;
    if (bytes == SIZE_MAX) return 1;
    void *w = malloc(bytes ? bytes : 1);
    double *c = malloc(m * ldc * sizeof *c);
    if (!w || !c) { free(w); free(c); return 1; }
    for (size_t i = 0; i < m * ldc; ++i) c[i] = 0x1p600;
    int rc = mk_ozaki_dgemm(p, m, n, k, a, lda, b, ldb, c, ldc, slab, fn, ctx, w, bytes);
    if (rc) bad = 1;
    else for (size_t i = 0; i < m; ++i) {
        for (size_t j = 0; j < n; ++j) {
            double expect = oracle(a + i * lda, 1, b + j, ldb, k);
            bad += bits(expect) != bits(c[i * ldc + j]); digest(c[i * ldc + j]);
            if (check_native) {
                double native = 0;
                long double aa = 0, bb = 0, ab = 0;
                for (size_t h = 0; h < k; ++h) {
                    double av = a[i * lda + h], bv = b[h * ldb + j];
                    native += av * bv; aa += fabsl((long double)av); bb += fabsl((long double)bv);
                    ab += fabsl((long double)av * (long double)bv);
                }
                int ae = row_scale(a + i * lda, k, 1), be = row_scale(b + j, k, ldb);
                long double da = ldexpl(1.0L, ae), db = ldexpl(1.0L, be), ku = (long double)k * 0x1p-53L;
                long double bound = da * bb + db * aa + (long double)k * da * db
                                  + (ku / (1 - ku)) * ab + 0x1p-53L * fabsl((long double)expect) + 0x1p-1074L;
                bad += fabsl((long double)c[i * ldc + j] - native) > bound * (1 + 0x1p-40L);
            }
        }
        for (size_t j = n; j < ldc; ++j) bad += c[i * ldc + j] != 0x1p600;
    }
    free(w); free(c); return bad;
}
static double normal(void)
{
    double u = (t_rand() + 1.0) * 0.5, v = (t_rand() + 1.0) * 0.5;
    if (u == 0) u = 0x1p-53;
    return sqrt(-2 * log(u)) * cos(2 * T_PI * v);
}
static void random_cases(const mk_ozaki_plan *p)
{
    const size_t shape[][3] = {{1,1,1}, {3,5,7}, {5,3,31}, {6,7,65}, {7,2,129}};
    for (int seed = 0; seed < 2; ++seed) {
        t_state = seed ? UINT64_C(0xb731db4c828e1103) : UINT64_C(0x14ecaa70191abc55);
        for (size_t sh = 0; sh < sizeof shape / sizeof shape[0]; ++sh) {
            size_t m = shape[sh][0], n = shape[sh][1], k = shape[sh][2], lda = k + 2, ldb = n + 3;
            double *a = malloc(m * lda * sizeof *a), *b = malloc(k * ldb * sizeof *b);
            if (!a || !b) { CHECK(0, "normal allocation"); free(a); free(b); return; }
            for (size_t z = 0; z < m * lda; ++z) a[z] = NAN;
            for (size_t z = 0; z < k * ldb; ++z) b[z] = NAN;
            for (size_t i = 0; i < m; ++i) for (size_t h = 0; h < k; ++h) a[i * lda + h] = normal();
            for (size_t h = 0; h < k; ++h) for (size_t j = 0; j < n; ++j) b[h * ldb + j] = normal();
            size_t bad = case_diff(p, m, n, k, a, lda, b, ldb, 0, NULL, NULL, 1);
            CHECK(bad == 0, "normal seed %d shape %zux%zux%zu: %zu mismatches, exact and FP64 bound", seed, m, k, n, bad);
            free(a); free(b);
        }
    }
}
static void scale_encode(const mk_ozaki_plan *p)
{
    double a[12] = {DBL_MAX, -0x1.123456789abcp700, DBL_TRUE_MIN, -1,
                    0, -0.0, 0, 0,
                    DBL_TRUE_MIN, -0x1.fffffffffffffp-1022, 0x1.123456789abcp-1022, -DBL_TRUE_MIN};
    int e[4] = {0}, ec[4] = {0};
    size_t bad = mk_ozaki_scales(3, 4, a, 4, 0, e) != 0;
    bad += mk_ozaki_scales(3, 4, a, 4, 1, ec) != 0;
    for (size_t i = 0; i < 3; ++i) bad += e[i] != row_scale(a + i * 4, 4, 1);
    for (size_t j = 0; j < 4; ++j) bad += ec[j] != row_scale(a + j, 3, 4);
    CHECK(bad == 0 && e[1] == 0, "row/column scales including zero vectors and finite exponent extremes: %zu wrong", bad);
    bad = 0;
    for (int by = 0; by < 2; ++by) for (int q = 0; q < p->nmod; ++q) {
        int8_t out[18]; memset(out, 77, sizeof out);
        int rc = mk_ozaki_encode(p, q, 3, 4, a, 4, by ? ec : e, by, out, 6);
        bad += rc != 0;
        if (rc) continue;
        int mod = (int)p->mod[q];
        for (size_t i = 0; i < 3; ++i) for (size_t j = 0; j < 4; ++j) {
            int64_t val = integer(a[i * 4 + j], by ? ec[j] : e[i]);
            int want = (int)(val % mod); if (want < 0) want += mod;
            if (want > (mod - 1) / 2) want -= mod;
            bad += out[i * 6 + j] != want;
            bad += out[i * 6 + j] < -mod / 2 || out[i * 6 + j] > (mod - 1) / 2;
        }
        for (size_t i = 0; i < 3; ++i) bad += out[i * 6 + 4] != 77 || out[i * 6 + 5] != 77;
    }
    CHECK(bad == 0, "balanced residue planes equal independent truncation and preserve padding: %zu wrong", bad);
}
static void known_cases(const mk_ozaki_plan *p)
{
    struct sample { const char *name; size_t k; double a[3], b[3]; uint64_t want; } cases[] = {
        {"tie to even lower", 2, {1, 0x1p-52}, {1, 0.5}, UINT64_C(0x3ff0000000000000)},
        {"tie to even upper", 2, {0x1.0000000000001p0, 0x1p-52}, {1, 0.5}, UINT64_C(0x3ff0000000000002)},
        {"sticky above tie", 3, {1, 0x1p-52, 0x1p-52}, {1, 0.5, 0x1p-52}, UINT64_C(0x3ff0000000000001)},
        {"subnormal one rounding", 1, {0x1.0000000000001p-511}, {0x1.0000000000004p-512}, UINT64_C(0x0008000000000003)},
        {"negative subnormal one rounding", 1, {-0x1.0000000000001p-511}, {0x1.0000000000004p-512}, UINT64_C(0x8008000000000003)},
        {"smallest subnormal", 1, {DBL_TRUE_MIN}, {1}, UINT64_C(1)},
        {"half subnormal ties to zero", 1, {DBL_TRUE_MIN}, {0.5}, UINT64_C(0)},
        {"negative half subnormal keeps sign", 1, {-DBL_TRUE_MIN}, {0.5}, UINT64_C(0x8000000000000000)},
        {"tiny negative product keeps sign", 1, {-DBL_TRUE_MIN}, {DBL_TRUE_MIN}, UINT64_C(0x8000000000000000)},
        {"subnormal tie to even upper", 1, {DBL_TRUE_MIN}, {1.5}, UINT64_C(2)},
        {"largest finite", 1, {DBL_MAX}, {1}, UINT64_C(0x7fefffffffffffff)},
        {"finite inputs overflow", 1, {DBL_MAX}, {2}, UINT64_C(0x7ff0000000000000)},
        {"negative finite inputs overflow", 1, {-DBL_MAX}, {2}, UINT64_C(0xfff0000000000000)},
        {"negative CRT representative", 1, {-0x1.abcdef0123456p0}, {1}, UINT64_C(0xbffabcdef0123456)},
        {"slab cancellation before rounding", 3, {0x1p52, 1, -0x1p52}, {0x1p52, 1, 0x1p52}, UINT64_C(0x3ff0000000000000)},
        {"exact cancellation positive zero", 2, {-DBL_MAX, DBL_MAX}, {DBL_MAX, DBL_MAX}, UINT64_C(0)}
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
        struct sample *s = cases + i;
        uint64_t ref = bits(oracle(s->a, 1, s->b, 1, s->k));
        size_t bad = ref != s->want;
        bad += case_diff(p, 1, 1, s->k, s->a, s->k, s->b, 1, 0, NULL, NULL, 0);
        bad += case_diff(p, 1, 1, s->k, s->a, s->k, s->b, 1, 1, NULL, NULL, 0);
        CHECK(bad == 0, "%s: oracle %016" PRIx64 ", want %016" PRIx64 ", %zu wrong", s->name, ref, s->want, bad);
    }
    double za[15] = {1, 2, 3, 4, 5, 0, -0.0, 0, 0, 0, -1, -2, -3, -4, -5};
    double zb[15] = {0, 1, -1, 0, 2, -2, 0, 3, -3, 0, 4, -4, 0, 5, -5};
    size_t bad = case_diff(p, 3, 3, 5, za, 5, zb, 3, 0, NULL, NULL, 0);
    CHECK(bad == 0, "zero row and column: %zu wrong", bad);
    double a[2] = {0x1p60, 1}, b[2] = {0, 1};
    double native = a[0] * b[0] + a[1] * b[1];
    bad = case_diff(p, 1, 1, 2, a, 2, b, 1, 0, NULL, NULL, 0);
    CHECK(bad == 0 && oracle(a, 1, b, 1, 2) == 0 && native == 1,
          "truncation across 2^60: exact truncated result 0, native %.17g, %zu wrong", native, bad);
}
static void separate_phases(const mk_ozaki_plan *p)
{
    enum { M = 3, N = 2, K = 5, AS = 8, BS = 4, DS = 5, PS = 17, CS = 4 };
    const double a[M * K] = {1, -2, 3, 0.5, -0.125, -4, 3, 2, 1, -1, 0, 0, 0, 0, 0};
    const double b[K * N] = {0x1p-520, 0x1p500, -0x1p-521, 0x1p499, 0x1p-522, -0x1p498,
                              0x1p-523, 0x1p497, -0x1p-524, 0x1p496};
    int ea[M], eb[N]; int8_t aa[M * AS], bb[K * BS]; int32_t d[32 * PS]; double c[M * CS];
    memset(d, 0, sizeof d);
    for (size_t i = 0; i < M * CS; ++i) c[i] = 19;
    size_t bad = mk_ozaki_scales(M,K,a,K,0,ea) != 0;
    bad += mk_ozaki_scales(K,N,b,N,1,eb) != 0;
    for (int q = 0; q < p->nmod; ++q) {
        bad += mk_ozaki_encode(p,q,M,K,a,K,ea,0,aa,AS) != 0;
        bad += mk_ozaki_encode(p,q,K,N,b,N,eb,1,bb,BS) != 0;
        bad += mk_ozaki_gemm_ref(NULL,M,N,K,aa,AS,bb,BS,d + q * PS,DS) != 0;
        for (size_t i = 0; i < M; ++i) for (size_t j = 0; j < N; ++j) {
            int64_t sum = 0;
            for (size_t h = 0; h < K; ++h) sum += (int64_t)aa[i * AS + h] * bb[h * BS + j];
            bad += d[q * PS + i * DS + j] != sum;
        }
    }
    bad += mk_ozaki_decode(p,M,N,d,PS,DS,ea,eb,c,CS) != 0;
    for (size_t i = 0; i < M; ++i) {
        for (size_t j = 0; j < N; ++j) { bad += bits(c[i * CS + j]) != bits(oracle(a + i * K,1,b + j,N,K)); digest(c[i * CS + j]); }
        for (size_t j = N; j < CS; ++j) bad += c[i * CS + j] != 19;
    }
    CHECK(bad == 0, "separate encode/GEMM/decode with padded channel, row and output strides: %zu wrong", bad);
    bad = mk_ozaki_decode(p,M,N,d,1,DS,ea,eb,c,CS) != -1;
    bad += mk_ozaki_decode(p,M,N,d,PS,1,ea,eb,c,CS) != -1;
    bad += mk_ozaki_decode(p,M,N,NULL,PS,DS,ea,eb,c,CS) != -1;
    bad += mk_ozaki_decode(p,M,N,d,PS,DS,NULL,eb,c,CS) != -1;
    bad += mk_ozaki_decode(p,M,N,d,PS,DS,ea,NULL,c,CS) != -1;
    bad += mk_ozaki_decode(p,M,N,d,PS,DS,ea,eb,c,1) != -1;
    bad += mk_ozaki_decode(p,M,N,d,SIZE_MAX,DS,ea,eb,c,CS) != -1;
    ea[0] = -2000; bad += mk_ozaki_decode(p,M,N,d,PS,DS,ea,eb,c,CS) != -1;
    CHECK(bad == 0, "decode stride, extent, exponent and pointer refusals: %zu wrong", bad);
}
static void cap_cases(const mk_ozaki_plan *p)
{
    for (size_t extra = 0; extra < 2; ++extra) {
        size_t k = p->k_max + extra;
        double *a = malloc(k * sizeof *a), *b = malloc(k * sizeof *b);
        if (!a || !b) { CHECK(0, "K cap allocation"); free(a); free(b); return; }
        for (size_t i = 0; i < k; ++i) {
            a[i] = (i % 5 == 0 ? -1.0 : 1.0) * (1.0 + (double)(i % 128) * 0x1p-52);
            b[i] = (i % 3 == 0 ? -1.0 : 1.0) * (1.0 + (double)(i % 61) * 0x1p-49);
        }
        cb_state cb = {0,0,0};
        size_t bad = case_diff(p, 1, 1, k, a, k, b, 1, 0, reverse_gemm, &cb, 0);
        bad += case_diff(p, 1, 1, k, a, k, b, 1, 0, NULL, NULL, 0);
        size_t want_calls = (size_t)p->nmod * (1 + extra);
        bad += cb.calls != want_calls || cb.max_k != p->k_max || cb.failed;
        CHECK(bad == 0, "K %zu, cap %zu: %zu callback planes (want %zu), %zu wrong", k, p->k_max, cb.calls, want_calls, bad);
        free(a); free(b);
    }
    size_t k = p->k_max;
    int8_t *a = malloc(k), *b = malloc(k); int32_t c = 0;
    if (!a || !b) { CHECK(0, "INT32 boundary allocation"); free(a); free(b); return; }
    memset(a, 119, k); memset(b, -119, k);
    int rc = mk_ozaki_gemm_ref(NULL,1,1,k,a,k,b,1,&c,1);
    CHECK(rc == 0 && (int64_t)c == -(int64_t)k * 119 * 119,
          "reference INT32 accumulation near its exact cap: %" PRId32 ", expected %" PRId64, c, -(int64_t)k * 119 * 119);
    free(a); free(b);
    mk_ozaki_plan small;
    rc = mk_ozaki_make_plan(&small,1);
    double x[31], y[31]; for (int i = 0; i < 31; ++i) { x[i] = 1 + (double)i * 0x1p-52; y[i] = i % 3 ? 1 : -1; }
    size_t bad = rc != 0;
    if (!rc) bad += case_diff(&small,1,1,31,x,31,y,1,0,NULL,NULL,0);
    CHECK(bad == 0, "14-channel plan automatically splits 31 terms at its cap: %zu wrong", bad);
}
static void independent_paths(const mk_ozaki_plan *p)
{
    enum { M = 17, N = 13, K = 37 };
    double a[M * K], b[K * N];
    t_state = UINT64_C(0x2d015c4837a7e6f3);
    for (int z = 0; z < M * K; ++z) a[z] = normal();
    for (int z = 0; z < K * N; ++z) b[z] = normal();
    int counts[3] = {1, 2, 1}, modes = 1;
#ifdef _OPENMP
    int saved = omp_get_max_threads(); counts[2] = saved; modes = 3;
    omp_set_dynamic(0);
#endif
    uint64_t first = 0;
    for (int t = 0; t < modes; ++t) {
#ifdef _OPENMP
        omp_set_num_threads(counts[t]);
#endif
        size_t bad = 0;
        uint64_t prior = fingerprint; fingerprint = UINT64_C(1469598103934665603);
        for (int path = 0; path < 2; ++path) for (int si = 0; si < 3; ++si) {
            size_t slabs[3] = {0, 1, 7}; cb_state cb = {0,0,0};
            bad += case_diff(p, M, N, K, a, K, b, N, slabs[si], path ? reverse_gemm : NULL, &cb, 0);
            if (path) bad += cb.calls != (size_t)p->nmod * (slabs[si] ? (K + slabs[si] - 1) / slabs[si] : 1) || cb.failed;
        }
        if (t == 0) first = fingerprint;
        bad += fingerprint != first;
        CHECK(bad == 0, "threads %d, forward/reverse callback and slabs 0/1/7: %zu wrong", counts[t], bad);
        fingerprint = prior;
    }
#ifdef _OPENMP
    omp_set_num_threads(saved);
#endif
    fingerprint ^= first;
}
static void refusals(const mk_ozaki_plan *p)
{
    double a[4] = {1,2,3,4}, b[4] = {4,3,2,1}, c[4] = {91,92,93,94};
    size_t bytes = mk_ozaki_work_size(p, 2, 2, 2, 0);
    void *w = bytes != SIZE_MAX ? malloc(bytes) : NULL;
    if (!w) { CHECK(0, "refusal workspace allocation"); return; }
    size_t bad = 0;
#define CALL(A, LA, B, LB, C, LC, S, F, W, Z) mk_ozaki_dgemm(p, 2, 2, 2, A, LA, B, LB, C, LC, S, F, NULL, W, Z)
    bad += CALL(a,2,b,2,c,2,0,NULL,NULL,bytes) != -1;
    bad += CALL(a,2,b,2,c,2,0,NULL,w,bytes-1) != -1;
    bad += CALL(a,1,b,2,c,2,0,NULL,w,bytes) != -1;
    bad += CALL(a,2,b,1,c,2,0,NULL,w,bytes) != -1;
    bad += CALL(a,2,b,2,c,1,0,NULL,w,bytes) != -1;
    bad += CALL(NULL,2,b,2,c,2,0,NULL,w,bytes) != -1;
    bad += CALL(a,2,NULL,2,c,2,0,NULL,w,bytes) != -1;
    bad += CALL(a,2,b,2,NULL,2,0,NULL,w,bytes) != -1;
    bad += CALL(a,2,b,2,c,2,p->k_max+1,NULL,w,bytes) != -1;
    bad += CALL(a,2,b,2,c,2,0,fail_gemm,w,bytes) != -1;
    for (int side = 0; side < 2; ++side) for (int kind = 0; kind < 3; ++kind) {
        double *v = side ? b : a, old = v[2]; v[2] = kind == 0 ? NAN : (kind == 1 ? INFINITY : -INFINITY);
        bad += CALL(a,2,b,2,c,2,0,NULL,w,bytes) != -1; v[2] = old;
    }
    for (int i = 0; i < 4; ++i) bad += c[i] != 91 + i;
    CHECK(bad == 0, "nonfinite, pointers, leading dimensions, workspace, slab and callback refusals leave output intact: %zu wrong", bad);
#undef CALL
    mk_ozaki_plan q; memset(&q, 0, sizeof q);
    bad = mk_ozaki_make_plan(NULL, 1) != -1;
    bad += mk_ozaki_make_plan(&q, 0) != -1;
    bad += mk_ozaki_make_plan(&q, SIZE_MAX) != -1;
    bad += mk_ozaki_work_size(p, SIZE_MAX, 2, 2, 0) != SIZE_MAX;
    bad += mk_ozaki_work_size(p, 2, SIZE_MAX, 2, 0) != SIZE_MAX;
    bad += mk_ozaki_dgemm(p, SIZE_MAX, 2, 2, a,2,b,2,c,2,0,NULL,NULL,w,bytes) != -1;
    bad += mk_ozaki_dgemm(p, 2,2,2,a,SIZE_MAX,b,2,c,2,0,NULL,NULL,w,bytes) != -1;
    bad += mk_ozaki_dgemm(&q, 2,2,2,a,2,b,2,c,2,0,NULL,NULL,w,bytes) != -1;
    CHECK(bad == 0, "invalid plans and overflowing dimensions refused: %zu wrong", bad);
    int e[2] = {0,0}; int8_t out[4] = {0};
    bad = mk_ozaki_scales(2,2,a,1,0,e) != -1;
    bad += mk_ozaki_scales(2,2,NULL,2,0,e) != -1;
    bad += mk_ozaki_scales(2,2,a,2,0,NULL) != -1;
    bad += mk_ozaki_encode(p,-1,2,2,a,2,e,0,out,2) != -1;
    bad += mk_ozaki_encode(p,p->nmod,2,2,a,2,e,0,out,2) != -1;
    bad += mk_ozaki_encode(p,0,2,2,a,2,e,0,out,1) != -1;
    bad += mk_ozaki_encode(p,0,2,2,a,2,e,0,NULL,2) != -1;
    e[0] = -2000; bad += mk_ozaki_encode(p,0,2,2,a,2,e,0,out,2) != -1;
    a[0] = NAN; bad += mk_ozaki_scales(2,2,a,2,0,e) != -1;
    e[0] = 0; bad += mk_ozaki_encode(p,0,2,2,a,2,e,0,out,2) != -1;
    CHECK(bad == 0, "scale and encode argument refusals: %zu wrong", bad);
    int empty_exp[3] = {-77,-78,-79};
    const size_t impossible = SIZE_MAX / sizeof(int) + 1;
    bad = mk_ozaki_scales(impossible,0,NULL,0,0,empty_exp) != -1;
    bad += mk_ozaki_scales(0,impossible,NULL,0,1,empty_exp) != -1;
    bad += empty_exp[0] != -77 || empty_exp[1] != -78 || empty_exp[2] != -79;
    CHECK(bad == 0, "empty-inner scales refuse impossible row/column exponent arrays without writes: %zu wrong", bad);
    bad = mk_ozaki_scales(2,0,NULL,0,0,empty_exp) != 0;
    bad += empty_exp[0] != 0 || empty_exp[1] != 0 || empty_exp[2] != -79;
    empty_exp[0] = -77; empty_exp[1] = -78;
    bad += mk_ozaki_scales(0,2,NULL,0,1,empty_exp) != 0;
    bad += empty_exp[0] != 0 || empty_exp[1] != 0 || empty_exp[2] != -79;
    CHECK(bad == 0, "ordinary empty-inner row/column scales set exactly two zero exponents: %zu wrong", bad);
    bad = mk_ozaki_dgemm(p,0,2,2,NULL,0,NULL,0,NULL,0,0,NULL,NULL,NULL,0) != 0;
    bad += mk_ozaki_dgemm(p,2,0,2,NULL,0,NULL,0,NULL,0,0,NULL,NULL,NULL,0) != 0;
    bad += mk_ozaki_dgemm(p,2,2,0,NULL,0,NULL,0,c,2,0,NULL,NULL,NULL,0) != 0;
    for (int i = 0; i < 4; ++i) bad += bits(c[i]) != 0;
    CHECK(bad == 0, "empty dimensions and zero K without workspace: %zu wrong", bad);
    free(w);
}
static void rounding_modes(const mk_ozaki_plan *p)
{
    double a = 0x1.0000000000001p-511, b = 0x1.0000000000004p-512, c = 0;
    size_t bytes = mk_ozaki_work_size(p, 1,1,1,0); void *w = malloc(bytes);
    if (!w) { CHECK(0, "rounding mode allocation"); return; }
    int old = fegetround(), modes[] = {FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO};
    size_t bad = 0;
    for (size_t i = 0; i < sizeof modes / sizeof modes[0]; ++i) {
        if (fesetround(modes[i])) { ++bad; continue; }
        int r = mk_ozaki_dgemm(p,1,1,1,&a,1,&b,1,&c,1,0,NULL,NULL,w,bytes);
        bad += r != 0 || bits(c) != UINT64_C(0x0008000000000003);
        bad += fegetround() != modes[i];
    }
    (void)fesetround(old);
    CHECK(bad == 0, "round-to-nearest-even output independent of and preserving four rounding modes: %zu wrong", bad);
    free(w);
}
int main(void)
{
    mk_ozaki_plan p;
    int rc = mk_ozaki_make_plan(&p, 16384);
    CHECK(rc == 0, "plan for K 16384 returns %d", rc);
    if (rc) return wrong;
    int valid = plan_valid(&p,16384) && p.nmod == 16 && p.k_max == 151647;
    CHECK(valid,
          "coprime 16-channel plan: cap %zu, exact CRT window and INT32 bound", p.k_max);
    if (!valid) return wrong;
    size_t bad = 0;
    const size_t ks[] = {1,10,11,2052,2053,151647,151648,248293,352973,508281,684785,825638,932068};
    for (size_t i = 0; i < sizeof ks / sizeof ks[0]; ++i) {
        mk_ozaki_plan q; int r = mk_ozaki_make_plan(&q,ks[i]);
        bad += r != 0; if (!r) bad += !plan_valid(&q,ks[i]);
    }
    CHECK(bad == 0, "plan range and exact caps across channel-count transitions: %zu wrong", bad);
    scale_encode(&p); random_cases(&p); known_cases(&p); separate_phases(&p); cap_cases(&p); independent_paths(&p);
    refusals(&p); rounding_modes(&p);
    printf("BITS ozaki %016" PRIx64 "\n", fingerprint);
    return wrong;
}
