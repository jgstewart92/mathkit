/* mk_sobol.h: the first 8 points of the first two dimensions, worked by hand; the table's count and hash, its
   polynomials all the primitive ones of degree 1 to 13 (each register's period stepped), in order; the same points'
   bits on every machine (a hash); every point bit for bit against an independent form (the recurrence on the m_k, the
   points by their Gray codes) at indices to 2^63 in every dimension; the steps against points by index, from 0 and after
   a seek; each coordinate's 2^12 intervals one point each in all 1111 dimensions; the first two dimensions a
   (0, 12, 2)-net; the t-value from its definition (boxes counted) and, with it, the sums and the worst of the t-values
   of all two-dimensional projections of the first 10, 50, 250 and 1111 dimensions against those test/gen_sobol.c finds
   by another method; property A in every dimension count to 1111; a caller's table: the same rows and nine more of
   degree 14, and rows that share only the polynomials; the scramble: the same bits for a seed, independent of the
   dimension count, another one in each dimension, the nets kept, unbiased, and an error under plain Monte Carlo's;
   Genz's integrands against plain Monte Carlo; the radical inverse exact and correctly rounded, and past b^k > 2^53
   within (b + 1/2) 2^-53; a second scrambled replicate by free, init and scramble; every refusal. */
#include "../include/mk_sobol.h"
#include <stdbool.h>
#include <string.h>
#include "t.h"
__extension__ typedef unsigned __int128 u128;

/* the steps the shift register of x^s + (a's bits) + 1 takes back to its start: 2^s - 1 for a primitive polynomial, and
   then only */
static unsigned period(unsigned s, unsigned a)
{
    const unsigned taps = a << 1 | 1;
    unsigned x = 1, n = 0;
    do x = x >> 1 | (unsigned)__builtin_parity(x & taps) << (s - 1), n++;
    while (x != 1 && n < 1u << s);
    return n;
}

/* the independent form: m_k from the recurrence on the m's (Bratley and Fox 1988), v_k = m_k 2^(64 - k), point n the
   XOR over the bits of n's Gray code. ref[k][j], 64 direction numbers a dimension. */
static uint64_t (*ref)[MK_SOBOL_DIMS + 9];
static int ref_build(int dim, const unsigned *tab)
{
    ref = calloc(64, sizeof *ref);
    if (!ref) return -1;
    for (int k = 0; k < 64; k++) ref[k][0] = 1ULL << (63 - k);
    size_t at = 0;
    for (int j = 1; j < dim; j++) {
        const unsigned s = tab[at], a = tab[at + 1];
        uint64_t m[65] = {0};
        for (unsigned k = 1; k <= s; k++) m[k] = tab[at + 1 + k];
        for (unsigned k = s + 1; k <= 64; k++) {
            uint64_t t = m[k - s] ^ (m[k - s] << s);
            for (unsigned i = 1; i < s; i++)
                if ((a >> (s - 1 - i)) & 1) t ^= m[k - i] << i;
            m[k] = t;
        }
        for (int k = 1; k <= 64; k++) ref[k - 1][j] = m[k] << (64 - k);
        at += 2 + s;
    }
    return 0;
}
static double ref_coord(uint64_t n, int j)
{
    uint64_t g = n ^ (n >> 1), x = 0;
    for (int k = 0; k < 64; k++)
        if ((g >> k) & 1) x ^= ref[k][j];
    return (double)(x >> 11) * 0x1p-53;
}

static uint64_t t_u64(void) { (void)t_rand(); return t_state; }

/* the table as unsigned, for the independent form and as a caller's table, and nine rows more: the first primitive
   polynomials of degree 14 with random initial numbers */
static unsigned *tab_u(size_t *n)
{
    *n = MK_SOBOL_TAB_N_ + 9 * 16;
    unsigned *t = malloc(*n * sizeof *t);
    if (!t) return NULL;
    for (size_t i = 0; i < MK_SOBOL_TAB_N_; i++) t[i] = mk_sobol_num_(i);
    unsigned *p = t + MK_SOBOL_TAB_N_;
    for (unsigned a = 0; p < t + *n; a++) {
        if (period(14, a) != (1u << 14) - 1) continue;
        *p++ = 14, *p++ = a;
        for (int k = 0; k < 14; k++) *p++ = (unsigned)(t_u64() >> (64 - k - 1)) | 1;
    }
    return t;
}

/* the generator matrix's first m rows of dimension j, each an m-bit vector over the direction numbers 0..m-1 */
static void rows_of(const mk_sobol *s, int j, int m, uint32_t *R)
{
    for (int r = 0; r < m; r++) {
        uint32_t w = 0;
        for (int k = 0; k < m; k++) w |= (uint32_t)((s->v[(size_t)k * s->dim + j] >> (63 - r)) & 1) << k;
        R[r] = w;
    }
}
/* insert x into the basis (by leading bit); 1 if it was independent */
static int ins(uint32_t *B, uint32_t x, int m)
{
    for (int b = m - 1; b >= 0; b--) {
        if (!((x >> b) & 1)) continue;
        if (!B[b]) { B[b] = x; return 1; }
        x ^= B[b];
    }
    return 0;
}
/* the t-value of the projection on two dimensions of the first 2^m points (rows R1, R2 of their matrices) */
static int tval(const uint32_t *R1, const uint32_t *R2, int m)
{
    uint32_t B1[32] = {0};
    int f[33];
    for (int a = 0; a <= m; a++) {
        if (a) ins(B1, R1[a - 1], m);
        uint32_t B[32];
        memcpy(B, B1, sizeof B);
        int b = 0;
        while (a + b < m && ins(B, R2[b], m)) b++;
        f[a] = a + b;
    }
    int q = 0, lo = m;
    for (int qq = 0; qq <= m; qq++) {
        if (f[qq] < lo) lo = f[qq];
        if (lo >= qq) q = qq;
    }
    return m - q;
}

/* the same from the definition, the points' boxes counted (m at most 10) */
static int counted_t(const mk_sobol *s, int j, int k, int m)
{
    for (int q = m; q > 0; q--) {
        int good = 1;
        for (int a = 0; a <= q && good; a++) {
            unsigned short box[1 << 10] = {0};
            for (uint64_t n = 0; n < 1ULL << m; n++) {
                uint64_t x = 0, y = 0;
                for (int b = 0; b < m; b++)
                    if ((n >> b) & 1) x ^= s->v[(size_t)b * s->dim + j], y ^= s->v[(size_t)b * s->dim + k];
                box[(a ? x >> (64 - a) << (q - a) : 0) | (q - a ? y >> (64 - q + a) : 0)]++;
            }
            for (int i = 0; i < 1 << q; i++) good &= box[i] == 1 << (m - q);
        }
        if (good) return m - q;
    }
    return m;
}

/* the sum and the largest of the t-values at 2^m points of all pairs of the first D dimensions */
static long pair_t(const mk_sobol *s, int m, int D, int *worst)
{
    uint32_t (*R)[32] = malloc(sizeof *R * (size_t)D);
    long sum = 0;
    *worst = -1;
    if (!R) return -1;
    for (int j = 0; j < D; j++) rows_of(s, j, m, R[j]);
    for (int k = 1; k < D; k++)
        for (int j = 0; j < k; j++) {
            const int t = tval(R[j], R[k], m);
            sum += t;
            if (t > *worst) *worst = t;
        }
    free(R);
    return sum;
}

/* Genz's test integrands (Genz 1984) on [0, 1]^d with their exact integrals */
enum { G_OSC, G_PEAK, G_CORNER, G_GAUSS, G_CONT, G_DISC };
typedef struct { int fam, d; double a[64], u[64]; } genz;
static double genz_f(const genz *g, const double *x)
{
    double s = 0, p = 1;
    switch (g->fam) {
    case G_OSC: for (int i = 0; i < g->d; i++) s += g->a[i] * x[i]; return cos(2 * T_PI * g->u[0] + s);
    case G_PEAK: for (int i = 0; i < g->d; i++) p /= 1 / (g->a[i] * g->a[i]) + (x[i] - g->u[i]) * (x[i] - g->u[i]); return p;
    case G_CORNER: for (int i = 0; i < g->d; i++) s += g->a[i] * x[i]; return pow(1 + s, -(g->d + 1));
    case G_GAUSS: for (int i = 0; i < g->d; i++) s += g->a[i] * g->a[i] * (x[i] - g->u[i]) * (x[i] - g->u[i]); return exp(-s);
    case G_CONT: for (int i = 0; i < g->d; i++) s += g->a[i] * fabs(x[i] - g->u[i]); return exp(-s);
    default: if (x[0] > g->u[0] || (g->d > 1 && x[1] > g->u[1])) return 0;
        for (int i = 0; i < g->d; i++) s += g->a[i] * x[i];
        return exp(s);
    }
}
static double genz_exact(const genz *g)
{
    double p = 1;
    switch (g->fam) {
    case G_OSC: { /* Re(exp(i 2 pi u0) prod (exp(i a) - 1) / (i a)) */
        double re = cos(2 * T_PI * g->u[0]), im = sin(2 * T_PI * g->u[0]);
        for (int i = 0; i < g->d; i++) {
            const double a = g->a[i], fr = sin(a) / a, fi = (1 - cos(a)) / a, r2 = re * fr - im * fi;
            im = re * fi + im * fr, re = r2;
        }
        return re;
    }
    case G_PEAK: for (int i = 0; i < g->d; i++) p *= g->a[i] * (atan(g->a[i] * (1 - g->u[i])) + atan(g->a[i] * g->u[i])); return p;
    case G_CORNER: { /* inclusion and exclusion over the corners, for d up to about 8 */
        double s = 0, f = 1;
        for (int i = 1; i <= g->d; i++) f *= i * g->a[i - 1];
        for (unsigned c = 0; c < 1u << g->d; c++) {
            double t = 1;
            int k = 0;
            for (int i = 0; i < g->d; i++)
                if ((c >> i) & 1) t += g->a[i], k++;
            s += (k % 2 ? -1 : 1) / t;
        }
        return s / f;
    }
    case G_GAUSS: for (int i = 0; i < g->d; i++) p *= sqrt(T_PI) / (2 * g->a[i]) * (erf(g->a[i] * (1 - g->u[i])) + erf(g->a[i] * g->u[i])); return p;
    case G_CONT: for (int i = 0; i < g->d; i++) p *= (2 - exp(-g->a[i] * g->u[i]) - exp(-g->a[i] * (1 - g->u[i]))) / g->a[i]; return p;
    default: for (int i = 0; i < g->d; i++) p *= (exp(g->a[i] * (i < 2 ? g->u[i] : 1)) - 1) / g->a[i]; return p;
    }
}
/* the a's (MADE UP: random, then scaled to sum to h d^(1 - e) per family) and the u's random inside the cube */
static genz genz_make(int fam, int d)
{
    static const double h[6] = {9.0, 7.25, 1.85, 7.03, 20.4, 4.3}, ex[6] = {1, 2, 2, 1, 2, 1};
    genz g = {.fam = fam, .d = d};
    double s = 0;
    for (int i = 0; i < d; i++) g.a[i] = 0.5 + 0.5 * (0.5 + 0.5 * t_rand()), g.u[i] = 0.5 + 0.5 * t_rand() * 0.9, s += g.a[i];
    const double want = h[fam] / pow(d, ex[fam]) * d;
    for (int i = 0; i < d; i++) g.a[i] *= want / s;
    return g;
}

static void number_rows(void)
{
    /* dimension 1: v 1/2, 1/4, 1/8; dimension 2 (degree 1, m_1 = 1): m_k = 2 m_(k - 1) ^ m_(k - 1) = 1, 3, 5, so
       v 1/2, 3/4, 5/8; the Gray code's bits 0 1 0 2 0 1 0, one a step */
    static const double want[8][2] = {{0, 0}, {.5, .5}, {.75, .25}, {.25, .75}, {.375, .375}, {.875, .875}, {.625, .125}, {.125, .625}};
    mk_sobol s = {0};
    int ok = mk_sobol_init(&s, 2, NULL, 0) == 0, same = 0;
    for (int i = 0; ok && i < 8; i++) {
        double p[2] = {0};
        ok &= mk_sobol_next(&s, p) == 0;
        same += p[0] == want[i][0] && p[1] == want[i][1];
    }
    CHECK(ok && same == 8, "the first 8 points of dimensions 1 and 2 as worked by hand, exactly (%d of 8)", same);
    mk_sobol_free(&s);
    /* h = mix64(h ^ v) over the rows s, a, m_1..m_s in order */
    uint64_t h = 0;
    size_t rows = 0, at = 0;
    int odd = 1, prim = 1, order = 1, count[14] = {0};
    unsigned ls = 0, la = 0;
    while (at < MK_SOBOL_TAB_N_) {
        const unsigned deg = mk_sobol_num_(at), a = at + 1 < MK_SOBOL_TAB_N_ ? mk_sobol_num_(at + 1) : 0;
        for (unsigned i = 0; i < 2 + deg && at + i < MK_SOBOL_TAB_N_; i++) {
            const unsigned m = mk_sobol_num_(at + i);
            h = mk_mix64(h ^ m);
            if (i >= 2) odd &= (m & 1) && !(m >> (i - 1));
        }
        if (deg >= 1 && deg <= 13) count[deg]++, prim &= period(deg, a) == (1u << deg) - 1;
        else prim = 0;
        order &= rows == 0 || deg > ls || (deg == ls && a > la);
        ls = deg, la = a, at += 2 + deg, rows++;
    }
    CHECK(MK_SOBOL_TAB_N_ == 15443 && rows == 1110 && h == 0x27d54eb377391737ULL, "the table: %zu numbers in %zu rows (15443 in 1110), hash %016llx",
          (size_t)MK_SOBOL_TAB_N_, rows, (unsigned long long)h);
    static const int phi[14] = {0, 1, 1, 2, 2, 6, 6, 18, 16, 48, 60, 176, 144, 630}; /* phi(2^s - 1) / s */
    int all = 1;
    for (int d = 1; d <= 13; d++) all &= count[d] == phi[d];
    CHECK(odd && prim && order && all, "its polynomials: every primitive one of degree 1 to 13, each once, in rising order (1110, each register stepped round its period); every m_k odd and below 2^k");
    /* the points' bits: 64 indices to 2^53, every dimension */
    uint64_t hp = 0;
    double *p = malloc(sizeof(double) * MK_SOBOL_DIMS);
    ok = p && mk_sobol_init(&s, MK_SOBOL_DIMS, NULL, 0) == 0;
    for (int i = 0; ok && i < 64; i++) {
        ok &= mk_sobol_point(&s, i < 32 ? (uint64_t)i : mk_mix64((uint64_t)i) >> 11, p) == 0;
        for (int j = 0; j < MK_SOBOL_DIMS; j++) hp = mk_mix64(hp ^ (uint64_t)(p[j] * 0x1p53));
    }
    CHECK(ok && hp == 0x757d4c5f81b7454cULL, "64 points to index 2^53 in all 1111 dimensions: the same bits on every machine, hash %016llx", (unsigned long long)hp);
    free(p);
    if (ok) mk_sobol_free(&s);
}

static void independent_rows(void)
{
    size_t nt;
    unsigned *tab = tab_u(&nt);
    const int D = MK_SOBOL_DIMS;
    mk_sobol s = {0};
    int ok = tab && ref_build(D, tab) == 0 && mk_sobol_init(&s, D, NULL, 0) == 0;
    long bad = 0, cnt = 0;
    double *p = malloc(sizeof(double) * D);
    uint64_t idx[300];
    int ni = 0;
    for (int i = 0; i < 64; i++) idx[ni++] = (uint64_t)i;
    for (int k = 6; k < 64; k++) idx[ni++] = 1ULL << k, idx[ni++] = (1ULL << k) - 1, idx[ni++] = (1ULL << k) + 1;
    idx[ni++] = UINT64_MAX - 1;
    while (ni < 300) idx[ni++] = t_u64();
    for (int i = 0; ok && p && i < ni; i++) {
        if (idx[i] == UINT64_MAX) continue;
        ok &= mk_sobol_point(&s, idx[i], p) == 0;
        for (int j = 0; j < D; j++, cnt++) bad += p[j] != ref_coord(idx[i], j);
    }
    CHECK(ok && p && bad == 0 && cnt > 300000, "every point by index against the independent form: %ld coordinates, %ld differ (300 indices to 2^64 - 2, 1111 dimensions)", cnt, bad);
    /* steps from 0, and from a seek at large indices, against points by index */
    long sb = 0, sn = 0;
    double *q = malloc(sizeof(double) * D);
    if (ok && p && q) {
        mk_sobol_seek(&s, 0);
        for (uint64_t n = 0; n < 4096; n++) {
            ok &= mk_sobol_next(&s, p) == 0 && mk_sobol_point(&s, n, q) == 0;
            for (int j = 0; j < D; j++, sn++) sb += p[j] != q[j];
        }
        const uint64_t starts[4] = {1ULL << 40, (1ULL << 53) - 7, 0x9e3779b97f4a7c15ULL, UINT64_MAX - 300};
        for (int k = 0; k < 4; k++) {
            ok &= mk_sobol_seek(&s, starts[k]) == 0;
            for (uint64_t n = starts[k]; n < starts[k] + 200 && n != UINT64_MAX; n++) {
                ok &= mk_sobol_next(&s, p) == 0 && mk_sobol_point(&s, n, q) == 0;
                for (int j = 0; j < D; j += 37, sn++) sb += p[j] != q[j] || p[j] != ref_coord(n, j);
            }
        }
    }
    CHECK(ok && sn > 4000000 && sb == 0, "steps (Gray code) equal points by index: from 0 for 4096 points and after four seeks to 2^64 - 300 (%ld coordinates, %ld differ)", sn, sb);
    /* the last index: one point, then refused */
    double r1[4], r2[4] = {7, 7, 7, 7};
    mk_sobol s4 = {0};
    int okl = mk_sobol_init(&s4, 4, NULL, 0) == 0 && mk_sobol_seek(&s4, UINT64_MAX - 1) == 0 && mk_sobol_next(&s4, r1) == 0 &&
              mk_sobol_next(&s4, r2) == -1 && r2[0] == 7 && mk_sobol_seek(&s4, UINT64_MAX) == -1 &&
              mk_sobol_point(&s4, UINT64_MAX, r2) == -1 && r1[0] == ref_coord(UINT64_MAX - 1, 0) && r1[3] == ref_coord(UINT64_MAX - 1, 3);
    CHECK(okl, "index 2^64 - 2 is the last: written, then the next refused with its point untouched; seek and point refuse 2^64 - 1");
    mk_sobol_free(&s4);
    free(p), free(q), free(tab);
    if (ok) mk_sobol_free(&s);
}

static void net_rows(void)
{
    const int D = MK_SOBOL_DIMS, m = 12, N = 1 << m;
    mk_sobol s = {0};
    int ok = mk_sobol_init(&s, D, NULL, 0) == 0, bad1 = 0, zero = 1, inside = 1, dyadic = 1;
    unsigned short *hit = calloc((size_t)D * N, sizeof *hit);
    double *p = malloc(sizeof(double) * D);
    for (int n = 0; ok && hit && p && n < N; n++) {
        mk_sobol_next(&s, p);
        for (int j = 0; j < D; j++) {
            const double y = p[j] * N;
            if (n == 0) zero &= p[j] == 0;
            inside &= p[j] >= 0 && p[j] < 1;
            dyadic &= y == floor(y);
            if (y >= 0 && y < N) hit[(size_t)j * N + (int)y]++; /* else a count short: caught below */
        }
    }
    for (size_t i = 0; hit && i < (size_t)D * N; i++) bad1 += hit[i] != 1;
    CHECK(ok && hit && bad1 == 0 && zero && inside && dyadic, "the first 2^12 points: each coordinate of all 1111 one point in each of its 4096 intervals (%d not), point 0 the origin, every value k 2^-12 in [0, 1)", bad1);
    /* the first two dimensions: a (0, 12, 2)-net, every box 2^-a by 2^-(12 - a) one point */
    int badbox = 0;
    unsigned short *box = calloc(N, sizeof *box);
    for (int a = 0; ok && box && a <= m; a++) {
        memset(box, 0, sizeof *box * N);
        for (int n = 0; n < N; n++) {
            mk_sobol_point(&s, (uint64_t)n, p);
            if (p[0] >= 0 && p[0] < 1 && p[1] >= 0 && p[1] < 1) box[((int)(p[0] * (1 << a)) << (m - a)) + (int)(p[1] * (1 << (m - a)))]++;
        }
        for (int i = 0; i < N; i++) badbox += box[i] != 1;
    }
    CHECK(ok && box && badbox == 0, "dimensions 1 and 2: a (0, 12, 2)-net, each of 13 x 4096 boxes 2^-a by 2^-(12 - a) one point (%d not)", badbox);
    free(box), free(hit), free(p);
    /* t-values: tval against the definition on 24 pairs, then all pairs' against test/gen_sobol.c --stats */
    int tdef = 0;
    for (int i = 0; ok && i < 24; i++) {
        const int j = (int)(t_u64() % 60), k = 60 + (int)(t_u64() % 1000), mm = 4 + i % 5;
        uint32_t A[32], B[32];
        rows_of(&s, j, mm, A), rows_of(&s, k, mm, B);
        tdef += tval(A, B, mm) != counted_t(&s, j, k, mm);
    }
    CHECK(ok && tdef == 0, "the t-value of a pair by elimination is the one of its points' counted boxes (24 pairs, 2^4 to 2^8 points, %d differ)", tdef);
    static const struct { int D, m; long sum; int worst; } stat[] = {
        {10, 8, 69, 4},
        {10, 12, 93, 4},
        {10, 16, 91, 4},
        {50, 8, 2714, 7},
        {50, 12, 3177, 7},
        {50, 16, 3429, 7},
        {250, 8, 75741, 7},
        {250, 16, 104694, 10},
        {1111, 12, 1978736, 11},
    };
    for (size_t i = 0; ok && i < sizeof stat / sizeof stat[0]; i++) {
        int worst;
        const long sum = pair_t(&s, stat[i].m, stat[i].D, &worst), np = (long)stat[i].D * (stat[i].D - 1) / 2;
        CHECK(sum == stat[i].sum && worst == stat[i].worst, "t-values of the %ld pairs of the first %d dimensions at 2^%d points: mean %.4f, worst %d (want %.4f and %d, test/gen_sobol.c's)", np, stat[i].D, stat[i].m,
              (double)sum / (double)np, worst, (double)stat[i].sum / (double)np, stat[i].worst);
    }
    /* property A: the first 2^d points one in each of the 2^d half-cubes, for every d: the leading digits' matrix of d
       dimensions and d direction numbers nonsingular, so elimination meets no zero pivot and needs no exchange. Columns past 64 from the leading digits' own recurrence. */
    enum { W = MK_SOBOL_DIMS / 64 + 1 };
    uint64_t (*B)[W] = calloc(MK_SOBOL_DIMS, sizeof *B);
    int propA = ok && B != NULL;
    size_t at = 0;
    for (int j = 0; propA && j < D; j++) {
        const unsigned deg = j ? mk_sobol_num_(at) : 0, a = j ? mk_sobol_num_(at + 1) : 0;
        for (int k = 0; k < D; k++) {
            unsigned bit = k < 64 ? (unsigned)(s.v[(size_t)k * s.dim + j] >> 63) : 0;
            if (k >= 64 && j) {
                bit = (unsigned)(B[j][(k - (int)deg) / 64] >> ((k - (int)deg) % 64)) & 1;
                for (int i = 1; i < (int)deg; i++)
                    if ((a >> ((int)deg - 1 - i)) & 1) bit ^= (unsigned)(B[j][(k - i) / 64] >> ((k - i) % 64)) & 1;
            }
            B[j][k / 64] |= (uint64_t)bit << (k % 64);
        }
        if (j) at += 2 + deg;
    }
    int dA = 0;
    for (int d = 0; propA && d < D; d++) {
        for (int c = 0; c < d; c++)
            if ((B[d][c / 64] >> (c % 64)) & 1)
                for (int w = 0; w < W; w++) B[d][w] ^= B[c][w];
        propA = (int)((B[d][d / 64] >> (d % 64)) & 1), dA += propA;
    }
    free(B);
    CHECK(ok && propA, "property A in every dimension count to 1111: each matrix of leading digits nonsingular (to %d)", dA);
    if (ok) mk_sobol_free(&s);
}

static void table_rows(void)
{
    size_t nt;
    unsigned *tab = tab_u(&nt);
    mk_sobol a = {0}, b = {0};
    const int D = MK_SOBOL_DIMS + 9;
    int ok = tab && mk_sobol_init(&a, MK_SOBOL_DIMS, NULL, 0) == 0 && mk_sobol_init(&b, D, tab, nt) == 0, diff = 0, bad1 = 0;
    double *p = malloc(sizeof(double) * D), *q = malloc(sizeof(double) * D);
    const int N = 1 << 14;
    unsigned short *hit = calloc((size_t)9 * N, sizeof *hit);
    for (int n = 0; ok && p && q && hit && n < N; n++) {
        mk_sobol_next(&a, p), mk_sobol_next(&b, q);
        for (int j = 0; j < MK_SOBOL_DIMS; j++) diff += p[j] != q[j];
        for (int j = 0; j < 9; j++)
            if (q[MK_SOBOL_DIMS + j] >= 0 && q[MK_SOBOL_DIMS + j] < 1) hit[(size_t)j * N + (int)(q[MK_SOBOL_DIMS + j] * N)]++;
    }
    for (size_t i = 0; hit && i < (size_t)9 * N; i++) bad1 += hit[i] != 1;
    int worst = 0;
    if (ok) {
        uint32_t R0[32], R[32];
        for (int j = MK_SOBOL_DIMS; j < D; j++)
            for (int i = 0; i < j; i += 7) {
                rows_of(&b, i, 12, R0), rows_of(&b, j, 12, R);
                const int t = tval(R0, R, 12);
                if (t > worst) worst = t;
            }
    }
    CHECK(ok && diff == 0 && bad1 == 0 && worst < 12, "a caller's table (the kit's rows and nine more of degree 14): the first 1111 the same bits as the kit's, dimensions 1112-1120 one point in each of 2^14 intervals (%d not), t at m 12 against earlier ones at most %d", bad1, worst);
    free(p), free(q), free(hit);
    if (ok) mk_sobol_free(&a), mk_sobol_free(&b);
    /* a caller's rows take the place of the table's from dimension 2 on: 100 dimensions with the same polynomials and
       other numbers, against the independent form's recurrence on them */
    size_t at = 0;
    long other = 0, wrongn = 0;
    ok = tab != NULL;
    for (int j = 1; ok && j < 100; j++) {
        for (unsigned k = 1; k < tab[at]; k++) tab[at + 2 + k] ^= (unsigned)(t_u64() >> (64 - k)) << 1;
        at += 2 + tab[at];
    }
    free(ref), ref = NULL;
    ok = ok && ref_build(100, tab) == 0 && mk_sobol_init(&a, 100, NULL, 0) == 0 && mk_sobol_init(&b, 100, tab, at) == 0;
    for (int j = 0; ok && j < 100; j++)
        for (int k = 0; k < 64; k++) wrongn += b.v[(size_t)k * 100 + j] != ref[k][j], other += b.v[(size_t)k * 100 + j] != a.v[(size_t)k * 100 + j];
    CHECK(ok && wrongn == 0 && other > 5000, "a caller's table of 100 dimensions with numbers of its own: its direction numbers, not the kit's (%ld of 6400 wrong, %ld differ from the kit's)", wrongn, other);
    if (ok) mk_sobol_free(&a), mk_sobol_free(&b);
    /* refusals: each leaves the generator empty */
    unsigned bad[][5] = {{0, 0, 1, 1, 1}, {32, 0, 1, 1, 1}, {2, 2, 1, 1, 1}, {2, 1, 1, 2, 1}, {2, 1, 1, 5, 1}, {2, 1, 3, 1, 1}};
    const char *what[] = {"degree 0", "degree 32", "a 2 for degree 2", "m_2 even", "m_2 past 2^2", "m_1 past 2^1"};
    for (int i = 0; i < 6; i++) {
        mk_sobol r = {0};
        const int rc = mk_sobol_init(&r, 2, bad[i], 5);
        double x[2];
        CHECK(rc == -1 && !r.v && r.dim == 0 && mk_sobol_next(&r, x) == -1 && mk_sobol_point(&r, 0, x) == -1 && mk_sobol_seek(&r, 0) == -1 && mk_sobol_scramble(&r, 1) == -1,
              "refused: a row with %s, the generator left empty", what[i]);
        mk_sobol_free(&r);
    }
    mk_sobol r = {0};
    const unsigned ok2[] = {2, 1, 1, 3, 3, 1, 1, 3, 1};
    CHECK(mk_sobol_init(&r, 3, ok2, 8) == -1 && !r.v, "refused: a table one number short of its rows");
    CHECK(mk_sobol_init(&r, 4, ok2, 9) == -1 && !r.v, "refused: more dimensions than the rows given");
    CHECK(mk_sobol_init(&r, 3, ok2, 9) == 0 && r.v, "taken: the same rows complete");
    mk_sobol_free(&r);
    CHECK(mk_sobol_init(&r, 0, NULL, 0) == -1 && mk_sobol_init(&r, -3, NULL, 0) == -1 && mk_sobol_init(&r, MK_SOBOL_DIMS + 1, NULL, 0) == -1 && mk_sobol_init(NULL, 3, NULL, 0) == -1,
          "refused: 0, -3 and 1112 dimensions from the table, and no generator");
    CHECK(mk_sobol_next(NULL, NULL) == -1 && mk_sobol_point(NULL, 0, NULL) == -1 && mk_sobol_seek(NULL, 0) == -1 && mk_sobol_scramble(NULL, 0) == -1, "refused: every call without a generator");
    mk_sobol_free(NULL);
    free(tab);
}

static double mc_rmse(const genz *g, int N, int R, uint64_t seed)
{
    double s2 = 0, x[64];
    const double I = genz_exact(g);
    for (int r = 0; r < R; r++) {
        mk_rng rg;
        mk_rng_seed(&rg, seed, (uint64_t)r);
        double q = 0;
        for (int n = 0; n < N; n++) {
            for (int j = 0; j < g->d; j++) x[j] = mk_rng_u53(&rg);
            q += genz_f(g, x);
        }
        s2 += (q / N - I) * (q / N - I);
    }
    return sqrt(s2 / R);
}

static void scramble_rows(void)
{
    mk_sobol a = {0}, b = {0}, c = {0}, w = {0};
    const int D = 64, m = 12, N = 1 << m;
    int ok = mk_sobol_init(&a, D, NULL, 0) == 0 && mk_sobol_init(&b, D, NULL, 0) == 0 && mk_sobol_init(&c, 3, NULL, 0) == 0 && mk_sobol_init(&w, D, NULL, 0) == 0;
    ok &= mk_sobol_scramble(&a, 12345) == 0 && mk_sobol_scramble(&b, 12345) == 0 && mk_sobol_scramble(&c, 12345) == 0 && mk_sobol_scramble(&w, 54321) == 0;
    CHECK(ok && mk_sobol_scramble(&a, 1) == -1, "a second scramble refused");
    int same = 1, sub = 1, other = 0, bad1 = 0, zero0 = 0, low = 0;
    double p[64], q[64], r[64], u[64];
    unsigned short *hit = calloc((size_t)D * N, sizeof *hit);
    for (int n = 0; ok && hit && n < N; n++) {
        mk_sobol_next(&a, p), mk_sobol_next(&b, q), mk_sobol_next(&c, r), mk_sobol_next(&w, u);
        for (int j = 0; j < D; j++) {
            same &= p[j] == q[j], other += p[j] != u[j];
            if (j < 3) sub &= p[j] == r[j];
            if (n == 0) zero0 += p[j] == 0;
            low += fmod(p[j] * 0x1p32, 1) != 0;
            if (p[j] >= 0 && p[j] < 1) hit[(size_t)j * N + (int)(p[j] * N)]++;
        }
    }
    for (size_t i = 0; hit && i < (size_t)D * N; i++) bad1 += hit[i] != 1;
    CHECK(ok && same && sub && other > D * N - 10, "scrambled: one seed the same bits, also with 3 dimensions in place of 64; another seed other points (%d of %d differ)", other, D * N);
    CHECK(ok && bad1 == 0 && zero0 == 0 && low > D * N / 2, "scrambled: each coordinate of 64 still one point in each of 4096 intervals (%d not), point 0 off the origin, digits past 2^-32 filled (%d of %d)", bad1, low, D * N);
    free(hit);
    /* one scramble a dimension: no two of the 64 share a shift, and dimension 1's and 2's matrices differ where the
       plain ones agree (v_1 = 1/2 in both) */
    int shared = 0;
    for (int j = 0; ok && j < D; j++)
        for (int k = 0; k < j; k++) shared += a.e[j] == a.e[k] || a.v[j] == a.v[k];
    CHECK(ok && shared == 0, "scrambled: every dimension by a draw of its own (%d of 2016 pairs share a shift or a first direction number)", shared);
    /* the scramble keeps each projection's t-value, and the (0, m, 2)-net of the first two dimensions */
    mk_sobol z = {0};
    int tdiff = 0, badbox = 0;
    if (ok && mk_sobol_init(&z, 20, NULL, 0) == 0) {
        uint32_t A1[32], A2[32], B1[32], B2[32];
        for (int k = 1; k < 20; k++)
            for (int j = 0; j < k; j++) {
                rows_of(&z, j, 10, A1), rows_of(&z, k, 10, A2), rows_of(&a, j, 10, B1), rows_of(&a, k, 10, B2);
                tdiff += tval(A1, A2, 10) != tval(B1, B2, 10);
            }
        unsigned short box[1 << 10];
        for (int aa = 0; aa <= 10; aa++) {
            memset(box, 0, sizeof box);
            for (int n = 0; n < 1 << 10; n++) {
                mk_sobol_point(&a, (uint64_t)n, p);
                if (p[0] >= 0 && p[0] < 1 && p[1] >= 0 && p[1] < 1) box[((int)(p[0] * (1 << aa)) << (10 - aa)) + (int)(p[1] * (1 << (10 - aa)))]++;
            }
            for (int i = 0; i < 1 << 10; i++) badbox += box[i] != 1;
        }
        mk_sobol_free(&z);
    }
    CHECK(ok && tdiff == 0 && badbox == 0, "scrambled: the t-values of the 190 pairs of the first 20 dimensions at m 10 unchanged (%d differ), the first two still a (0, 10, 2)-net (%d boxes off)", tdiff, badbox);
    /* seek and point on a scrambled generator */
    int sk = 1;
    for (uint64_t n = 1000; ok && n < 1100; n++) {
        mk_sobol_point(&a, n, p);
        mk_sobol_seek(&b, n), mk_sobol_next(&b, q);
        for (int j = 0; j < D; j++) sk &= p[j] == q[j];
    }
    CHECK(ok && sk, "scrambled: seek then a step gives the point by index");
    if (ok) mk_sobol_free(&a), mk_sobol_free(&b), mk_sobol_free(&c), mk_sobol_free(&w);
    /* unbiased, and under plain Monte Carlo: 64 scrambles of 2^10 points, d 5, Genz's product peak and Gaussian */
    for (int fam = G_PEAK; fam <= G_GAUSS; fam += 2) {
        const genz g = genz_make(fam, 5);
        const double I = genz_exact(&g);
        const int R = 64, NN = 1 << 10;
        double mean = 0, s2 = 0, x[5];
        int okr = 1;
        for (int rr = 0; rr < R; rr++) {
            mk_sobol t = {0};
            okr &= mk_sobol_init(&t, 5, NULL, 0) == 0 && mk_sobol_scramble(&t, 1000 + (uint64_t)rr) == 0;
            double Q = 0;
            for (int n = 0; okr && n < NN; n++) mk_sobol_next(&t, x), Q += genz_f(&g, x);
            Q /= NN, mean += Q, s2 += (Q - I) * (Q - I);
            mk_sobol_free(&t);
        }
        mean /= R;
        const double rmse = sqrt(s2 / R), mc = mc_rmse(&g, NN, R, 77);
        CHECK(okr && fabs(mean - I) < 4 * rmse / sqrt(R) && rmse < mc / 8, "scrambled, Genz %s d 5: mean of 64 scrambles %.3e off (4 standard errors %.1e), error %.2e against plain Monte Carlo's %.2e", fam == G_PEAK ? "product peak" : "Gaussian",
              fabs(mean - I), 4 * rmse / sqrt(R), rmse, mc);
    }
}

static void genz_rows(void)
{
    /* the exact integrals, against the product rule of the one-dimensional factors where they have one */
    const genz g2 = genz_make(G_PEAK, 2);
    mk_sobol s = {0};
    int ok = mk_sobol_init(&s, 8, NULL, 0) == 0;
    const char *name[6] = {"oscillatory", "product peak", "corner peak", "Gaussian", "continuous", "discontinuous"};
    for (int fam = 0; ok && fam < 6; fam++) {
        const genz g = genz_make(fam, 4);
        const double I = genz_exact(&g);
        const int N = 1 << 14;
        double x[8], Q = 0;
        mk_sobol_seek(&s, 0);
        for (int n = 0; n < N; n++) mk_sobol_next(&s, x), Q += genz_f(&g, x);
        const double e = fabs(Q / N - I), mc = mc_rmse(&g, N, 16, 99);
        const double ratio = fam >= G_CONT ? 2 : 10;
        CHECK(e < mc / ratio, "Genz %s d 4, 2^14 points: error %.2e, plain Monte Carlo's %.2e (want under 1/%g of it)", name[fam], e, mc, ratio);
    }
    (void)g2;
    if (ok) mk_sobol_free(&s);
}

static void radinv_rows(void)
{
    int rev = 1, small = 1, cr = 1;
    for (int i = 0; i < 1 << 16; i++) {
        const uint32_t n = i < 64 ? (uint32_t)i : (uint32_t)t_u64();
        uint32_t bits = n; /* the bit reversal of 32 bits, the Hammersley form */
        bits = (bits << 16) | (bits >> 16), bits = ((bits & 0x55555555u) << 1) | ((bits & 0xAAAAAAAAu) >> 1);
        bits = ((bits & 0x33333333u) << 2) | ((bits & 0xCCCCCCCCu) >> 2), bits = ((bits & 0x0F0F0F0Fu) << 4) | ((bits & 0xF0F0F0F0u) >> 4);
        bits = ((bits & 0x00FF00FFu) << 8) | ((bits & 0xFF00FF00u) >> 8);
        rev &= mk_radinv(n, 2) == bits * 0x1p-32;
    }
    CHECK(rev, "mk_radinv base 2: the 32-bit reversal times 2^-32, bit for bit (65536 indices)");
    static const int num[9] = {1, 2, 1, 4, 7, 2, 5, 8, 1}, dn[9] = {3, 3, 9, 9, 9, 9, 9, 9, 27};
    for (int n = 1; n <= 9; n++) small &= mk_radinv((uint64_t)n, 3) == (double)num[n - 1] / dn[n - 1];
    CHECK(small, "mk_radinv base 3: 1/3, 2/3, 1/9, 4/9, 7/9, 2/9, 5/9, 8/9, 1/27 for 1..9");
    static const unsigned primes[] = {2, 3, 5, 7, 11, 13, 101, 997, 7919, 65521, 1048573};
    for (int k = 0; k < 11; k++)
        for (int i = 0; i < 20000; i++) {
            const uint64_t n = i < 100 ? (uint64_t)i : (uint32_t)t_u64();
            /* the exact value nu / de, a digit at a time, in 128 bits */
            u128 nu = 0, de = 1;
            for (uint64_t t = n; t; t /= primes[k]) nu = nu * primes[k] + t % primes[k], de *= primes[k];
            const double got = mk_radinv(n, primes[k]);
            /* correctly rounded: got = M 2^(e - 53) and |got - nu / de| <= 2^(e - 54), as |2 M de - nu 2^(54 - e)| <= de */
            int e = 0;
            const double f = frexp(got, &e);
            const u128 M = (u128)ldexp(f, 53), L = 2 * M * de, Rr = nu << (54 - e);
            cr &= got >= 0 && got < 1 && (got == 0 ? nu == 0 : (L > Rr ? L - Rr : Rr - L) <= de);
        }
    CHECK(cr, "mk_radinv: correctly rounded for 11 bases from 2 to 1048573, 20000 indices each below 2^32, in [0, 1)");
    CHECK(isnan(mk_radinv(5, 1)) && isnan(mk_radinv(5, 0)) && mk_radinv(0, 7) == 0, "mk_radinv: base 0 and 1 NaN, index 0 is 0");
    /* past 2^53 / b: the leading digits left off, within b 2^-53 of the exact value */
    u128 nu = 0, de = 1;
    for (uint64_t t = UINT64_MAX; t; t /= 3) nu = nu * 3 + t % 3, de *= 3;
    const double big = mk_radinv(UINT64_MAX, 3);
    const long double ex = (long double)nu / (long double)de;
    CHECK(big >= 0 && big < 1 && fabsl(big - ex) <= 3 * 0x1p-53L, "mk_radinv: 2^64 - 1 in base 3 within 3 2^-53 of the exact value (%.3Le)", fabsl(big - ex));
    /* each side of the limit, at b^k - 1, b^k and b^k + 1 to 2^64 for 8 bases: correctly rounded while the index's
       digits fit (b^k <= 2^53 for the k digits), else within (b + 1/2) 2^-53 of the exact value */
    static const unsigned bases[] = {2, 3, 5, 7, 13, 1048573, 100000007, 4294967291u};
    int in = 0, past = 0, okin = 1, okpast = 1;
    long double worst = 0;
    for (int k = 0; k < 8; k++) {
        const unsigned b = bases[k];
        for (uint64_t pw = 1;; pw *= b) {
            for (int j = -1; j <= 1; j++) {
                const uint64_t n = pw + (uint64_t)(int64_t)j;
                u128 nu2 = 0, de2 = 1;
                for (uint64_t t = n; t; t /= b) nu2 = nu2 * b + t % b, de2 *= b;
                const double got = mk_radinv(n, b);
                if (de2 <= (u128)1 << 53) {
                    int e = 0;
                    const double f = frexp(got, &e);
                    const u128 M = (u128)ldexp(f, 53), L = 2 * M * de2, Rr = nu2 << (54 - e);
                    okin &= got >= 0 && got < 1 && (got == 0 ? nu2 == 0 : (L > Rr ? L - Rr : Rr - L) <= de2), in++;
                } else {
                    const long double d = fabsl(got - (long double)nu2 / (long double)de2) / (b * 0x1p-53L);
                    okpast &= got >= 0 && got < 1 && d < 1 + 0x1p-1L / b, past++, worst = fmaxl(worst, d);
                }
            }
            if (pw > UINT64_MAX / b) break;
        }
    }
    CHECK(okin && okpast && in == 440 && past == 112 && mk_radinv((uint64_t)1 << 53, 2) == 0 && mk_radinv(((uint64_t)1 << 53) - 1, 2) == 1 - 0x1p-53,
          "mk_radinv at b^k - 1, b^k, b^k + 1 for 8 bases to 2^32 - 5: correctly rounded at the %d with b^k <= 2^53, the other %d within (b + 1/2) 2^-53 (at most %.3Lf b 2^-53); 2^53 - 1 in base 2 is 1 - 2^-53, 2^53 is 0 (the digit worth 2^-54 left off)", in, past, worst);
}

/* another scrambled replicate, as the header says: free, init, scramble with the new seed, the same bits as a fresh
   generator's; init on a live generator keeps nothing of it (its arrays, still allocated, are the caller's: freed here
   by hand, which would be a double free had init freed them) */
static void replicate_rows(void)
{
    enum { D = MK_SOBOL_DIMS };
    mk_sobol a, b;
    double *x = malloc(sizeof(double) * D), *y = malloc(sizeof(double) * D);
    int ok = x && y && mk_sobol_init(&a, D, NULL, 0) == 0 && mk_sobol_scramble(&a, 12) == 0 && mk_sobol_scramble(&a, 42) == -1;
    if (ok) mk_sobol_free(&a);
    ok &= ok && !a.v && mk_sobol_init(&a, D, NULL, 0) == 0 && mk_sobol_scramble(&a, 42) == 0;
    ok &= ok && mk_sobol_init(&b, D, NULL, 0) == 0 && mk_sobol_scramble(&b, 42) == 0;
    static const uint64_t at[] = {0, 1, 2, 3, 61, 4095, (uint64_t)1 << 40, UINT64_MAX - 2};
    int same = ok, kept = 0;
    for (int i = 0; ok && i < 8; i++) same &= mk_sobol_point(&a, at[i], x) == 0 && mk_sobol_point(&b, at[i], y) == 0 && !memcmp(x, y, sizeof(double) * D);
    if (ok) {
        uint64_t *old = a.v;
        kept = mk_sobol_init(&a, D, NULL, 0) == 0 && a.v && a.v != old && !a.scrambled;
        free(old);
        kept &= mk_sobol_scramble(&a, 42) == 0;
        for (int i = 0; kept && i < 8; i++) kept &= mk_sobol_point(&a, at[i], x) == 0 && mk_sobol_point(&b, at[i], y) == 0 && !memcmp(x, y, sizeof(double) * D);
        mk_sobol_free(&a), mk_sobol_free(&b);
    }
    CHECK(ok && same && kept, "a second scrambled replicate in %d dimensions: free, init, scramble gives a fresh generator's points with that seed bit for bit; init on the live one makes new arrays and leaves the old (freed here, not by init)", D);
    free(x), free(y);
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void scrambled_point_rows(void)
{
    mk_sobol sob;
    int ok = !mk_sobol_init(&sob, 65, NULL, 0) && !mk_sobol_scramble(&sob, 42);
    double p[65], q[65];
    for (uint64_t k = 0; ok && k < 257; k++) ok &= !mk_sobol_next(&sob, p) && !mk_sobol_point(&sob, k, q) && !memcmp(p, q, sizeof p);
    CHECK(ok, "scrambled, 65 dimensions: mk_sobol_next and mk_sobol_point give the same 257 points bit for bit");
    mk_sobol_free(&sob);
}
int main(void)
{
    number_rows();
    independent_rows();
    net_rows();
    table_rows();
    scramble_rows();
    genz_rows();
    radinv_rows();
    replicate_rows();
    free(ref);
    scrambled_point_rows();
    return wrong;
}
