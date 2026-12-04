/* The direction numbers of mk_sobol.h: every primitive polynomial over GF(2) of degree 1 to 13 in rising order (by
   degree, then by the integer of its middle coefficients, highest first) for dimensions 2 to 1111, and initial numbers
   from a search that starts from mk_rng draws of SEED.

   The measure. Dimension d is chosen after 1 .. d - 1 and fixed. Its cost is a sum over the pairs (i, d), i < d, of
   w(i, d) S2(i, d), S2 the sum over m = 2 .. 18 of 2^t(m), t(m) the t-value of the pair's first 2^m points: the
   variance of a scrambled net can exceed that of independent points by a factor which grows as 2^t. w(i, d) =
   1/i + 1/(d - i) + 4/d, in units of 2^-16, rounded down term by term: low dimensions, neighbors in the order, and
   every pair alike. To dimension 37 (degree 7) the triples (i, j, d) count as much as the pairs: the mean over them of
   S3, the same sum over m = 2 .. 18 for three dimensions, times the sum of the pairs' weights. The weights, the ranges of m and the limits below are MADE UP. A candidate must
   keep property A (Sobol 1976: the first 2^d points one in each half-cube [0, 1/2) or [1/2, 1) of d dimensions, for
   every d) and leave it possible for the next dimension.
   The search. Dimensions 2 to 13 (degree at most 5) together: every choice of each, the BEAM best chains kept a
   dimension, by the sum of their costs. 14 to 37 (degrees 6 and 7): every choice, the cheapest, the first of equals.
   From 38: EFFORT / d times the best of RANDOM draws, then CLIMB rounds of LOT changes of 1 to 3 bits, a round's best
   kept if it is cheaper. All sums are integers and no choice depends on the threads: the same numbers everywhere.

   gen_sobol --search STATE [LAST]  the search to dimension LAST, a row a dimension appended to STATE (continues one)
   gen_sobol --block [STATE]        the header's block from a finished STATE, or from the header's own numbers
   gen_sobol --check                the header's own table: its polynomials, the t-values against counted boxes,
                                    dimensions 14 to 19 and 300 searched again; 0 if all agree (about 30 s)
   gen_sobol --check-all            the same and dimensions 2 to 13, searched together again (about 6 CPU minutes more)
   gen_sobol --stats                t-values of the header's table */
#include "../include/mk_sobol.h"
#include <stdio.h>
#include <string.h>

#ifdef _OPENMP
#define PRAGMA(x) _Pragma(#x)
#else
#define PRAGMA(x)
#endif

enum { DIMS = MK_SOBOL_DIMS, DEG = 13, M2 = 18, M3 = 18, D3 = 37, DBEAM = 13, LATE = 300, WORDS = DIMS / 64 + 1 };
enum { BEAM = 1024, EFFORT = 16384, RANDOM = 1024, CLIMB = 48, LOT = 64 };
static const uint64_t SEED = 20261203;

#ifdef __AVX2__
#define LN 8 /* pairs at a time; the results do not depend on it */
#else
#define LN 4
#endif
typedef int32_t V __attribute__((vector_size(4 * LN)));
typedef struct { unsigned short s, a, m[DEG]; } row;    /* a dimension: degree, middle coefficients, initial numbers */

/* ---- the polynomials ---- */
static unsigned mulmod(unsigned a, unsigned b, unsigned p, int s)
{
    unsigned r = 0;
    for (; b; b >>= 1) {
        if (b & 1) r ^= a;
        a <<= 1;
        if (a >> s) a ^= p;
    }
    return r;
}
static unsigned xpow(unsigned e, unsigned p, int s)
{
    unsigned r = 1, b = s == 1 ? 2 ^ p : 2;
    for (; e; e >>= 1, b = mulmod(b, b, p, s))
        if (e & 1) r = mulmod(r, b, p, s);
    return r;
}
/* x^s + ... + 1 of degree s is primitive: x has order 2^s - 1 (an order that large needs an irreducible polynomial) */
static int primitive(unsigned p, int s)
{
    const unsigned n = (1u << s) - 1;
    if (xpow(n, p, s) != 1) return 0;
    unsigned r = n;
    for (unsigned q = 2; r > 1; q++) {
        if (q * q > r) q = r;
        if (r % q) continue;
        if (n / q < n && xpow(n / q, p, s) == 1) return 0;
        while (r % q == 0) r /= q;
    }
    return 1;
}
/* rows 1 .. of T (dimension 2 on): s and a; the number of rows, or -1 where a degree's count is not phi(2^s - 1) / s */
static int polynomials(row *T, int top)
{
    int n = 1;
    for (int s = 1; s <= top; s++) {
        int have = 0;
        for (unsigned a = 0; a < 1u << (s - 1); a++)
            if (primitive(1u << s | a << 1 | 1, s)) {
                if (n < DIMS) T[n].s = (unsigned short)s, T[n].a = (unsigned short)a;
                n++, have++;
            }
        unsigned e = (1u << s) - 1, phi = e, r = e;
        for (unsigned q = 2; q <= r; q++)
            if (r % q == 0) {
                phi -= phi / q;
                while (r % q == 0) r /= q;
            }
        if ((unsigned)have * (unsigned)s != phi) return -1;
    }
    return n;
}

/* ---- generator matrices ---- */
/* the first M columns and rows of a dimension's matrix: R[r] bit k its digit r (0 the leading) of direction number k */
static void matrix(const row *t, int M, int32_t *R)
{
    unsigned v[32];
    for (int k = 0; k < M; k++) {
        if (!t->s) v[k] = 1u << (M - 1 - k);
        else if (k < t->s) v[k] = k < M ? (unsigned)t->m[k] << (M - 1 - k) : 0;
        else {
            v[k] = v[k - t->s] ^ (v[k - t->s] >> t->s);
            for (int i = 1; i < t->s; i++)
                if (t->a >> (t->s - 1 - i) & 1) v[k] ^= v[k - i];
        }
    }
    for (int r = 0; r < M; r++) {
        unsigned w = 0;
        for (int k = r; k < M; k++) w |= (v[k] >> (M - 1 - r) & 1) << k;
        R[r] = (int32_t)w;
    }
}
static void inverse(const int32_t *R, int M, int32_t *X) /* of an upper triangular matrix with a unit diagonal */
{
    for (int r = M - 1; r >= 0; r--) {
        X[r] = (int32_t)(1u << r);
        for (int k = r + 1; k < M; k++)
            if (R[r] >> k & 1) X[r] ^= X[k];
    }
}

/* ---- t-values, LN pairs or triples at once ----
   Multiplying every matrix on the right by the inverse of dimension i's leaves each t-value as it was and makes i's the
   identity, so a rows of i take the first a columns. E holds dimension d's rows then, F (NULL for pairs) j's. The rows
   are eliminated one after another, each with its lowest free column as its pivot: a set is independent in its first
   m columns when its highest pivot is below m. top[q], q = 0 .. M: the highest pivot's bit over all splits of q rows
   among the dimensions, 2^M where some split is dependent in all M columns. */
static inline void insert_row(const V *x0, int32_t cut, V *R, V *P, int k, int M, V *high)
{
    V x = *x0 & cut;
    for (int r = 0; r < k; r++) x ^= R[r] & (V)((x & P[r]) != 0);
    const V p = x & -x, q = p | ((V)(x == 0) & (int32_t)(1 << M)), g = (V)(q > *high);
    R[k] = x, P[k] = p, *high = (q & g) | (*high & ~g);
}
static inline void raise_to(V *a, const V *b)
{
    const V g = (V)(*b > *a);
    *a = (*b & g) | (*a & ~g);
}
static void tops(const V *E, const V *F, int M, V *top)
{
    V R[M2 + 1], P[M2 + 1];
    for (int q = 0; q <= M; q++) top[q] = (V){0};
    for (int a = 0; a <= M; a++) {
        const int32_t cut = (int32_t)((1u << M) - (1u << a));
        V hb = (V){0} + (int32_t)(a ? 1 << (a - 1) : 0);
        for (int b = 0; b <= (F ? M - a : 0); b++) {
            if (b) insert_row(&F[b - 1], cut, R, P, b - 1, M, &hb);
            V h = hb;
            raise_to(&top[a + b], &h);
            for (int c = 1; a + b + c <= M; c++) {
                insert_row(&E[c - 1], cut, R, P, b + c - 1, M, &h);
                raise_to(&top[a + b + c], &h);
            }
        }
    }
}
/* 2^t at 2^m points */
static inline void two_t(const V *top, int m, V *v)
{
    *v = (V){0} + (int32_t)(1 << m);
    for (int q = 1; q <= m; q++) *v -= (*v >> 1) & (V)(top[q] <= (int32_t)(1 << (m - 1))); /* halved */
}
static void sum_two_t(const V *top, int M, V *s)
{
    V v;
    *s = (V){0};
    for (int m = 2; m <= M; m++) two_t(top, m, &v), *s += v;
}
static void product(const int32_t *C, const V *X, int M, V *E)
{
    for (int b = 0; b < M; b++) {
        V e = {0};
        for (uint32_t w = (uint32_t)C[b]; w; w &= w - 1) e ^= X[__builtin_ctz(w)];
        E[b] = e;
    }
}

/* ---- what a new dimension is judged against ---- */
typedef struct {
    int n2, n3;
    V (*x2)[M2], (*x3)[M3], (*f3)[M3]; /* a block: the inverses of LN dimensions i; for triples j's rows times it too */
    uint32_t (*w2)[LN], w3;
    int *order;                        /* the pairs' blocks: first, last, second, last but one, ... */
    unsigned need, side, ok[2];        /* property A: linear forms of the candidate's leading digits */
} judge;

static void judge_free(judge *J) { free(J->x2), free(J->x3), free(J->f3), free(J->w2), free(J->order); }
static int judge_make(judge *J, const row *T, int d) /* for dimension d + 1 after the d rows T[0 .. d - 1] */
{
    const int np = d <= D3 - 1 ? d * (d - 1) / 2 : 0;
    *J = (judge){.n2 = (d + LN - 1) / LN, .n3 = (np + LN - 1) / LN};
    J->x2 = aligned_alloc(64, ((size_t)J->n2 * sizeof *J->x2 + 63) / 64 * 64);
    J->x3 = aligned_alloc(64, ((size_t)(J->n3 + 1) * sizeof *J->x3 + 63) / 64 * 64);
    J->f3 = aligned_alloc(64, ((size_t)(J->n3 + 1) * sizeof *J->f3 + 63) / 64 * 64);
    J->w2 = calloc((size_t)J->n2, sizeof *J->w2), J->order = malloc(sizeof(int) * (size_t)J->n2);
    if (!J->x2 || !J->x3 || !J->f3 || !J->w2 || !J->order) { judge_free(J); return -1; }
    memset(J->x2, 0, (size_t)J->n2 * sizeof *J->x2);
    for (int i = 0; i < d; i++) {
        int32_t R[M2], X[M2];
        matrix(&T[i], M2, R), inverse(R, M2, X);
        for (int r = 0; r < M2; r++) J->x2[i / LN][r][i % LN] = X[r];
        const uint32_t one = 1u << 16, di = (uint32_t)i + 1, dd = (uint32_t)d + 1;
        J->w2[i / LN][i % LN] = one / di + one / (dd - di) + 4 * one / dd;
    }
    for (int b = 0; b < J->n2; b++) J->order[b] = b % 2 ? J->n2 - 1 - b / 2 : b / 2;
    if (np) {
        memset(J->x3, 0, (size_t)(J->n3 + 1) * sizeof *J->x3), memset(J->f3, 0, (size_t)(J->n3 + 1) * sizeof *J->f3);
        int at = 0;
        for (int i = 0; i < d; i++)
            for (int j = i + 1; j < d; j++, at++) {
                int32_t R[M3], X[M3], S[M3];
                matrix(&T[i], M3, R), inverse(R, M3, X), matrix(&T[j], M3, S);
                for (int r = 0; r < M3; r++) {
                    int32_t f = 0;
                    for (int k = 0; k < M3; k++)
                        if (S[r] >> k & 1) f ^= X[k];
                    J->x3[at / LN][r][at % LN] = X[r], J->f3[at / LN][r][at % LN] = f;
                }
            }
        uint32_t wsum = 0;
        for (int b = 0; b < J->n2; b++)
            for (int l = 0; l < LN; l++) wsum += J->w2[b][l];
        J->w3 = wsum / (uint32_t)np;
    }
    return 0;
}
static uint64_t cost(const judge *J, const row *c, uint64_t limit) /* UINT64_MAX where it is certainly above limit */
{
    int32_t C[M2];
    V E[M2], top[M2 + 1];
    uint64_t sum = 0;
    matrix(c, M2, C);
    for (int o = 0; o < J->n2; o++) {
        const int b = J->order[o];
        product(C, J->x2[b], M2, E), tops(E, NULL, M2, top);
        V s;
        sum_two_t(top, M2, &s);
        for (int l = 0; l < LN; l++) sum += (uint64_t)J->w2[b][l] * (uint64_t)s[l];
        if (sum > limit) return UINT64_MAX;
    }
    if (J->n3) {
        matrix(c, M3, C);
        for (int b = 0; b < J->n3; b++) {
            product(C, J->x3[b], M3, E), tops(E, J->f3[b], M3, top);
            V s;
            sum_two_t(top, M3, &s);
            for (int l = 0; l < LN; l++) /* a lane left over has dimension i's matrix 0 */
                if (J->x3[b][0][l]) sum += (uint64_t)J->w3 * (uint64_t)s[l];
            if (sum > limit) return UINT64_MAX;
        }
    }
    return sum;
}

/* ---- property A ---- the d by d matrix of the leading digits of d dimensions' first d direction numbers is
   nonsingular for every d. g[n], n >= d: the vector orthogonal to the d rows so far with its last 1 in column n and
   no other 1 past column d - 1. Row d + 1 keeps the property when its product with g[d] is 1. A dimension's leading digits
   follow its polynomial's recurrence, so a product is a linear form of the first s of them. */
typedef struct { uint64_t g[DIMS + 1][WORDS]; } propa;
static void propa_start(propa *A) /* after dimension 1, whose row is 1 0 0 ... */
{
    memset(A, 0, sizeof *A);
    for (int n = 0; n < DIMS; n++) A->g[n][n / 64] |= 1ULL << (n % 64);
}
static unsigned form(const row *t, const uint64_t *g, int cols)
{
    unsigned L[DIMS + 1], r = 0;
    for (int k = 0; k < cols; k++) {
        if (k < t->s) L[k] = 1u << k;
        else {
            L[k] = L[k - t->s];
            for (int i = 1; i < t->s; i++)
                if (t->a >> (t->s - 1 - i) & 1) L[k] ^= L[k - i];
        }
        if (g[k / 64] >> (k % 64) & 1) r ^= L[k];
    }
    return r;
}
static void propa_forms(const propa *A, const row *T, int d, judge *J)
{
    J->need = form(&T[d], A->g[d], d + 1), J->side = 0, J->ok[0] = J->ok[1] = 1;
    if (d + 1 >= DIMS) return;
    J->side = form(&T[d], A->g[d + 1], d + 2);
    uint64_t h[WORDS];
    for (int w = 0; w < WORDS; w++) h[w] = A->g[d + 1][w] ^ A->g[d][w];
    J->ok[0] = form(&T[d + 1], A->g[d + 1], d + 2) != 0, J->ok[1] = form(&T[d + 1], h, d + 2) != 0;
}
static unsigned leading(const row *c)
{
    unsigned u = 0;
    for (int k = 0; k < c->s; k++) u |= (unsigned)(c->m[k] >> k & 1) << k;
    return u;
}
static int keeps_a(const judge *J, const row *c)
{
    const unsigned u = leading(c);
    return __builtin_parity(u & J->need) && J->ok[__builtin_parity(u & J->side)];
}
static void propa_add(propa *A, const row *T, int d) /* row d taken */
{
    uint64_t u[WORDS] = {0}; /* its leading digits in every column */
    for (int k = 0; k < DIMS; k++) {
        unsigned b = k < T[d].s ? leading(&T[d]) >> k & 1 : (unsigned)(u[(k - T[d].s) / 64] >> ((k - T[d].s) % 64) & 1);
        for (int i = 1; k >= T[d].s && i < T[d].s; i++)
            if (T[d].a >> (T[d].s - 1 - i) & 1) b ^= (unsigned)(u[(k - i) / 64] >> ((k - i) % 64) & 1);
        u[k / 64] |= (uint64_t)b << (k % 64);
    }
    for (int n = d + 1; n < DIMS; n++) {
        uint64_t x = 0;
        for (int w = 0; w < WORDS; w++) x ^= u[w] & A->g[n][w];
        if (__builtin_parityll(x))
            for (int w = 0; w < WORDS; w++) A->g[n][w] ^= A->g[d][w];
    }
}

/* ---- the search ---- */
static void from_bits(row *c, uint64_t bits) /* m_k odd: k - 1 free bits */
{
    for (int k = 0; k < c->s; k++) c->m[k] = (unsigned short)((bits & ((1u << k) - 1)) << 1 | 1), bits >>= k;
}
typedef struct { uint64_t sum; int from; unsigned bits; } link_;
static int by_sum(const void *a, const void *b)
{
    const link_ *x = a, *y = b;
    if (x->sum != y->sum) return x->sum < y->sum ? -1 : 1;
    if (x->from != y->from) return x->from < y->from ? -1 : 1;
    return (x->bits > y->bits) - (x->bits < y->bits);
}
/* dimensions 2 .. DBEAM into T[1 ..] */
static int beam(row *T)
{
    static row path[2][BEAM][DBEAM + 1];
    static uint64_t sum[2][BEAM];
    int n = 1, cur = 0;
    for (int k = 0; k <= DBEAM; k++) path[0][0][k] = T[k];
    sum[0][0] = 0;
    propa *A = malloc(sizeof *A);
    link_ *L = malloc(sizeof *L * (BEAM + ((size_t)1 << 10)));
    if (!A || !L) { free(A), free(L); return -1; }
    int bad = 0;
    for (int d = 1; d < DBEAM && !bad; d++) {
        size_t nl = 0;
        const int count = 1 << (T[d].s * (T[d].s - 1) / 2);
        for (int p = 0; p < n && !bad; p++) {
            judge J;
            if (judge_make(&J, path[cur][p], d)) { bad = 1; break; }
            propa_start(A);
            for (int k = 1; k < d; k++) propa_add(A, path[cur][p], k);
            propa_forms(A, path[cur][p], d, &J);
            uint64_t *S = malloc(sizeof *S * (size_t)count);
            if (!S) bad = 1;
            /* the BEAM best so far are in L, in order: nothing above the last of them can stay */
            const uint64_t limit = nl < BEAM ? UINT64_MAX : L[nl - 1].sum < sum[cur][p] ? 0 : L[nl - 1].sum - sum[cur][p];
PRAGMA(omp parallel for schedule(dynamic, 16))
            for (int b = 0; b < (S ? count : 0); b++) {
                row c = path[cur][p][d];
                from_bits(&c, (uint64_t)b);
                S[b] = keeps_a(&J, &c) ? cost(&J, &c, limit) : UINT64_MAX;
            }
            for (int b = 0; S && b < count; b++)
                if (S[b] != UINT64_MAX) L[nl++] = (link_){sum[cur][p] + S[b], p, (unsigned)b};
            free(S), judge_free(&J);
            qsort(L, nl, sizeof *L, by_sum);
            if (nl > BEAM) nl = BEAM;
        }
        if (bad || !nl) { bad = 1; break; }
        const int keep = (int)nl;
        for (int q = 0; q < keep; q++) {
            memcpy(path[!cur][q], path[cur][L[q].from], sizeof path[0][0]);
            from_bits(&path[!cur][q][d], L[q].bits), sum[!cur][q] = L[q].sum;
        }
        n = keep, cur = !cur;
    }
    free(A), free(L);
    if (!bad) memcpy(T, path[cur][0], sizeof *T * DBEAM);
    return bad ? -1 : 0;
}
static void mutate(row *c, mk_rng *g) /* 1 to 3 of the free bits flipped */
{
    const uint64_t r = mk_rng_next(g);
    const int flips = r & 1 ? 1 : r & 2 ? 2 : 3;
    for (int f = 0; f < flips; f++) {
        int at = (int)mk_rng_below(g, (uint64_t)(c->s * (c->s - 1) / 2)), k = 1;
        while (at >= k) at -= k, k++;
        c->m[k] ^= (unsigned short)(2u << at);
    }
}
/* a lot of candidates of T[d] against *best: the cheapest, the first of equals, kept if it is under it */
typedef enum { EVERY, DRAW, CHANGE } how;
static void lot(const judge *J, const row *T, int d, how h, uint64_t from, int count, row *best, uint64_t *low)
{
    uint64_t bl = *low, bi = UINT64_MAX;
    const row base = *best;
PRAGMA(omp parallel for schedule(dynamic, 8))
    for (int i = 0; i < count; i++) {
        row c = h == CHANGE ? base : T[d];
        mk_rng g;
        mk_rng_seed2(&g, SEED, (uint64_t)d << 32 | (from + (uint64_t)i));
        if (h == EVERY) from_bits(&c, from + (uint64_t)i);
        else if (h == DRAW)
            for (int k = 0; k < c.s; k++) c.m[k] = (unsigned short)(2 * mk_rng_below(&g, 1ULL << k) + 1);
        else mutate(&c, &g);
        if (!keeps_a(J, &c)) continue;
        uint64_t lim;
PRAGMA(omp atomic read)
        lim = bl;
        const uint64_t s = cost(J, &c, lim);
        if (s == UINT64_MAX) continue;
PRAGMA(omp critical)
        if (s < bl || (s == bl && s < *low && (uint64_t)i < bi)) {
PRAGMA(omp atomic write)
            bl = s;
            bi = (uint64_t)i, *best = c;
        }
    }
    *low = bl;
}
static uint64_t search_dim(row *T, int d, const propa *A) /* T[d].m; its cost, UINT64_MAX if none keeps property A */
{
    judge J;
    if (judge_make(&J, T, d)) return UINT64_MAX;
    propa_forms(A, T, d, &J);
    row best = T[d];
    uint64_t low = UINT64_MAX;
    if (T[d].s <= 7) {
        const int64_t n = (int64_t)1 << (T[d].s * (T[d].s - 1) / 2);
        for (int64_t f = 0; f < n; f += 4096) lot(&J, T, d, EVERY, (uint64_t)f, n - f < 4096 ? (int)(n - f) : 4096, &best, &low);
    } else {
        uint64_t at = 0;
        for (int st = 0; st < EFFORT / (d + 1); st++) {
            row b = T[d];
            uint64_t l = UINT64_MAX;
            lot(&J, T, d, DRAW, at, RANDOM, &b, &l), at += RANDOM;
            for (int r = 0; r < CLIMB; r++) lot(&J, T, d, CHANGE, at, LOT, &b, &l), at += LOT;
            if (l < low) low = l, best = b;
        }
    }
    judge_free(&J);
    if (low != UINT64_MAX) T[d] = best;
    return low;
}

/* ---- checks and summaries ---- */
/* the t-value of n dimensions' first 2^m points (n 2 or 3), from the definition: boxes counted */
static int counted_t(const row *const *c, int n, int m)
{
    unsigned x[3][256] = {{0}};
    for (int j = 0; j < n; j++) {
        int32_t R[16];
        matrix(c[j], m, R);
        for (unsigned p = 0; p < 1u << m; p++)
            for (int r = 0; r < m; r++) x[j][p] |= (unsigned)__builtin_parity((unsigned)R[r] & p) << (m - 1 - r);
    }
    for (int q = m; q > 0; q--) {
        int good = 1;
        for (int a = 0; a <= q && good; a++)
            for (int b = 0; a + b <= q && good; b++) {
                const int e = q - a - b;
                if (n == 2 && e) continue;
                unsigned char box[256] = {0};
                for (unsigned p = 0; p < 1u << m; p++)
                    box[((x[0][p] >> (m - a)) << b | x[1][p] >> (m - b)) << e | (n == 3 ? x[2][p] >> (m - e) : 0)]++;
                for (int i = 0; i < 1 << q; i++) good &= box[i] == 1 << (m - q);
            }
        if (good) return m - q;
    }
    return m;
}
static int log2i(int32_t v) { return 31 - __builtin_clz((unsigned)v); }
static int t_check(const row *T)
{
    mk_rng g;
    mk_rng_seed2(&g, SEED, 1);
    int bad = 0;
    for (int k = 0; k < 400; k++) {
        row c[3]; /* random numbers on random polynomials of low degree: t from 0 to near m */
        const row *p[3];
        int32_t R[M3], X[M3], S[M3];
        for (int j = 0; j < 3; j++) {
            c[j] = T[mk_rng_below(&g, 60)], p[j] = &c[j];
            for (int q = 0; q < c[j].s; q++) c[j].m[q] = (unsigned short)(2 * mk_rng_below(&g, 1ULL << q) + 1);
        }
        V E[M3], F[M3], top[M3 + 1], XV[M3], v;
        matrix(&c[0], M3, R), inverse(R, M3, X), matrix(&c[1], M3, S);
        for (int r = 0; r < M3; r++) XV[r] = (V){0} + X[r];
        product(S, XV, M3, F), matrix(&c[2], M3, S), product(S, XV, M3, E);
        const row *two[2] = {p[0], p[2]};
        tops(E, NULL, M3, top);
        for (int m = 2; m <= 8; m++) two_t(top, m, &v), bad += log2i(v[k % LN]) != counted_t(two, 2, m);
        tops(E, F, M3, top);
        for (int m = 2; m <= 7; m++) two_t(top, m, &v), bad += log2i(v[k % LN]) != counted_t(p, 3, m);
    }
    return bad;
}
static void stats(const row *T)
{
    static const int ds[] = {10, 50, 250, DIMS};
    int32_t(*C)[M2] = malloc(sizeof *C * DIMS), (*X)[M2] = malloc(sizeof *X * DIMS);
    if (!C || !X) { free(C), free(X); return; }
    for (int i = 0; i < DIMS; i++) matrix(&T[i], M2, C[i]), inverse(C[i], M2, X[i]);
    static long n[4], sum[4][M2 + 1];
    static int worst[4][M2 + 1];
    for (int j = 1; j < DIMS; j++)
        for (int i = 0; i < j; i += LN) {
            V XV[M2] = {{0}}, E[M2], top[M2 + 1];
            for (int l = 0; l < LN && i + l < j; l++)
                for (int r = 0; r < M2; r++) XV[r][l] = X[i + l][r];
            product(C[j], XV, M2, E), tops(E, NULL, M2, top);
            for (int m = 2; m <= M2; m++) {
                V v;
                two_t(top, m, &v);
                for (int l = 0; l < LN && i + l < j; l++)
                    for (int q = 0; q < 4; q++)
                        if (j < ds[q]) {
                            const int t = log2i(v[l]);
                            sum[q][m] += t, n[q] += m == 2;
                            if (t > worst[q][m]) worst[q][m] = t;
                        }
            }
        }
    puts("dimensions\tm\tpairs\tsum_t\tmean_t\tworst_t");
    for (int q = 0; q < 4; q++)
        for (int m = 4; m <= M2; m += 2) printf("%d\t%d\t%ld\t%ld\t%.4f\t%d\n", ds[q], m, n[q], sum[q][m], (double)sum[q][m] / (double)n[q], worst[q][m]);
    free(C), free(X);
}

static int read_state(const char *path, row *T, int last) /* rows read: "d s a m_1 .. m_s cost"; -1 at a bad one */
{
    FILE *f = fopen(path, "r");
    if (!f) return 1;
    int n = 1, d, s, a;
    while (n < last && fscanf(f, "%d %d %d", &d, &s, &a) == 3) {
        int ok = d == n + 1 && s == T[n].s && a == T[n].a;
        for (int k = 0; ok && k < s; k++) {
            unsigned m;
            ok = fscanf(f, "%u", &m) == 1 && m & 1 && !(m >> (k + 1));
            if (ok) T[n].m[k] = (unsigned short)m;
        }
        unsigned long long c;
        if (!ok || fscanf(f, "%llu", &c) != 1) { fclose(f); return -1; }
        n++;
    }
    fclose(f);
    return n;
}
static int write_row(FILE *f, const row *T, int d, uint64_t c)
{
    fprintf(f, "%d %d %d", d + 1, T[d].s, T[d].a);
    for (int k = 0; k < T[d].s; k++) fprintf(f, " %d", T[d].m[k]);
    fprintf(f, " %llu\n", (unsigned long long)c);
    return fflush(f);
}
static int run(const char *path, row *T, int last)
{
    int n = read_state(path, T, last);
    if (n < 0 || (n > 1 && n < DBEAM)) return -1;
    FILE *f = fopen(path, "a");
    propa *A = malloc(sizeof *A);
    int rc = f && A ? 0 : -1;
    if (!rc && n == 1 && !(rc = beam(T)))
        for (n = 1; n < DBEAM; n++) rc |= write_row(f, T, n, 0);
    if (!rc) {
        propa_start(A);
        for (int k = 1; k < n; k++) propa_add(A, T, k);
    }
    for (; !rc && n < last; n++) {
        const uint64_t c = search_dim(T, n, A);
        rc = c == UINT64_MAX || write_row(f, T, n, c) ? -1 : 0;
        if (!rc) propa_add(A, T, n);
    }
    free(A);
    if (f && fclose(f)) rc = -1;
    return rc;
}
static void block(const row *T)
{
    puts("/* BEGIN generated direction numbers: test/gen_sobol.c */");
    puts("static const unsigned short mk_sobol_tab_[] = {");
    char line[200] = "   ";
    for (int d = 1; d < DIMS; d++)
        for (int k = -2; k < T[d].s; k++) {
            char w[16];
            snprintf(w, sizeof w, " %d,", k == -2 ? T[d].s : k == -1 ? T[d].a : T[d].m[k]);
            if (strlen(line) + strlen(w) > 120) puts(line), strcpy(line, "   ");
            strcat(line, w);
        }
    puts(line), puts("};"), puts("/* END generated direction numbers */");
}
static int from_header(row *T) /* the header's rows; 0 if their polynomials are ours in our order */
{
    size_t at = 0;
    for (int d = 1; d < DIMS; d++) {
        if (at + 2 + T[d].s > MK_SOBOL_TAB_N_ || mk_sobol_tab_[at] != T[d].s || mk_sobol_tab_[at + 1] != T[d].a) return -1;
        for (int k = 0; k < T[d].s; k++) T[d].m[k] = mk_sobol_tab_[at + 2 + (size_t)k];
        at += 2 + (size_t)T[d].s;
    }
    return at == MK_SOBOL_TAB_N_ ? 0 : -1;
}
static int say(int ok, const char *what) { printf("%s  %s\n", ok ? "PASS" : "FAIL", what); return !ok; }

int main(int argc, char **argv)
{
    static row T[DIMS + 1], H[DIMS + 1];
    const int n = polynomials(T, DEG);
    if (n != DIMS) return fputs("gen_sobol: the polynomials' count is off\n", stderr), 1;
    if (argc >= 3 && !strcmp(argv[1], "--search")) {
        const int last = argc > 3 ? atoi(argv[3]) : DIMS;
        if (last < DBEAM || last > DIMS || run(argv[2], T, last)) return fputs("gen_sobol: the search failed\n", stderr), 1;
        return 0;
    }
    if ((argc == 2 || argc == 3) && !strcmp(argv[1], "--block")) {
        if (argc == 2 ? from_header(T) != 0 : read_state(argv[2], T, DIMS) != DIMS) return fputs("gen_sobol: not a whole table\n", stderr), 1;
        block(T);
        return fflush(stdout) == EOF;
    }
    memcpy(H, T, sizeof T);
    if (argc == 2 && !strcmp(argv[1], "--stats")) return from_header(H) ? 1 : (stats(H), fflush(stdout) == EOF);
    if (argc == 2 && (!strcmp(argv[1], "--check") || !strcmp(argv[1], "--check-all"))) {
        int wrong = say(!from_header(H), "the header's rows have every primitive polynomial of degree 1 to 13 in rising order");
        wrong += say(!t_check(T), "t-values of 400 random pairs and triples at 2^2 to 2^8 points equal those of counted boxes");
        if (wrong) return wrong;
        propa *A = malloc(sizeof *A);
        if (!A) return 1;
        int same = 1;
        if (!strcmp(argv[1], "--check-all")) {
            same = !beam(T) && !memcmp(T, H, sizeof *T * DBEAM);
            wrong += say(same, "dimensions 2 to 13, searched again: the header's numbers");
        }
        static const int again[] = {14, 15, 16, 17, 18, 19, LATE};
        propa_start(A), same = 1;
        for (int d = 1, k = 0; d < LATE && same; d++) {
            if (again[k] == d + 1) {
                row keep = H[d];
                memset(H[d].m, 0, sizeof H[d].m), k++;
                same = search_dim(H, d, A) != UINT64_MAX && !memcmp(&keep, &H[d], sizeof keep);
                H[d] = keep;
            }
            propa_add(A, H, d);
        }
        wrong += say(same, "dimensions 14 to 19 and 300, each searched again after the header's earlier ones: its numbers");
        free(A);
        return wrong;
    }
    fputs("usage: gen_sobol --search STATE [LAST] | --block [STATE] | --check | --check-all | --stats\n", stderr);
    return 1;
}
