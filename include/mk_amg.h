/* mathkit: smoothed-aggregation algebraic multigrid (Vanek, Mandel and Brezina 1996), a V-cycle preconditioner for
   mk_cg_pc, mk_bicgstab_pc (mk_sparse.h) and mk_gmres_op (mk_krylov.h).

   The unknowns are grouped into nodes: node i owns unknowns dp[i] .. dp[i+1] - 1 (3 for a node of an elastic body, 1 for
   a scalar field; dp NULL: one unknown a node). B, n rows of nb columns (row-major, B[i nb + t]), is the near-null space:
   what A barely sees, the rigid-body modes of an elastic body (3 translations and 3 turns), the constants of a Poisson
   problem (B NULL: the constants, nb 1). Setup, level by level:
   - strength: nodes i and j are strongly coupled when |A_ij|_F^2 > theta^2 |A_ii|_F |A_jj|_F, A_ij the block of i's rows
     and j's columns (from S's entries instead of A's on the first level, when S is given), the same at any scale of A;
   - aggregates by three passes in node order: a node whose strong neighbours are all free founds an aggregate with them;
     the rest join the aggregate of their first strong neighbour that has one; what is left founds one with its free strong
     neighbours (alone if it has none);
   - the tentative prolongator T: each aggregate's rows of B orthonormalized (modified Gram-Schmidt, twice; a column
     whose remainder is under 1e-7 of its norm dropped), so T's columns are orthonormal and T Bc = B, Bc = T^T B being the coarse
     level's near-null space (one coarse node an aggregate, up to nb unknowns); a node of the first level with no strong
     neighbour (a held unknown kept as an identity row, a decoupled one) and a node with no unknowns are in no aggregate:
     their rows of T are 0 and the smoother alone serves them (on coarser levels such a node is a piece the rest does not
     reach, and keeps its aggregate);
   - P = (I - omega / lmax D^-1 A) T, lmax the largest eigenvalue of D^-1 A by power iterations, R = P^T, and the coarse
     operator R A P (the Galerkin product);
   - until a level has at most `coarse` unknowns, or the aggregates' nb unknowns each pass `stall` of the level's (the
     coarsening stalled), or max_levels. The coarsest level is factored densely (mk_linalg.h) when it has at most
     dense_max unknowns: A + s max(diag A) I with s 1e-6, 1e-5 ... 1e-2 until the factor stands
     (a piece held by nothing is singular): Cholesky when the level is symmetric to 1e-10 max(diag A), no pivot under
     1e-10 max(diag A), tried unshifted (s 0) first, since a shift costs CG many iterations on a high-contrast level;
     else LU with partial pivoting, from s 1e-6, since a singular level can pass LU's own pivot test (1e-13 of the
     largest entry) unshifted. With no factor (too large, or no shift serves) it is smoothed with four times the degree.
   The V-cycle: on each level the Chebyshev smoother (mk_krylov.h) from zero, the residual restricted by R, the coarser
   level's cycle, the correction prolonged by P and added, the smoother again from x. It is a fixed linear operator,
   symmetric for a symmetric A, and positive definite when the smoother is (mk_cheb_opts), so it serves CG. The method is
   built for symmetric positive-definite A (elastic bodies, diffusion): R = P^T and a Chebyshev smoother on a real interval
   suit mildly nonsymmetric A, but strong convection can leave the V-cycle useless (README, Known limits).

   Every matrix the setup makes is an mk_csr with its columns sorted; P and R are rectangular (P has n rows of the next
   level's nc columns), with n their row count. The first level's operator is the caller's, kept by pointer: A, and S
   during the build, must outlive the hierarchy. A V-cycle writes the hierarchy's work vectors, so one hierarchy serves
   one thread at a time.

   Threads (mk_par.h, with -fopenmp): the strength of each block of nodes, the tentative prolongator of each block of
   aggregates, the products and smoothing rows of each block of rows, the power iterations and the V-cycle's steps; the
   aggregation passes, the transpose and the dense factor are serial. Each row is formed by one thread in a fixed order,
   so the hierarchy and every V-cycle are the same bytes at any thread count and without OpenMP.

   Return codes: 0, or -1 for a bad argument, no memory, a coarse basis coefficient outside the finite range, or more
   than INT_MAX entries in a matrix (the hierarchy is then empty; mk_amg_free is safe either way). Header only, C23. */
#ifndef MK_AMG_H
#define MK_AMG_H
#include "mk_krylov.h"
#include "mk_linalg.h"
#include "mk_par.h"
#include "mk_sparse.h"
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

enum { MK_AMG_MAXLEV = 16, MK_AMG_MAXNB = 64 };

typedef struct {
    double theta;     /* strength threshold (MADE UP: 0, every block with a nonzero entry strong) */
    double omega;     /* prolongator smoothing, over lmax (4/3: Vanek, Mandel and Brezina 1996) */
    double stall;     /* coarsening stops when nb times the aggregates passes this share of the unknowns (MADE UP: 0.8) */
    int coarse;       /* a level with at most this many unknowns is the coarsest (MADE UP: 1500) */
    int dense_max;    /* the coarsest is factored densely up to this many unknowns (MADE UP: 12000, a 1.2 GB factor) */
    int max_levels;   /* at most MK_AMG_MAXLEV (MADE UP: 16) */
    mk_cheb_opts cheb; /* the smoother of every level (mk_cheb_defaults, MADE UP) */
} mk_amg_opts;
static inline mk_amg_opts mk_amg_defaults(void) { return (mk_amg_opts){0, 4.0 / 3.0, 0.8, 1500, 12000, MK_AMG_MAXLEV, mk_cheb_defaults()}; }

typedef struct {
    int n, nc;          /* this level's unknowns; the next coarser level's (0 on the coarsest) */
    mk_csr A;           /* the operator of every level but the first (the caller's) */
    mk_csr P, R;        /* n rows of nc columns, and its transpose; empty on the coarsest */
    double lmax;        /* the largest eigenvalue of D^-1 A, estimated */
    double *dinv;       /* 1 / A_ii (0 where it is not positive) */
    double *r, *d, *w;  /* the smoother's work and the residual */
    double *b, *x;      /* a coarse level's right-hand side and correction */
} mk_amg_level;
typedef struct {
    int nl;             /* levels */
    const mk_csr *A0;   /* the caller's operator, borrowed */
    mk_amg_level L[MK_AMG_MAXLEV];
    double *ch;         /* the coarsest level's dense factor (L[nl - 1].n squared), or NULL: smoothed there */
    int *piv;           /* NULL: ch is a Cholesky factor; else an LU factor's row pivots (mk_linalg.h) */
    double shift;       /* the shift it needed, a share of the largest diagonal entry */
    mk_amg_opts o;
} mk_amg;

static inline const mk_csr *mk_amg_op_(const mk_amg *G, int l) { return l ? &G->L[l].A : G->A0; }

/* ---- rows built by blocks: each block forms its rows into a buffer of its own, entries in the order the products
   meet them (the first is stored, the rest added), then sorted by column or not; the rows are then gathered in order ---- */
typedef struct { int *ci; double *v; long pos, cap, *mark; int fail; } mk_ab_;
static inline int mk_ab_reserve_(mk_ab_ *b, long more)
{
    if (b->pos + more <= b->cap) return 0;
    long cap = 2 * b->cap > b->pos + more ? 2 * b->cap : b->pos + more;
    int *ci = realloc(b->ci, sizeof(int) * (size_t)(cap ? cap : 1));
    if (ci) b->ci = ci;
    double *v = ci ? realloc(b->v, sizeof(double) * (size_t)(cap ? cap : 1)) : NULL;
    if (!ci || !v) return -1;
    b->v = v, b->cap = cap;
    return 0;
}
/* column j's entry of the row begun at s0 gets val */
static inline void mk_ab_put_(mk_ab_ *b, long s0, int j, double val)
{
    if (b->mark[j] > s0) b->v[b->mark[j] - 1] += val;
    else b->mark[j] = b->pos + 1, b->ci[b->pos] = j, b->v[b->pos] = val, b->pos++;
}
/* the row's entries [s0, s1) sorted by column (no column twice) */
static inline void mk_ab_sort_(int *ci, double *v, long s0, long s1)
{
    static const long gaps[] = {701, 301, 132, 57, 23, 10, 4, 1};
    for (int g = 0; g < 8; g++) {
        const long h = gaps[g];
        for (long i = s0 + h; i < s1; i++) {
            const int c = ci[i];
            const double x = v[i];
            long k = i;
            for (; k >= s0 + h && ci[k - h] > c; k -= h) ci[k] = ci[k - h], v[k] = v[k - h];
            ci[k] = c, v[k] = x;
        }
    }
}
typedef int mk_amg_rowfn_(const void *ctx, long i, mk_ab_ *b, long s0); /* appends row i; 0, or -1 for no memory */
static inline void mk_ab_blk_(mk_amg_rowfn_ *fn, const void *ctx, int m, int sort, mk_ab_ *b, int *len, long i0, long i1)
{
    b->mark = calloc((size_t)(m ? m : 1), sizeof(long));
    if (!b->mark) { b->fail = 1; return; }
    for (long i = i0; i < i1; i++) {
        const long s0 = b->pos;
        if (fn(ctx, i, b, s0)) { b->fail = 1; break; }
        if (sort) mk_ab_sort_(b->ci, b->v, s0, b->pos);
        len[i] = (int)(b->pos - s0 < INT_MAX ? b->pos - s0 : INT_MAX);
    }
    free(b->mark), b->mark = NULL;
}
static inline void mk_ab_gather_blk_(const mk_ab_ *bs, long blk, const mk_csr *C, long i0, long i1)
{
    const mk_ab_ *b = bs + i0 / blk;
    const size_t k = (size_t)C->rowptr[i0], l = (size_t)(C->rowptr[i1] - C->rowptr[i0]);
    if (l) memcpy(C->col + k, b->ci, sizeof(int) * l), memcpy(C->val + k, b->v, sizeof(double) * l);
}
/* C: nrows rows of m columns, row i from fn */
static inline int mk_amg_rows_(long nrows, int m, mk_amg_rowfn_ *fn, const void *ctx, int sort, mk_csr *C)
{
    memset(C, 0, sizeof *C);
    const long nb = mk_kr_nblk_(nrows), blk = mk_kr_blk_(nrows);
    mk_ab_ *bs = calloc((size_t)(nb ? nb : 1), sizeof *bs);
    int *len = malloc(sizeof(int) * (size_t)(nrows ? nrows : 1));
    int ret = -1;
    if (!bs || !len) goto out;
#if defined(MK_MUTATE) && MK_MUTATE == 520
    sort = sort && MK_PAR_NTHREADS_() == 1; /* planted fault: rows sorted only on one thread */
#endif
    MK_KR_FOR_(nrows, i0, i1, mk_ab_blk_(fn, ctx, m, sort, bs + i0 / blk, len, i0, i1));
    long tot = 0;
    for (long k = 0; k < nb; k++) {
        if (bs[k].fail) goto out;
        tot += bs[k].pos;
    }
    if (tot > INT_MAX) goto out;
    C->rowptr = malloc(sizeof(int) * ((size_t)nrows + 1));
    C->col = malloc(sizeof(int) * (size_t)(tot ? tot : 1)), C->val = malloc(sizeof(double) * (size_t)(tot ? tot : 1));
    if (!C->rowptr || !C->col || !C->val) { mk_csr_free(C); goto out; }
    C->rowptr[0] = 0;
    for (long i = 0; i < nrows; i++) C->rowptr[i + 1] = C->rowptr[i] + len[i];
    C->n = (int)nrows;
    MK_KR_FOR_(nrows, i0, i1, mk_ab_gather_blk_(bs, blk, C, i0, i1));
    ret = 0;
out:
    if (bs)
        for (long k = 0; k < nb; k++) free(bs[k].ci), free(bs[k].v);
    free(bs), free(len);
    return ret;
}

/* C = A B (B's rows indexed by A's columns), m B's columns */
typedef struct { const mk_csr *A, *B; } mk_amg_mulc_;
static inline int mk_amg_mul_row_(const void *c, long i, mk_ab_ *b, long s0)
{
    const mk_amg_mulc_ *q = c;
    const mk_csr *A = q->A, *B = q->B;
    long most = 0;
    for (int e = A->rowptr[i]; e < A->rowptr[i + 1]; e++) most += B->rowptr[A->col[e] + 1] - B->rowptr[A->col[e]];
    if (mk_ab_reserve_(b, most)) return -1;
    for (int e = A->rowptr[i]; e < A->rowptr[i + 1]; e++) {
        const int k = A->col[e];
        for (int l = B->rowptr[k]; l < B->rowptr[k + 1]; l++) mk_ab_put_(b, s0, B->col[l], A->val[e] * B->val[l]);
    }
    return 0;
}
static inline int mk_amg_mul_(const mk_csr *A, const mk_csr *B, int m, int sort, mk_csr *C)
{
    const mk_amg_mulc_ q = {A, B};
    return mk_amg_rows_(A->n, m, mk_amg_mul_row_, &q, sort, C);
}
/* C = X + s diag(d) Y, both of m columns */
typedef struct { const mk_csr *X, *Y; const double *d; double s; } mk_amg_addc_;
static inline int mk_amg_add_row_(const void *c, long i, mk_ab_ *b, long s0)
{
    const mk_amg_addc_ *q = c;
    const mk_csr *X = q->X, *Y = q->Y;
    if (mk_ab_reserve_(b, (long)(X->rowptr[i + 1] - X->rowptr[i]) + (Y->rowptr[i + 1] - Y->rowptr[i]))) return -1;
    for (int e = X->rowptr[i]; e < X->rowptr[i + 1]; e++) mk_ab_put_(b, s0, X->col[e], X->val[e]);
    for (int e = Y->rowptr[i]; e < Y->rowptr[i + 1]; e++) mk_ab_put_(b, s0, Y->col[e], q->s * q->d[i] * Y->val[e]);
    return 0;
}
/* the transpose of A (n rows of m columns): its rows' columns ascend */
static inline int mk_amg_transpose_(const mk_csr *A, int m, mk_csr *T)
{
    memset(T, 0, sizeof *T);
    const long nz = A->rowptr[A->n];
    T->rowptr = calloc((size_t)m + 1, sizeof(int)), T->col = malloc(sizeof(int) * (size_t)(nz ? nz : 1));
    T->val = malloc(sizeof(double) * (size_t)(nz ? nz : 1));
    int *pos = malloc(sizeof(int) * (size_t)(m ? m : 1));
    if (!T->rowptr || !T->col || !T->val || !pos) { free(pos), mk_csr_free(T); return -1; }
    for (long k = 0; k < nz; k++) T->rowptr[A->col[k] + 1]++;
    for (int i = 0; i < m; i++) T->rowptr[i + 1] += T->rowptr[i];
    memcpy(pos, T->rowptr, sizeof(int) * (size_t)m);
    for (int i = 0; i < A->n; i++)
        for (int k = A->rowptr[i]; k < A->rowptr[i + 1]; k++) {
            const int p = pos[A->col[k]]++;
            T->col[p] = i, T->val[p] = A->val[k];
        }
    T->n = m;
    free(pos);
    return 0;
}

/* ---- strength and aggregates ---- */
typedef struct { const mk_csr *A; const int *dp, *dn; const double *dd; double theta, sc; } mk_amg_strc_;
static inline void mk_amg_dd_blk_(const mk_csr *A, const int *dp, const int *dn, double sc, double *dd, long i0, long i1)
{
    for (long i = i0; i < i1; i++) {
        double s = 0;
        for (int r = dp[i]; r < dp[i + 1]; r++)
            for (int k = A->rowptr[r]; k < A->rowptr[r + 1]; k++)
                if (dn[A->col[k]] == i) s += (sc * A->val[k]) * (sc * A->val[k]);
        dd[i] = sqrt(s);
    }
}
/* node i's strong neighbours, in the order its rows meet them */
static inline int mk_amg_str_row_(const void *c, long i, mk_ab_ *b, long s0)
{
    const mk_amg_strc_ *q = c;
    const mk_csr *A = q->A;
    const int *dp = q->dp, *dn = q->dn;
    if (mk_ab_reserve_(b, (long)(A->rowptr[dp[i + 1]] - A->rowptr[dp[i]]))) return -1;
    for (int r = dp[i]; r < dp[i + 1]; r++)
        for (int k = A->rowptr[r]; k < A->rowptr[r + 1]; k++) {
            const int j = dn[A->col[k]];
            if (j != i) mk_ab_put_(b, s0, j, (q->sc * A->val[k]) * (q->sc * A->val[k]));
        }
#if defined(MK_MUTATE) && MK_MUTATE == 517
    const double theta = 0; /* planted fault: theta ignored */
#else
    const double theta = q->theta;
#endif
    /* the weak ones dropped and the row closed up; every mark of this row is moved to at most its new end, so no later row
       of the block reads a dropped or moved entry as its own */
    long w = s0;
    for (long k = s0; k < b->pos; k++) {
        const int j = b->ci[k];
        if (b->v[k] > theta * theta * q->dd[i] * q->dd[j]) b->ci[w] = j, b->v[w] = b->v[k], b->mark[j] = w + 1, w++;
#if !(defined(MK_MUTATE) && MK_MUTATE == 524) /* planted fault 524: a dropped entry's mark left in place */
        else b->mark[j] = 0;
#endif
    }
    b->pos = w;
    return 0;
}
/* the strength graph S of nnode nodes (dp: each node's unknowns, dn: each unknown's node): row i node i's strong
   neighbours in the order its rows meet them, each with |A_ij|_F^2. A's entries are taken times a power of two that brings
   the largest finite one near 1 when it lies past 2^400 or under 2^-400 (1 otherwise), so the squares neither overflow nor
   underflow and the test is the same at any scale of A (the scaling is exact, so it changes no decision). 0, or -1 for no
   memory */
static inline int mk_amg_strength_(const mk_csr *A, int nnode, const int *dp, const int *dn, double theta, mk_csr *S)
{
    memset(S, 0, sizeof *S);
    double *dd = malloc(sizeof(double) * (size_t)(nnode ? nnode : 1)), amax = 0;
    if (!dd) return -1;
    for (int k = 0; k < A->rowptr[A->n]; k++)
        if (isfinite(A->val[k])) amax = fmax(amax, fabs(A->val[k]));
#if defined(MK_MUTATE) && MK_MUTATE == 680
    const double sc = 1; /* planted fault: the squares at A's own scale */
#elif defined(MK_MUTATE) && MK_MUTATE == 1041
    const double sc = amax > 0x1p400 || (amax > 0 && amax < 0x1p-400) ? ldexp(1.0, -ilogb(amax)) : 1; /* planted fault 1041: past 2^1023 */
#else
    const double sc = amax > 0x1p400 || (amax > 0 && amax < 0x1p-400) ? ldexp(1.0, -ilogb(amax) > 1023 ? 1023 : -ilogb(amax)) : 1;
#endif
    MK_KR_FOR_(nnode, i0, i1, mk_amg_dd_blk_(A, dp, dn, sc, dd, i0, i1));
    const mk_amg_strc_ q = {A, dp, dn, dd, theta, sc};
    const int r = mk_amg_rows_(nnode, nnode, mk_amg_str_row_, &q, 0, S);
    free(dd);
    return r;
}
/* the aggregates of nnode nodes by strength in A: agg[i] each node's, or -1 for a node with no unknowns and, when first
   (the caller's own level), for a node with no strong neighbour (a held unknown kept as an identity row, a decoupled one:
   the smoother serves it, no coarse level carries it). On a coarser level such a node is a piece of the body the rest does
   not reach, and keeps an aggregate of its own so the coarse solve reaches it. Returns their number, or -1 for no memory */
static inline int mk_amg_aggregate_(const mk_csr *A, int nnode, const int *dp, const int *dn, double theta, int first, int *agg)
{
    int *a2 = malloc(sizeof(int) * (size_t)(nnode ? nnode : 1));
    mk_csr S = {0};
    int na = -1;
    if (!a2 || mk_amg_strength_(A, nnode, dp, dn, theta, &S)) goto out;
    const int *sp = S.rowptr, *sc = S.col;
    na = 0;
    for (int i = 0; i < nnode; i++) agg[i] = -1;
    for (int i = 0; i < nnode; i++) { /* 1: a node whose strong neighbours are all free founds an aggregate with them */
        if (agg[i] >= 0 || sp[i + 1] == sp[i]) continue;
        int ok = 1;
        for (int k = sp[i]; k < sp[i + 1] && ok; k++) ok = agg[sc[k]] < 0;
        if (!ok) continue;
        agg[i] = na;
        for (int k = sp[i]; k < sp[i + 1]; k++) agg[sc[k]] = na;
        na++;
    }
    memcpy(a2, agg, sizeof(int) * (size_t)nnode);
#if !(defined(MK_MUTATE) && MK_MUTATE == 510) /* planted fault 510: no second pass */
    for (int i = 0; i < nnode; i++) /* 2: the rest join a neighbour's aggregate from pass 1 */
        if (agg[i] < 0)
            for (int k = sp[i]; k < sp[i + 1]; k++)
                if (agg[sc[k]] >= 0) { a2[i] = agg[sc[k]]; break; }
#endif
    for (int i = 0; i < nnode; i++) { /* 3: what is left, with its free strong neighbours (alone if it has none) */
#if defined(MK_MUTATE) && MK_MUTATE == 529
        if (a2[i] >= 0 || (first && 0)) continue; /* planted fault: an isolated node its own aggregate on every level */
#else
        if (a2[i] >= 0 || dp[i + 1] == dp[i] || (first && sp[i + 1] == sp[i])) continue;
#endif
        a2[i] = na;
        for (int k = sp[i]; k < sp[i + 1]; k++)
            if (a2[sc[k]] < 0) a2[sc[k]] = na;
        na++;
    }
    memcpy(agg, a2, sizeof(int) * (size_t)nnode);
out:
    free(a2), mk_csr_free(&S);
    return na;
}

/* each aggregate's rows of B orthonormalized: Q (column-major per aggregate, nd x nb from Q + ap[a] nb), kc[a] columns
   kept, Rc = Q^T B (nb x nb per aggregate) */
static inline void mk_amg_qr_blk_(const int *ap, const int *al, const double *B, int nb, double *Q, double *Rc, int *kc, long a0, long a1)
{
    for (long a = a0; a < a1; a++) {
        const int nd = ap[a + 1] - ap[a], *rows = al + ap[a];
        double *q = Q + (size_t)ap[a] * (size_t)nb;
        int k = 0;
        for (int t = 0; t < nb; t++) {
            double *v = q + (size_t)k * (size_t)nd, n0 = 0;
            for (int r = 0; r < nd; r++) v[r] = B[(size_t)rows[r] * (size_t)nb + (size_t)t], n0 += v[r] * v[r];
#if defined(MK_MUTATE) && MK_MUTATE == 1042
            if (0) { /* planted fault 1042: a column past the range left unscaled */
#else
            if (!isfinite(n0) || n0 < 0x1p-900) {
#endif
                double vmax = 0;
                for (int r = 0; r < nd; r++) vmax = fmax(vmax, fabs(v[r]));
                if (vmax > 0 && isfinite(vmax)) {
                    n0 = 0;
                    for (int r = 0; r < nd; r++) v[r] /= vmax, n0 += v[r] * v[r];
                }
            }
            for (int rep = 0; rep < 2; rep++)
                for (int j = 0; j < k; j++) {
                    const double *u = q + (size_t)j * (size_t)nd;
                    double s = 0;
                    for (int r = 0; r < nd; r++) s += u[r] * v[r];
                    for (int r = 0; r < nd; r++) v[r] -= s * u[r];
                }
            double nv = 0;
            for (int r = 0; r < nd; r++) nv += v[r] * v[r];
            if (!(nv > 1e-14 * n0) || !(nv > 0)) continue;
            nv = sqrt(nv);
#if !(defined(MK_MUTATE) && MK_MUTATE == 511) /* planted fault 511: columns not normalized */
            for (int r = 0; r < nd; r++) v[r] /= nv;
#endif
            k++;
        }
        kc[a] = k;
        for (int j = 0; j < k; j++)
            for (int t = 0; t < nb; t++) {
                double s = 0;
                for (int r = 0; r < nd; r++) s += q[(size_t)j * (size_t)nd + (size_t)r] * B[(size_t)rows[r] * (size_t)nb + (size_t)t];
                Rc[((size_t)a * (size_t)nb + (size_t)j) * (size_t)nb + (size_t)t] = s;
            }
    }
}
/* the tentative prolongator T (n rows of *nc columns) of the aggregates agg of nnode nodes (unknowns dp), the coarse
   near-null space *Bc (*nc rows of nb) and the coarse nodes' unknowns *cp (na + 1) */
static inline int mk_amg_tent_(int n, int nnode, const int *dp, const int *agg, int na, const double *B, int nb, mk_csr *T, int *nc, double **Bc,
                               int **cp)
{
    memset(T, 0, sizeof *T);
    *Bc = NULL, *cp = NULL;
    int *ap = calloc((size_t)na + 1, sizeof(int)), *al = malloc(sizeof(int) * (size_t)(n ? n : 1)), *kc = malloc(sizeof(int) * (size_t)(na ? na : 1));
    int *pos = malloc(sizeof(int) * (size_t)(na ? na : 1)), *slot = malloc(sizeof(int) * (size_t)(n ? n : 1)), ret = -1;
    double *Q = malloc(sizeof(double) * (size_t)(n ? n : 1) * (size_t)nb), *Rc = malloc(sizeof(double) * (size_t)(na ? na : 1) * (size_t)nb * (size_t)nb);
    *cp = malloc(sizeof(int) * ((size_t)na + 1));
    if (!ap || !al || !kc || !pos || !slot || !Q || !Rc || !*cp) goto out;
    for (int i = 0; i < nnode; i++)
        if (agg[i] >= 0) ap[agg[i] + 1] += dp[i + 1] - dp[i];
    for (int a = 0; a < na; a++) ap[a + 1] += ap[a];
    memcpy(pos, ap, sizeof(int) * (size_t)na);
    for (int i = 0; i < nnode; i++)
        for (int r = dp[i]; r < dp[i + 1] && agg[i] >= 0; r++) al[pos[agg[i]]++] = r;
    MK_KR_FOR_(na, a0, a1, mk_amg_qr_blk_(ap, al, B, nb, Q, Rc, kc, a0, a1));
    (*cp)[0] = 0;
    for (int a = 0; a < na; a++) (*cp)[a + 1] = (*cp)[a] + kc[a];
    *nc = (*cp)[na];
    T->rowptr = calloc((size_t)n + 1, sizeof(int));
    if (!T->rowptr) goto out;
    for (int a = 0; a < na; a++)
        for (int r = ap[a]; r < ap[a + 1]; r++) slot[al[r]] = r - ap[a], T->rowptr[al[r] + 1] = kc[a];
    long tot = 0;
    for (int i = 0; i < n; i++) tot += T->rowptr[i + 1], T->rowptr[i + 1] = (int)(tot <= INT_MAX ? tot : 0);
    if (tot > INT_MAX) goto out;
    T->col = malloc(sizeof(int) * (size_t)(T->rowptr[n] ? T->rowptr[n] : 1)), T->val = malloc(sizeof(double) * (size_t)(T->rowptr[n] ? T->rowptr[n] : 1));
    *Bc = malloc(sizeof(double) * (size_t)(*nc ? *nc : 1) * (size_t)nb);
    if (!T->col || !T->val || !*Bc) goto out;
    T->n = n;
    for (int i = 0; i < nnode; i++) {
        if (agg[i] < 0) continue; /* its rows of T empty */
        const int a = agg[i], nd = ap[a + 1] - ap[a];
        for (int r = dp[i]; r < dp[i + 1]; r++)
            for (int c = 0; c < kc[a]; c++)
                T->col[T->rowptr[r] + c] = (*cp)[a] + c,
                T->val[T->rowptr[r] + c] = Q[(size_t)ap[a] * (size_t)nb + (size_t)c * (size_t)nd + (size_t)slot[r]];
    }
    for (int a = 0; a < na; a++)
        for (int j = 0; j < kc[a]; j++)
            for (int t = 0; t < nb; t++) {
                const double b = Rc[((size_t)a * (size_t)nb + (size_t)j) * (size_t)nb + (size_t)t];
#if !(defined(MK_MUTATE) && MK_MUTATE == 1138) /* planted fault: accept an overflowing coarse coefficient */
                if (!isfinite(b)) goto out;
#endif
                (*Bc)[((size_t)(*cp)[a] + (size_t)j) * (size_t)nb + (size_t)t] = b;
            }
    ret = 0;
out:
    if (ret) mk_csr_free(T), free(*Bc), free(*cp), *Bc = NULL, *cp = NULL;
    free(ap), free(al), free(kc), free(pos), free(slot), free(Q), free(Rc);
    return ret;
}

/* each unknown's node */
static inline void mk_amg_dn_(const int *dp, int nnode, int *dn)
{
    for (int i = 0; i < nnode; i++)
        for (int r = dp[i]; r < dp[i + 1]; r++) dn[r] = i;
}

static inline void mk_amg_level_free_(mk_amg_level *L)
{
    mk_csr_free(&L->A), mk_csr_free(&L->P), mk_csr_free(&L->R);
    free(L->dinv), free(L->r), free(L->d), free(L->w), free(L->b), free(L->x);
    memset(L, 0, sizeof *L);
}
static inline void mk_amg_free(mk_amg *G)
{
    for (int l = 0; l < MK_AMG_MAXLEV; l++) mk_amg_level_free_(G->L + l);
    free(G->ch), free(G->piv);
    G->ch = NULL, G->piv = NULL, G->nl = 0, G->A0 = NULL;
}

/* the coarsest level factored densely (G->ch), or left to the smoother: Cholesky when the level is symmetric to 1e-10
   of its largest diagonal entry (A's lower triangle), else LU with partial pivoting */
static inline int mk_amg_dense_(mk_amg *G, const mk_csr *A)
{
    const int n = A->n;
    double *C = malloc(sizeof(double) * (size_t)(n ? n : 1) * (size_t)(n ? n : 1)), dmax = 0, asym = 0;
    int *piv = NULL;
    if (!C) return -1;
    for (int i = 0; i < n; i++)
        for (int k = A->rowptr[i]; k < A->rowptr[i + 1]; k++)
            if (A->col[k] == i) dmax = fmax(dmax, A->val[k]);
    for (double shift = 0;; shift = shift > 0 ? shift * 10 : 1e-6) { /* 0 (Cholesky only), then 1e-6 up */
        memset(C, 0, sizeof(double) * (size_t)n * (size_t)n);
        for (int i = 0; i < n; i++)
            for (int k = A->rowptr[i]; k < A->rowptr[i + 1]; k++) C[(size_t)i * (size_t)n + (size_t)A->col[k]] = A->val[k];
        if (shift == 0) {
            for (int i = 0; i < n; i++)
                for (int j = 0; j < i; j++) asym = fmax(asym, fabs(C[(size_t)i * (size_t)n + (size_t)j] - C[(size_t)j * (size_t)n + (size_t)i]));
            if (!(asym <= 1e-10 * dmax) && !(piv = malloc(sizeof(int) * (size_t)(n ? n : 1)))) { free(C); return -1; }
#if defined(MK_MUTATE) && MK_MUTATE == 751
            continue; /* planted fault: shifted from the first try, Cholesky too */
#else
            if (piv) continue; /* LU from 1e-6: a singular level can pass LU's own pivot test unshifted */
#endif
        }
#if defined(MK_MUTATE) && MK_MUTATE == 516
        const double s = 0; /* planted fault: no shift */
#else
        const double s = shift;
#endif
        for (int i = 0; i < n; i++) C[(size_t)i * (size_t)n + (size_t)i] += s * dmax;
        int ok = piv ? !mk_lu(C, n, piv) : !mk_chol(C, n);
        for (int j = 0; j < n && ok && !piv; j++) ok = C[(size_t)j * (size_t)n + (size_t)j] * C[(size_t)j * (size_t)n + (size_t)j] > 1e-10 * dmax;
        if (ok) {
            G->ch = C, G->piv = piv, G->shift = shift;
            return 0;
        }
        if (shift > 1e-3) break;
    }
    free(C), free(piv);
    return 0;
}

static inline int mk_amg_lev_alloc_(mk_amg *G, int l)
{
    mk_amg_level *L = G->L + l;
    const mk_csr *A = mk_amg_op_(G, l);
    const size_t b = sizeof(double) * (size_t)(A->n ? A->n : 1);
    L->n = A->n;
    L->dinv = malloc(b), L->r = malloc(b), L->d = malloc(b), L->w = malloc(b);
    if (l) L->b = malloc(b), L->x = malloc(b);
    if (!L->dinv || !L->r || !L->d || !L->w || (l && (!L->b || !L->x))) return -1;
    MK_KR_FOR_(A->n, i0, i1, mk_ch_dinv_blk_(A, L->dinv, i0, i1));
    L->lmax = mk_cheb_lmax_(A, L->dinv, G->o.cheb.power_its, L->r, L->w);
    return 0;
}

static inline int mk_amg_opts_ok_(const mk_amg_opts *o)
{
    return o->theta >= 0 && isfinite(o->theta) && isfinite(o->omega) && o->stall > 0 && o->stall <= 1 && o->coarse >= 1 && o->dense_max >= 0 &&
           o->dense_max <= 46340 && o->max_levels >= 1 && o->max_levels <= MK_AMG_MAXLEV && mk_cheb_opts_ok_(&o->cheb);
}

/* the hierarchy of a square A: S NULL or a matrix of A's size whose entries give the first level's strength in A's place
   (its other levels use their own operators); nnode nodes with unknowns dp (dp[0] 0, never falling, dp[nnode] = A->n;
   NULL: one unknown a node, nnode A->n); B and nb as above (finite entries; NULL: the constants, nb then 1); opt NULL for
   mk_amg_defaults. 0, or -1 as above. */
static inline int mk_amg_build(mk_amg *G, const mk_csr *A, const mk_csr *S, int nnode, const int *dp, int nb, const double *B, const mk_amg_opts *opt)
{
    memset(G, 0, sizeof *G);
    G->o = opt ? *opt : mk_amg_defaults();
    if (!A || A->n < 0 || !mk_amg_opts_ok_(&G->o) || (S && S->n != A->n)) return -1;
    for (int e = 0; e < A->rowptr[A->n]; e++) if (!isfinite(A->val[e])) return -1;
    if (S) for (int e = 0; e < S->rowptr[S->n]; e++) if (!isfinite(S->val[e])) return -1;
    const int n0 = A->n;
    if (!B) nb = 1;
    if (nb < 1 || nb > MK_AMG_MAXNB) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 1137) /* planted fault: accept a nonfinite near-null column */
    if (B) for (size_t i = 0; i < (size_t)n0 * (size_t)nb; i++) if (!isfinite(B[i])) return -1;
#endif
    if (!dp) nnode = n0;
    if (nnode < 0) return -1;
    if (dp) {
        if (dp[0] != 0 || dp[nnode] != n0) return -1;
        for (int i = 0; i < nnode; i++)
            if (dp[i + 1] < dp[i]) return -1;
    }
    G->A0 = A;
    int *dpl = NULL, *dnl = malloc(sizeof(int) * (size_t)(n0 ? n0 : 1)), ret = -1;
    double *Bl = NULL;
    if (!dnl) return -1;
    if (!dp) {
        dpl = malloc(sizeof(int) * ((size_t)n0 + 1));
        if (!dpl) goto out;
        for (int i = 0; i <= n0; i++) dpl[i] = i;
    }
    if (!B) {
        Bl = malloc(sizeof(double) * (size_t)(n0 ? n0 : 1));
        if (!Bl) goto out;
        for (int i = 0; i < n0; i++) Bl[i] = 1;
    }
    const int *dpc = dp ? dp : dpl;
    const double *Bcur = B ? B : Bl;
    mk_amg_dn_(dpc, nnode, dnl);
    for (int l = 0;; l++) {
        if (mk_amg_lev_alloc_(G, l)) goto out;
        G->nl = l + 1;
        mk_amg_level *L = G->L + l;
        const mk_csr *Al = mk_amg_op_(G, l);
        const int n = Al->n;
        int *agg = NULL, na = 0;
        if (n > G->o.coarse && l < G->o.max_levels - 1) {
            agg = malloc(sizeof(int) * (size_t)(nnode ? nnode : 1));
            if (!agg) goto out;
            na = mk_amg_aggregate_(l == 0 && S ? S : Al, nnode, dpc, dnl, G->o.theta, l == 0, agg);
            if (na < 0) { free(agg); goto out; }
        }
        if (!agg || na < 1 || (double)nb * na > G->o.stall * n) { /* coarse enough, or the coarsening stalled */
            free(agg);
            if (n <= G->o.dense_max && mk_amg_dense_(G, Al)) goto out;
            break;
        }
        mk_csr T = {0}, AT = {0}, AP = {0};
        int nc, *cp;
        double *Bc;
        if (mk_amg_tent_(n, nnode, dpc, agg, na, Bcur, nb, &T, &nc, &Bc, &cp)) { free(agg); goto out; }
        free(agg);
        if (mk_amg_mul_(Al, &T, nc, 0, &AT)) { mk_csr_free(&T), free(Bc), free(cp); goto out; }
#if defined(MK_MUTATE) && MK_MUTATE == 512
        const mk_amg_addc_ q = {&T, &AT, L->dinv, G->o.omega / L->lmax}; /* planted fault: the smoothing's sign */
#else
        const mk_amg_addc_ q = {&T, &AT, L->dinv, -G->o.omega / L->lmax};
#endif
        int bad = mk_amg_rows_(n, nc, mk_amg_add_row_, &q, 1, &L->P);
        mk_csr_free(&AT);
        bad = bad || mk_amg_transpose_(&L->P, nc, &L->R);
#if defined(MK_MUTATE) && MK_MUTATE == 513
        mk_csr Tt = {0};
        bad = bad || mk_amg_transpose_(&T, nc, &Tt) || mk_amg_mul_(Al, &T, nc, 0, &AP) || mk_amg_mul_(&Tt, &AP, nc, 1, &G->L[l + 1].A); /* planted fault: T^T A T */
        mk_csr_free(&Tt), mk_csr_free(&AP);
#else
        bad = bad || mk_amg_mul_(Al, &L->P, nc, 0, &AP) || mk_amg_mul_(&L->R, &AP, nc, 1, &G->L[l + 1].A);
        mk_csr_free(&AP);
#endif
        mk_csr_free(&T);
        L->nc = nc;
        free(dpl), free(Bl);
        dpl = cp, Bl = Bc, dpc = cp, Bcur = Bc, nnode = na;
        if (bad) goto out;
        free(dnl);
        dnl = malloc(sizeof(int) * (size_t)(nc ? nc : 1));
        if (!dnl) goto out;
        mk_amg_dn_(dpc, nnode, dnl);
    }
    ret = 0;
out:
    free(dpl), free(dnl), free(Bl);
    if (ret) mk_amg_free(G);
    return ret;
}

static inline void mk_amg_resid_blk_(const mk_csr *A, const double *b, const double *x, double *w, long i0, long i1)
{
    for (long i = i0; i < i1; i++) {
        double s = 0;
        for (int e = A->rowptr[i]; e < A->rowptr[i + 1]; e++) s += A->val[e] * x[A->col[e]];
        w[i] = b[i] - s;
    }
}
static inline void mk_amg_corr_blk_(const mk_csr *P, const double *xc, double *x, long i0, long i1)
{
    for (long i = i0; i < i1; i++) {
        double s = 0;
        for (int e = P->rowptr[i]; e < P->rowptr[i + 1]; e++) s += P->val[e] * xc[P->col[e]];
        x[i] += s;
    }
}
/* x = level l's cycle on b; 0, or -1 for a non-finite coarse solve */
static inline int mk_amg_cycle_(mk_amg *G, int l, const double *b, double *x)
{
    mk_amg_level *L = G->L + l;
    const mk_csr *A = mk_amg_op_(G, l);
    const int n = A->n;
    if (l == G->nl - 1) {
        if (!G->ch) {
            mk_cheb_run_(A, L->dinv, L->lmax, &G->o.cheb, b, x, 1, 4 * G->o.cheb.deg, L->r, L->d, L->w);
            return 0;
        }
        if (n) memcpy(x, b, sizeof(double) * (size_t)n);
        return G->piv ? mk_lu_solve(G->ch, n, G->piv, x) : mk_chol_solve(G->ch, n, x);
    }
    mk_amg_level *N = L + 1;
    mk_cheb_run_(A, L->dinv, L->lmax, &G->o.cheb, b, x, 1, G->o.cheb.deg, L->r, L->d, L->w);
    MK_KR_FOR_(n, i0, i1, mk_amg_resid_blk_(A, b, x, L->w, i0, i1));
    mk_kr_matvec_(&L->R, L->w, N->b);
    if (mk_amg_cycle_(G, l + 1, N->b, N->x)) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 515) /* planted fault 515: the coarse correction left out */
    MK_KR_FOR_(n, i0, i1, mk_amg_corr_blk_(&L->P, N->x, x, i0, i1));
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 514) /* planted fault 514: no smoothing after the correction */
    mk_cheb_run_(A, L->dinv, L->lmax, &G->o.cheb, b, x, 0, G->o.cheb.deg, L->r, L->d, L->w);
#endif
    return 0;
}
/* z = one V-cycle on A z = r from z = 0: an mk_op_fn (G an mk_amg *) for mk_cg_pc, mk_bicgstab_pc and mk_gmres_op. 0, or
   -1 for an empty hierarchy or a non-finite coarse solve. */
static inline int mk_amg_pc(void *G, const double *r, double *z)
{
    mk_amg *g = G;
    if (!g->nl || !g->A0) return -1;
    return mk_amg_cycle_(g, 0, r, z);
}
#endif
