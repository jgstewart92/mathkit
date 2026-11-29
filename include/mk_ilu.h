/* mathkit: incomplete LU factorization of a sparse matrix, a preconditioner for the nonsymmetric Krylov solvers:
   mk_ilu_pc, with the factor as its context, serves mk_bicgstab_pc (mk_sparse.h) and mk_gmres_op (mk_krylov.h).

   A ~ L U, L unit lower triangular and U upper triangular on a sparse pattern, in A's order or in reverse
   Cuthill-McKee's.
   - The pattern (MK_ILU_K): ILU(k) by levels of fill (Watts 1981; Saad 2003, section 10.3.3). A's entries and the
     diagonal have level 0; an entry that pivot k makes in row i has level lev(i,k) + lev(k,j) + 1, the least over the
     pivots that make it; the entries of level k or less are kept. ILU(0) keeps A's own pattern; a large enough k gives
     the complete LU.
   - The values: each row by the IKJ elimination on that pattern (Saad 2003, Algorithm 10.4): for each kept k < i in
     order, l_ik = w_k / u_kk, then w_j -= l_ik u_kj over row i's kept entries.
   - ILUT (MK_ILU_T): the pattern by the values, Saad's dual threshold (Saad 1994) on rows measured in their own scale:
     with d_i row i's largest |entry| in A, a multiplier is dropped as the elimination meets it when |l_ik| d_k <
     droptol d_i (|l_ik| d_k / d_i is the multiplier of the rows scaled to unit size, which a dimensionless droptol
     can judge), a U entry when |u_ij| < droptol d_i, and at most fill entries are kept in each row of L and of U (the
     largest at that scaled size, |l_ik| d_k / d_i and |u_ij| / d_i; of equal ones the lower column), the diagonal
     apart. Scaling a row of A scales its row of the factor and changes no decision. droptol 0 and fill n give the
     complete LU.
   - The order (MK_ILU_RCM): the factor is of P A P^T, P the reverse Cuthill-McKee order (Cuthill and McKee 1969,
     reversed as George 1971) of the pattern of A + A^T, each component from a pseudo-peripheral vertex (George and Liu
     1979), neighbours by degree, then index. mk_ilu_pc permutes in and out, so its vectors are in A's order either way.
   - Pivots, in two stages. The first is IC(0)'s rule (mk_sparse.h) with tiny pivots added: a pivot u_ii without the
     sign of its diagonal entry, or within 1e-10 of its row's largest entry (MADE UP), is a breakdown, and the factor is
     made again with each diagonal entry moved s times its row's largest entry away from zero, s 1e-3, 4e-3, ... 0.256
     (Manteuffel 1980's shift, on the row's scale rather than a_ii's, so a zero diagonal entry moves too). For a
     symmetric positive-definite A whose rows' largest entries are their diagonal entries this is IC(0): the same
     pivots (u_ii = l_ii^2), the same shift and, to rounding, the same preconditioner, unless a pivot falls within 1e-10
     of its row's largest entry (IC(0) takes any positive pivot; this shifts). Where a row's largest entry is off the
     diagonal (an SPD A in mixed units, D A D), a shift moves that row by more than IC(0)'s s a_ii, so the pivots, and
     the shift, can differ from IC(0)'s. When no shift keeps every pivot's sign (an indefinite A), the second stage
     runs the ladder again with zero and tiny pivots alone as breakdowns; -1 when neither serves. The factor's shift
     and stage say which was made.
   Every test is relative to its row's scale, so A times a power of two gives the same decisions and the factor scaled
   exactly. Past the doubles' range the elimination itself would leave it (S [[1, 1], [-1, 1]] at S 2^1023 has u_22 =
   2^1024, whose reciprocal is 0): a value of L or U or a pivot not finite, or a pivot's reciprocal not finite, makes
   the factor of A times the power of two that puts A's largest entry in [1/2, 1) (2^1023 at most, for a tinier A),
   the same decisions on values in range; the factor's scale says which, and mk_ilu_pc multiplies r by it. A factor
   whose elimination stays in range is made as before, bit for bit.

   Threads: none. The factorization and the triangular solves are serial: a level of the solves (rows that do not
   depend on each other) held well under a microsecond of work on every system measured (README). A factor in A's
   order is only read by mk_ilu_pc, so threads may share it; one in reverse Cuthill-McKee's order writes its work
   vector, so it serves one thread at a time.

   Return codes: 0, or -1 for a bad argument, a non-finite entry, no memory, more than INT_MAX entries in L or U, or a
   breakdown no shift serves (the factor is then empty; mk_ilu_free is safe either way). Header only, C23. */
#ifndef MK_ILU_H
#define MK_ILU_H
#include "mk_sparse.h"
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

enum { MK_ILU_K = 0, MK_ILU_T = 1 };         /* ILU(k) by levels of fill; ILUT by the values */
enum { MK_ILU_NATURAL = 0, MK_ILU_RCM = 1 }; /* A's own order; reverse Cuthill-McKee */

typedef struct {
    int kind;       /* MK_ILU_K (the default) or MK_ILU_T */
    int level;      /* ILU(k)'s k: 0 (the default) is ILU(0) */
    double droptol; /* ILUT: the drop threshold, in each row's own scale (MADE UP: 1e-3) */
    int fill;       /* ILUT: at most this many entries kept in a row of L and in a row of U, the diagonal apart (MADE UP: 10) */
    int order;      /* MK_ILU_NATURAL (the default) or MK_ILU_RCM */
} mk_ilu_opts;
static inline mk_ilu_opts mk_ilu_defaults(void) { return (mk_ilu_opts){MK_ILU_K, 0, 1e-3, 10, MK_ILU_NATURAL}; }

typedef struct {
    int n;
    int *lp, *lc, *up, *uc; /* L's strict lower part and U's strict upper part by rows (n + 1 starts), columns ascending */
    double *lv, *uv, *dinv; /* their values; 1 / u_ii */
    int *perm;              /* MK_ILU_RCM: the factor's row i is A's row perm[i]; NULL in A's order */
    double *w;              /* MK_ILU_RCM: the solve's work vector, n values */
    long nnz;               /* entries of L and U, the diagonal once */
    double shift;           /* the shift the factor took, a share of each row's largest entry (0: none) */
    int stage;              /* 1: every pivot has its diagonal entry's sign; 2: not (the second stage) */
    double scale;           /* the factor is of A times this power of two: 1, or (A's elimination past the doubles)
                               the one that puts A's largest entry in [1/2, 1) */
} mk_ilu;

static inline void mk_ilu_free(mk_ilu *F)
{
    free(F->lp), free(F->lc), free(F->up), free(F->uc), free(F->lv), free(F->uv), free(F->dinv), free(F->perm), free(F->w);
    memset(F, 0, sizeof *F);
}

/* a pivot within this share of its row's largest entry is a breakdown (MADE UP) */
#define MK_ILU_PIVTOL_ 1e-10

/* ---- small pieces ---- */
/* c[0..m) ascending, v (NULL or) carried along: shell sort, no column twice */
static inline void mk_ilu_sort_(int *c, double *v, long m)
{
    static const long gaps[] = {701, 301, 132, 57, 23, 10, 4, 1};
    for (int g = 0; g < 8; g++) {
        const long h = gaps[g];
        for (long i = h; i < m; i++) {
            const int x = c[i];
            const double y = v ? v[i] : 0;
            long k = i;
            for (; k >= h && c[k - h] > x; k -= h) {
                c[k] = c[k - h];
                if (v) v[k] = v[k - h];
            }
            c[k] = x;
            if (v) v[k] = y;
        }
    }
}
/* a binary min-heap of columns */
static inline void mk_ilu_hpush_(int *h, int *nh, int x)
{
    int k = (*nh)++;
    while (k > 0) {
        const int p = (k - 1) / 2;
        if (h[p] <= x) break;
        h[k] = h[p], k = p;
    }
    h[k] = x;
}
static inline int mk_ilu_hpop_(int *h, int *nh)
{
    const int top = h[0], m = --*nh, x = h[m];
    int k = 0;
    for (;;) {
        int c = 2 * k + 1;
        if (c >= m) break;
        if (c + 1 < m && h[c + 1] < h[c]) c++;
        if (x <= h[c]) break;
        h[k] = h[c], k = c;
    }
    if (m > 0) h[k] = x;
    return top;
}
/* a growing array of columns, and of values with vals */
typedef struct { int *c; double *v; long m, cap; } mk_ilu_buf_;
static inline int mk_ilu_grow_(mk_ilu_buf_ *b, long more, int vals)
{
    if (b->m + more <= b->cap) return 0;
    long cap = 2 * b->cap > b->m + more ? 2 * b->cap : b->m + more;
    if (cap < 64) cap = 64;
    int *c = realloc(b->c, sizeof(int) * (size_t)cap);
    if (!c) return -1;
    b->c = c;
    if (vals) {
        double *v = realloc(b->v, sizeof(double) * (size_t)cap);
        if (!v) return -1;
        b->v = v;
    }
    b->cap = cap;
    return 0;
}

/* ---- reverse Cuthill-McKee on the pattern of A + A^T ---- */
/* the adjacency of A + A^T without the diagonal: rows sorted, no column twice */
static inline int mk_ilu_adj_(const mk_csr *A, int **app, int **aip)
{
    const int n = A->n;
    int *deg = calloc((size_t)n + 1, sizeof(int)), *ap = malloc(sizeof(int) * ((size_t)n + 1)), *ai = NULL;
    if (!deg || !ap) { free(deg), free(ap); return -1; }
    for (int i = 0; i < n; i++)
        for (int e = A->rowptr[i]; e < A->rowptr[i + 1]; e++)
            if (A->col[e] != i) deg[i]++, deg[A->col[e]]++;
    long t = 0;
    for (int i = 0; i < n; i++) t += deg[i];
    if (t > INT_MAX) { free(deg), free(ap); return -1; }
    ai = malloc(sizeof(int) * (size_t)(t ? t : 1));
    if (!ai) { free(deg), free(ap); return -1; }
    ap[0] = 0;
    for (int i = 0; i < n; i++) ap[i + 1] = ap[i] + deg[i], deg[i] = ap[i];
    for (int i = 0; i < n; i++)
        for (int e = A->rowptr[i]; e < A->rowptr[i + 1]; e++) {
            const int j = A->col[e];
            if (j != i) ai[deg[i]++] = j, ai[deg[j]++] = i;
        }
    int k = 0; /* sorted, repeats dropped, rows packed */
    for (int i = 0; i < n; i++) {
        const int r0 = ap[i], r1 = ap[i + 1];
        mk_ilu_sort_(ai + r0, NULL, r1 - r0);
        ap[i] = k;
        for (int e = r0; e < r1; e++)
            if (e == r0 || ai[e] != ai[e - 1]) ai[k++] = ai[e];
    }
    ap[n] = k;
    free(deg);
    *app = ap, *aip = ai;
    return 0;
}
/* the BFS levels from r over the unnumbered vertices (num[v] < 0) of r's component: q gets them level by level, stamp
   marks them; returns the number of levels, *nq the vertices, *last0 where the last level starts in q */
static inline int mk_ilu_bfs_(const int *ap, const int *ai, const int *num, int *stamp, int st, int r, int *q, int *nq, int *last0)
{
    int h = 0, t = 0, nlev = 0;
    q[t++] = r, stamp[r] = st;
    *last0 = 0;
    while (h < t) {
        const int e0 = t;
        *last0 = h, nlev++;
        for (; h < e0; h++) {
            const int v = q[h];
            for (int e = ap[v]; e < ap[v + 1]; e++) {
                const int u = ai[e];
                if (num[u] < 0 && stamp[u] != st) stamp[u] = st, q[t++] = u;
            }
        }
    }
    *nq = t;
    return nlev;
}
/* perm[k] = the vertex numbered k: Cuthill-McKee from a pseudo-peripheral vertex of each component (George and Liu
   1979: from the component's lowest-numbered vertex, then the vertex of least degree, then lowest index, of the last
   BFS level while the levels grow), each vertex's unnumbered neighbours by degree, then index; the whole order
   reversed. 0, or -1 for no memory */
static inline int mk_ilu_rcm_(const mk_csr *A, int *perm)
{
    const int n = A->n;
    int *ap, *ai;
    if (mk_ilu_adj_(A, &ap, &ai)) return -1;
    int *num = malloc(sizeof(int) * (size_t)(n ? n : 1)), *stamp = malloc(sizeof(int) * (size_t)(n ? n : 1)),
        *q = malloc(sizeof(int) * (size_t)(n ? n : 1));
    if (!num || !stamp || !q) { free(ap), free(ai), free(num), free(stamp), free(q); return -1; }
    for (int i = 0; i < n; i++) num[i] = -1, stamp[i] = -1;
    int pos = 0, st = 0;
    for (int s = 0; s < n; s++) {
        if (num[s] >= 0) continue;
        int r = s, nq, l0;
        int nlev = mk_ilu_bfs_(ap, ai, num, stamp, st++, r, q, &nq, &l0);
        for (;;) {
            int x = -1;
            for (int k = l0; k < nq; k++) {
                const int v = q[k], dv = ap[v + 1] - ap[v];
                if (x < 0 || dv < ap[x + 1] - ap[x] || (dv == ap[x + 1] - ap[x] && v < x)) x = v;
            }
            int nq2, l02;
            const int nl2 = mk_ilu_bfs_(ap, ai, num, stamp, st++, x, q, &nq2, &l02);
            if (nl2 <= nlev) break;
            r = x, nlev = nl2, nq = nq2, l0 = l02;
        }
        int h = pos; /* Cuthill-McKee from r */
        perm[pos++] = r, num[r] = 0;
        while (h < pos) {
            const int v = perm[h++], p0 = pos;
            for (int e = ap[v]; e < ap[v + 1]; e++) {
                const int u = ai[e];
                if (num[u] < 0) num[u] = 0, perm[pos++] = u;
            }
            for (int a = p0 + 1; a < pos; a++) { /* by degree, then index */
                const int u = perm[a], du = ap[u + 1] - ap[u];
                int b = a;
                for (; b > p0; b--) {
                    const int y = perm[b - 1], dy = ap[y + 1] - ap[y];
                    if (dy < du || (dy == du && y < u)) break;
                    perm[b] = y;
                }
                perm[b] = u;
            }
        }
    }
#if !(defined(MK_MUTATE) && MK_MUTATE == 908) /* planted fault 908: Cuthill-McKee's order, not reversed */
    for (int i = 0; i < n / 2; i++) {
        const int t = perm[i];
        perm[i] = perm[n - 1 - i], perm[n - 1 - i] = t;
    }
#endif
    free(ap), free(ai), free(num), free(stamp), free(q);
    return 0;
}
/* B = P A P^T: B's row i is A's row perm[i], A's column j at iperm[j], columns ascending */
static inline int mk_ilu_permute_(const mk_csr *A, const int *perm, mk_csr *B)
{
    const int n = A->n;
    const long m = A->rowptr[n];
    int *ip = malloc(sizeof(int) * (size_t)(n ? n : 1));
    B->n = n, B->rowptr = malloc(sizeof(int) * ((size_t)n + 1));
    B->col = malloc(sizeof(int) * (size_t)(m ? m : 1)), B->val = malloc(sizeof(double) * (size_t)(m ? m : 1));
    if (!ip || !B->rowptr || !B->col || !B->val) { free(ip), mk_csr_free(B); return -1; }
    for (int i = 0; i < n; i++) ip[perm[i]] = i;
    long k = 0;
    B->rowptr[0] = 0;
    for (int i = 0; i < n; i++) {
        const int r = perm[i];
        const long k0 = k;
        for (int e = A->rowptr[r]; e < A->rowptr[r + 1]; e++) B->col[k] = ip[A->col[e]], B->val[k++] = A->val[e];
        mk_ilu_sort_(B->col + k0, B->val + k0, k - k0);
        B->rowptr[i + 1] = (int)k;
    }
    free(ip);
    return 0;
}

/* ---- the factorization ---- */
/* each row's largest |entry|, the scale of its pivot test and its shift (the matrix's largest for an empty row) */
static inline void mk_ilu_scales_(const mk_csr *M, double *rs)
{
    const int n = M->n;
    double big = 0;
    for (int i = 0; i < n; i++) {
        double mx = 0;
        for (int e = M->rowptr[i]; e < M->rowptr[i + 1]; e++) mx = fmax(mx, fabs(M->val[e]));
        rs[i] = mx, big = fmax(big, mx);
    }
    for (int i = 0; i < n; i++)
        if (!(rs[i] > 0)) rs[i] = big;
}
/* row i's pivot p after its elimination, d its diagonal entry before it, rs its row's scale: 0 with 1 / p in *dinv, 1
   for a breakdown: |p| within MK_ILU_PIVTOL_ rs, or (stage 1) a sign other than d's; or 2 for A's scale: p not finite
   (A's entries are, so the elimination overflowed: S [[1, 1], [-1, 1]] at S 2^1023 makes u_22 2^1024), or a pivot the
   rule passes whose reciprocal is not (rows under 1 / DBL_MAX) */
static inline int mk_ilu_pivot_(double p, double d, double rs, int stage, double *dinv)
{
#if defined(MK_MUTATE) && MK_MUTATE == 904
    const double t = MK_ILU_PIVTOL_ + 0 * rs; /* planted fault: the pivot test absolute, not relative to its row */
#else
    const double t = MK_ILU_PIVTOL_ * rs;
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 986) /* planted fault 986: an infinite pivot passed (its reciprocal 0) */
    if (!isfinite(p)) return 2;
#endif
    const int ok = stage == 1 && d != 0 ? (d > 0 ? p > t : p < -t) : fabs(p) > t;
    if (!ok) return 1;
    if (!isfinite(1 / p)) return 2;
    *dinv = 1 / p;
    return 0;
}

/* ILU(k)'s pattern: L's and U's columns by rows (lp, lc, up, uc); A's entries and the diagonal at level 0 */
static inline int mk_ilu_pattern_(mk_ilu *F, const mk_csr *M, int k)
{
    const int n = M->n;
    F->lp = malloc(sizeof(int) * ((size_t)n + 1)), F->up = malloc(sizeof(int) * ((size_t)n + 1));
    if (!F->lp || !F->up) return -1;
    F->lp[0] = F->up[0] = 0;
    if (k == 0) {
        long nl = 0, nu = 0;
        for (int i = 0; i < n; i++)
            for (int e = M->rowptr[i]; e < M->rowptr[i + 1]; e++) nl += M->col[e] < i, nu += M->col[e] > i;
        F->lc = malloc(sizeof(int) * (size_t)(nl ? nl : 1)), F->uc = malloc(sizeof(int) * (size_t)(nu ? nu : 1));
        if (!F->lc || !F->uc) return -1;
        nl = nu = 0;
        for (int i = 0; i < n; i++) {
            for (int e = M->rowptr[i]; e < M->rowptr[i + 1]; e++) {
                const int j = M->col[e];
                if (j < i) F->lc[nl++] = j;
                else if (j > i) F->uc[nu++] = j;
            }
            F->lp[i + 1] = (int)nl, F->up[i + 1] = (int)nu;
        }
        return 0;
    }
    /* row by row: lev[j] the least level met so far (INT_MAX: none), the row's L columns taken from a heap in order */
    int *lev = malloc(sizeof(int) * (size_t)(n ? n : 1)), *heap = malloc(sizeof(int) * (size_t)(n ? n : 1)),
        *tch = malloc(sizeof(int) * (size_t)(n ? n : 1)), *ulev = NULL;
    mk_ilu_buf_ L = {0}, U = {0};
    long ulcap = 0;
    int ret = -1;
    if (!lev || !heap || !tch) goto out;
    for (int i = 0; i < n; i++) lev[i] = INT_MAX;
    for (int i = 0; i < n; i++) {
        int nh = 0, nt = 0;
        lev[i] = 0, tch[nt++] = i;
        for (int e = M->rowptr[i]; e < M->rowptr[i + 1]; e++) {
            const int j = M->col[e];
            if (j == i) continue;
            lev[j] = 0, tch[nt++] = j;
            if (j < i) mk_ilu_hpush_(heap, &nh, j);
        }
        while (nh) {
            const int kk = mk_ilu_hpop_(heap, &nh), lk = lev[kk];
            if (mk_ilu_grow_(&L, 1, 0)) goto out;
            L.c[L.m++] = kk;
            for (int f = F->up[kk]; f < F->up[kk + 1]; f++) {
                const int j = U.c[f];
#if defined(MK_MUTATE) && MK_MUTATE == 906
                const long nl = (long)lk + ulev[f]; /* planted fault: a fill entry's level without the + 1 */
#else
                const long nl = (long)lk + ulev[f] + 1;
#endif
                if (nl > k) continue;
                if (lev[j] == INT_MAX) {
                    lev[j] = (int)nl, tch[nt++] = j;
                    if (j < i) mk_ilu_hpush_(heap, &nh, j);
                } else if (nl < lev[j]) lev[j] = (int)nl;
            }
        }
        const long u0 = U.m;
        for (int t = 0; t < nt; t++)
            if (tch[t] > i) {
                if (mk_ilu_grow_(&U, 1, 0)) goto out;
                U.c[U.m++] = tch[t];
            }
        mk_ilu_sort_(U.c + u0, NULL, U.m - u0);
        if (U.m > ulcap) {
            int *nu = realloc(ulev, sizeof(int) * (size_t)U.cap);
            if (!nu) goto out;
            ulev = nu, ulcap = U.cap;
        }
        for (long e = u0; e < U.m; e++) ulev[e] = lev[U.c[e]];
        for (int t = 0; t < nt; t++) lev[tch[t]] = INT_MAX;
        if (L.m > INT_MAX || U.m > INT_MAX) goto out;
        F->lp[i + 1] = (int)L.m, F->up[i + 1] = (int)U.m;
    }
    F->lc = L.c ? L.c : malloc(sizeof(int)), F->uc = U.c ? U.c : malloc(sizeof(int)), L.c = U.c = NULL;
    ret = F->lc && F->uc ? 0 : -1;
out:
    free(lev), free(heap), free(tch), free(ulev), free(L.c), free(U.c);
    return ret;
}
/* the values on the pattern by the IKJ elimination of each row, shift s, pivot test of the stage; w and mark n each,
   mark all zero on entry and on return. 0, 1 for a breakdown, or 2 for A's scale (a pivot as mk_ilu_pivot_ says, or an
   entry of L or U not finite) */
static inline int mk_ilu_numeric_(mk_ilu *F, const mk_csr *M, const double *rs, double s, int stage, double *w, char *mark)
{
    const int n = M->n;
    for (int i = 0; i < n; i++) {
        for (int e = F->lp[i]; e < F->lp[i + 1]; e++) w[F->lc[e]] = 0, mark[F->lc[e]] = 1;
        for (int e = F->up[i]; e < F->up[i + 1]; e++) w[F->uc[e]] = 0, mark[F->uc[e]] = 1;
        w[i] = 0, mark[i] = 1;
        for (int e = M->rowptr[i]; e < M->rowptr[i + 1]; e++) w[M->col[e]] = M->val[e];
        if (s > 0) w[i] += (w[i] < 0 ? -s : s) * rs[i]; /* away from zero, + for a zero diagonal entry */
        const double d = w[i];
        for (int e = F->lp[i]; e < F->lp[i + 1]; e++) {
            const int k = F->lc[e];
#if defined(MK_MUTATE) && MK_MUTATE == 901
            const double l = w[k]; /* planted fault: the multiplier not divided by the pivot */
#else
            const double l = w[k] * F->dinv[k];
#endif
            w[k] = l;
            for (int f = F->up[k]; f < F->up[k + 1]; f++) {
                const int j = F->uc[f];
#if defined(MK_MUTATE) && MK_MUTATE == 900
                if (mark[j] && j != i) w[j] -= l * F->uv[f]; /* planted fault: the diagonal left out of the elimination */
#else
                if (mark[j]) w[j] -= l * F->uv[f];
#endif
            }
        }
        int bad = mk_ilu_pivot_(w[i], d, rs[i], stage, F->dinv + i), over = 0;
        for (int e = F->lp[i]; e < F->lp[i + 1]; e++) F->lv[e] = w[F->lc[e]], mark[F->lc[e]] = 0, over |= !isfinite(F->lv[e]);
        for (int e = F->up[i]; e < F->up[i + 1]; e++) F->uv[e] = w[F->uc[e]], mark[F->uc[e]] = 0, over |= !isfinite(F->uv[e]);
        mark[i] = 0;
        if (over) bad = 2;
        if (bad) return bad;
    }
    return 0;
}

/* ILUT's choice of a row's entries: the larger |v| first, of equal ones the lower column */
typedef struct { double a, v; int c; } mk_ilu_ent_;
static inline int mk_ilu_entcmp_(const void *x, const void *y)
{
    const mk_ilu_ent_ *p = x, *q = y;
    if (p->a != q->a) return p->a > q->a ? -1 : 1;
    return (p->c > q->c) - (p->c < q->c);
}
/* the p largest of e[0..m) into c and v, by column; returns how many */
static inline long mk_ilu_keep_(mk_ilu_ent_ *e, long m, int p, int *c, double *v)
{
    if (m > p) qsort(e, (size_t)m, sizeof *e, mk_ilu_entcmp_), m = p;
    for (long t = 0; t < m; t++) c[t] = e[t].c, v[t] = e[t].v;
    mk_ilu_sort_(c, v, m);
    return m;
}
/* ILUT with shift s and the stage's pivot test: L's and U's patterns and values together. 0, 1 for a breakdown, 2 for
   A's scale (as mk_ilu_numeric_, any value of the row not finite before the drops), -1 for no memory or past INT_MAX
   entries */
static inline int mk_ilut_(mk_ilu *F, const mk_csr *M, const double *rs, double s, int stage, double tau, int p, double *w, char *mark)
{
    const int n = M->n;
    int *heap = malloc(sizeof(int) * (size_t)(n ? n : 1)), *tch = malloc(sizeof(int) * (size_t)(n ? n : 1)), ret = -1;
    mk_ilu_ent_ *ent = malloc(sizeof(mk_ilu_ent_) * (size_t)(n ? n : 1));
    mk_ilu_buf_ L = {0}, U = {0};
    if (!heap || !tch || !ent) goto out;
    F->lp[0] = F->up[0] = 0;
    for (int i = 0; i < n; i++) {
        int nh = 0, nt = 0;
        const double ti = tau * rs[i];
        w[i] = 0, mark[i] = 1;
        for (int e = M->rowptr[i]; e < M->rowptr[i + 1]; e++) {
            const int j = M->col[e];
            w[j] = M->val[e];
            if (j == i) continue;
            mark[j] = 1, tch[nt++] = j;
            if (j < i) mk_ilu_hpush_(heap, &nh, j);
        }
        if (s > 0) w[i] += (w[i] < 0 ? -s : s) * rs[i];
        const double d = w[i];
        long ne = 0;
        while (nh) {
            const int k = mk_ilu_hpop_(heap, &nh);
            const double l = w[k] * F->dinv[k];
            w[k] = l;
#if defined(MK_MUTATE) && MK_MUTATE == 903
            if (fabs(l) < ti) continue; /* planted fault: the multiplier judged in row i's units, not scaled */
#else
            if (fabs(l) * rs[k] < ti) continue; /* dropped: no update from it */
#endif
            ent[ne++] = (mk_ilu_ent_){fabs(l) * rs[k], l, k}; /* chosen by the scaled multiplier, as it was judged */
            for (int f = F->up[k]; f < F->up[k + 1]; f++) {
                const int j = U.c[f];
                if (!mark[j]) {
                    mark[j] = 1, w[j] = 0, tch[nt++] = j;
                    if (j < i) mk_ilu_hpush_(heap, &nh, j);
                }
                w[j] -= l * U.v[f];
            }
        }
        int over = !isfinite(w[i]); /* an overflowed value is never dropped as small (a NaN would be) */
        for (int t = 0; t < nt; t++) over |= !isfinite(w[tch[t]]);
        if (over) {
            for (int t = 0; t < nt; t++) mark[tch[t]] = 0;
            mark[i] = 0, ret = 2;
            goto out;
        }
        if (mk_ilu_grow_(&L, ne < p ? ne : p, 1)) goto out;
        L.m += mk_ilu_keep_(ent, ne, p, L.c + L.m, L.v + L.m);
        ne = 0;
        for (int t = 0; t < nt; t++) {
            const int j = tch[t];
            if (j > i && fabs(w[j]) >= ti) ent[ne++] = (mk_ilu_ent_){fabs(w[j]), w[j], j};
        }
        if (mk_ilu_grow_(&U, ne < p ? ne : p, 1)) goto out;
        U.m += mk_ilu_keep_(ent, ne, p, U.c + U.m, U.v + U.m);
        for (int t = 0; t < nt; t++) mark[tch[t]] = 0;
        mark[i] = 0;
        if (L.m > INT_MAX || U.m > INT_MAX) goto out;
        F->lp[i + 1] = (int)L.m, F->up[i + 1] = (int)U.m;
        const int pr = mk_ilu_pivot_(w[i], d, rs[i], stage, F->dinv + i);
        if (pr) { ret = pr; goto out; }
    }
    free(F->lc), free(F->uc), free(F->lv), free(F->uv);
    F->lc = L.c ? L.c : malloc(sizeof(int)), F->lv = L.v ? L.v : malloc(sizeof(double));
    F->uc = U.c ? U.c : malloc(sizeof(int)), F->uv = U.v ? U.v : malloc(sizeof(double));
    L.c = U.c = NULL, L.v = U.v = NULL;
    ret = F->lc && F->lv && F->uc && F->uv ? 0 : -1;
out:
    free(heap), free(tch), free(ent), free(L.c), free(L.v), free(U.c), free(U.v);
    return ret;
}

/* the factor of a square A (an mk_csr: columns ascending, none twice) with o (NULL: mk_ilu_defaults). 0, or -1 as
   above (F then empty). */
static inline int mk_ilu_build(mk_ilu *F, const mk_csr *A, const mk_ilu_opts *opt)
{
    memset(F, 0, sizeof *F);
    const mk_ilu_opts o = opt ? *opt : mk_ilu_defaults();
    if (!A || A->n < 0 || (o.kind != MK_ILU_K && o.kind != MK_ILU_T) || o.level < 0 || !(o.droptol >= 0) || !isfinite(o.droptol) || o.fill < 0 ||
        (o.order != MK_ILU_NATURAL && o.order != MK_ILU_RCM))
        return -1;
    const int n = A->n;
    for (int e = 0; e < A->rowptr[n]; e++)
        if (!isfinite(A->val[e])) return -1;
    const size_t nn = (size_t)(n ? n : 1);
    mk_csr B = {0}, S = {0};
    double *sv = NULL; /* A's values times the factor's scale, when that is not 1 */
    const mk_csr *M = A;
    double *rs = malloc(sizeof(double) * nn), *w = malloc(sizeof(double) * nn);
    char *mark = calloc(nn, 1);
    int ret = -1;
    if (!rs || !w || !mark) goto out;
    if (o.order == MK_ILU_RCM) {
        if (!(F->perm = malloc(sizeof(int) * nn)) || !(F->w = malloc(sizeof(double) * nn)) || mk_ilu_rcm_(A, F->perm) || mk_ilu_permute_(A, F->perm, &B)) goto out;
        M = &B;
    }
    F->n = n;
    mk_ilu_scales_(M, rs);
    if (!(F->dinv = malloc(sizeof(double) * nn))) goto out;
    if (o.kind == MK_ILU_K) {
        if (mk_ilu_pattern_(F, M, o.level)) goto out;
        const long nl = F->lp[n], nu = F->up[n];
        F->lv = malloc(sizeof(double) * (size_t)(nl ? nl : 1)), F->uv = malloc(sizeof(double) * (size_t)(nu ? nu : 1));
        if (!F->lv || !F->uv) goto out;
    } else if (!(F->lp = malloc(sizeof(int) * ((size_t)n + 1))) || !(F->up = malloc(sizeof(int) * ((size_t)n + 1)))) goto out;
    int fail = 0, scaled = 0, rescale = 0;
    F->scale = 1;
    for (;;) {
#if defined(MK_MUTATE) && MK_MUTATE == 907
        for (int stage = 1; stage <= 1 && ret && !fail && !rescale; stage++) /* planted fault: no second stage, an indefinite A refused */
#else
        for (int stage = 1; stage <= 2 && ret && !fail && !rescale; stage++)
#endif
            for (double s = 0; s < 1; s = s ? 4 * s : 1e-3) {
                int r = o.kind == MK_ILU_K ? mk_ilu_numeric_(F, M, rs, s, stage, w, mark) : mk_ilut_(F, M, rs, s, stage, o.droptol, o.fill, w, mark);
                if (r < 0) { fail = 1; break; }
                if (r == 2 && !scaled) { rescale = 1; break; }
                if (r == 2) r = 1; /* A already at its scale: a breakdown as any other */
                if (r == 0) {
                    F->shift = s, F->stage = stage, ret = 0;
                    break;
                }
#if defined(MK_MUTATE) && MK_MUTATE == 905
                break; /* planted fault: no shift tried */
#endif
            }
        if (!rescale) break;
        /* A's elimination left the doubles: the factor of A 2^-e, e the exponent of its largest entry (2^-e at
           most 2^1023), the same decisions (each relative to its row) on values in range */
        int e = 0;
        double big = 0;
        for (int i = 0; i < n; i++) big = fmax(big, rs[i]);
        (void)frexp(big, &e);
        if (e < -1023) e = -1023;
        const long m = M->rowptr[n];
        if (!(sv = malloc(sizeof(double) * (size_t)(m ? m : 1)))) goto out;
        const double sc = ldexp(1.0, -e);
        for (long k = 0; k < m; k++) sv[k] = M->val[k] * sc;
        S = (mk_csr){n, M->rowptr, M->col, sv};
        M = &S, scaled = 1, rescale = 0, F->scale = sc;
        mk_ilu_scales_(M, rs);
    }
    if (!ret) F->nnz = (long)F->lp[n] + F->up[n] + n;
out:
    free(rs), free(w), free(mark), free(sv), mk_csr_free(&B);
    if (ret) mk_ilu_free(F);
    return ret;
}

/* z = (L U)^-1 r: in the factor's order the forward solve into x, the backward in place, then out by perm (x is z
   itself in A's order) */
static inline void mk_ilu_solve_(const mk_ilu *F, const double *r, double *z, double *x)
{
    const int n = F->n, *perm = F->perm;
#if defined(MK_MUTATE) && MK_MUTATE == 987
    const double sc = 1; /* planted fault 987: the factor's scale left out of r */
#else
    const double sc = F->scale; /* (L U) ~ scale A: z = (L U)^-1 (scale r); r times 1 is r */
#endif
    for (int i = 0; i < n; i++) {
        double s = (perm ? r[perm[i]] : r[i]) * sc;
#if !(defined(MK_MUTATE) && MK_MUTATE == 902) /* planted fault 902: the forward solve without L */
        for (int e = F->lp[i]; e < F->lp[i + 1]; e++) s -= F->lv[e] * x[F->lc[e]];
#endif
        x[i] = s;
    }
    for (int i = n - 1; i >= 0; i--) {
        double s = x[i];
        for (int e = F->up[i]; e < F->up[i + 1]; e++) s -= F->uv[e] * x[F->uc[e]];
        x[i] = s * F->dinv[i];
    }
    if (perm)
#if defined(MK_MUTATE) && MK_MUTATE == 909
        for (int i = 0; i < n; i++) z[i] = x[perm[i]]; /* planted fault: the permutation's inverse taken for it */
#else
        for (int i = 0; i < n; i++) z[perm[i]] = x[i];
#endif
}
/* z = (L U)^-1 r: an mk_op_fn (F an mk_ilu *) for mk_bicgstab_pc, mk_gmres_op and mk_cg_pc. 0, or -1 for a factor not
   built. */
static inline int mk_ilu_pc(void *F, const double *r, double *z)
{
    mk_ilu *f = F;
    if (!f || !f->dinv) return -1;
    mk_ilu_solve_(f, r, z, f->perm ? f->w : z);
    return 0;
}
#endif
