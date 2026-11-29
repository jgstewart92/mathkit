/* mk_ilu.h: ILU(0), ILU(1) and ILU(2) against the dense level-of-fill rule written out here (the same order of
   operations: the same bits), complete factors where nothing is dropped, a hand-computed reverse Cuthill-McKee order,
   the pivot rule's two stages and shift (IC(0)'s on Kershaw's matrix), A scaled by 2^600 and 2^-600, a matrix past the
   doubles' range at 2^1023 and 2^-1060, refusals, and mk_bicgstab_pc and mk_gmres_op with it. */
#include "../include/mk_ilu.h"
#include "../include/mk_krylov.h"
#include "t.h"
#include <stdlib.h>
#include <string.h>

/* random n x n: each off-diagonal entry present with probability q, values in [-1, 1), the diagonal d plus the row's
   sum of |off-diagonal| (strictly dominant: every pivot keeps its sign); symmetric when sym */
static void rmat(mk_csr *A, int n, double q, double d, int sym)
{
    int *ri = malloc(sizeof(int) * (size_t)n * (size_t)n), *ci = malloc(sizeof(int) * (size_t)n * (size_t)n);
    double *v = malloc(sizeof(double) * (size_t)n * (size_t)n), *sum = calloc((size_t)n, sizeof(double));
    long z = 0;
    for (int i = 0; i < n; i++)
        for (int j = sym ? i + 1 : 0; j < n; j++)
            if (j != i && 0.5 * (t_rand() + 1) < q) {
                const double x = t_rand();
                ri[z] = i, ci[z] = j, v[z++] = x, sum[i] += fabs(x);
                if (sym) ri[z] = j, ci[z] = i, v[z++] = x, sum[j] += fabs(x);
            }
    for (int i = 0; i < n; i++) ri[z] = ci[z] = i, v[z++] = d + sum[i];
    mk_csr_from_triplets(A, n, z, ri, ci, v);
    free(ri), free(ci), free(v), free(sum);
}
/* the 2-D upwind convection-diffusion operator on k x k (Dirichlet): diagonal 4 + 2 c, west and south -1 - c, east and
   north -1 */
static void cd2(mk_csr *A, int k, double c)
{
    const int n = k * k;
    int *ri = malloc(sizeof(int) * 10 * (size_t)n), *ci = ri + 5 * (size_t)n;
    double *v = malloc(sizeof(double) * 5 * (size_t)n);
    long z = 0;
    for (int j = 0; j < k; j++)
        for (int i = 0; i < k; i++) {
            const int r = j * k + i;
            ri[z] = r, ci[z] = r, v[z++] = 4 + 2 * c;
            if (i > 0) ri[z] = r, ci[z] = r - 1, v[z++] = -1 - c;
            if (i < k - 1) ri[z] = r, ci[z] = r + 1, v[z++] = -1;
            if (j > 0) ri[z] = r, ci[z] = r - k, v[z++] = -1 - c;
            if (j < k - 1) ri[z] = r, ci[z] = r + k, v[z++] = -1;
        }
    mk_csr_from_triplets(A, n, z, ri, ci, v);
    free(ri), free(v);
}
/* a small dense matrix, every entry stored (zeros too) */
static void from_dense(mk_csr *A, int n, const double *a)
{
    int *ri = malloc(sizeof(int) * (size_t)(n * n + 1)), *ci = malloc(sizeof(int) * (size_t)(n * n + 1));
    long z = 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) ri[z] = i, ci[z++] = j;
    mk_csr_from_triplets(A, n, z, ri, ci, a);
    free(ri), free(ci);
}
static int same(double a, double b) { return !memcmp(&a, &b, sizeof a); }

/* ILU(p) by levels of fill on a dense copy (Saad's rule): level 0 at A's entries and the diagonal; for each pivot k of
   level <= p in order, l = a_ik / u_kk, then a_ij -= l u_kj over row k's kept entries, lev_ij = min(lev_ij, lev_ik +
   lev_kj + 1); the row's entries of level > p dropped. a and lev n x n, dinv n */
static void dense_iluk(const mk_csr *A, int p, double *a, int *lev, double *dinv)
{
    const int n = A->n;
    for (int t = 0; t < n * n; t++) a[t] = 0, lev[t] = 1 << 30;
    for (int i = 0; i < n; i++) {
        lev[i * n + i] = 0;
        for (int e = A->rowptr[i]; e < A->rowptr[i + 1]; e++) a[i * n + A->col[e]] = A->val[e], lev[i * n + A->col[e]] = 0;
    }
    for (int i = 0; i < n; i++) {
        for (int k = 0; k < i; k++) {
            if (lev[i * n + k] > p) continue;
            const double l = a[i * n + k] * dinv[k];
            a[i * n + k] = l;
            for (int j = k + 1; j < n; j++) {
                if (lev[k * n + j] > p) continue;
                a[i * n + j] -= l * a[k * n + j];
                const int nl = lev[i * n + k] + lev[k * n + j] + 1;
                if (nl < lev[i * n + j]) lev[i * n + j] = nl;
            }
        }
        for (int j = 0; j < n; j++)
            if (lev[i * n + j] > p) a[i * n + j] = 0;
        dinv[i] = 1 / a[i * n + i];
    }
}
/* the factor's entries against the dense one: kept exactly where lev <= p, each the same bits; the entries that differ */
static long cmp_factor(const mk_ilu *F, const double *a, const int *lev, int p, const double *dinv)
{
    const int n = F->n;
    long bad = 0, kept = 0, want = 0;
    for (int i = 0; i < n; i++) {
        bad += !same(F->dinv[i], dinv[i]);
        for (int e = F->lp[i]; e < F->lp[i + 1]; e++) bad += !same(F->lv[e], a[i * n + F->lc[e]]) || lev[i * n + F->lc[e]] > p, kept++;
        for (int e = F->up[i]; e < F->up[i + 1]; e++) bad += !same(F->uv[e], a[i * n + F->uc[e]]) || lev[i * n + F->uc[e]] > p, kept++;
        for (int j = 0; j < n; j++) want += j != i && lev[i * n + j] <= p;
    }
    return bad + (kept != want);
}
/* ILUT on a dense copy: d_i row i's largest |entry|; the pivots in order, l = w_k / u_kk dropped when |l| d_k < droptol
   d_i, else w -= l u_k over row k's kept entries; then at most p of L's and of U's (by |value|, then the lower column),
   U's under droptol d_i dropped */
typedef struct { double a, v; int c; } ent;
static int entcmp(const void *x, const void *y)
{
    const ent *p = x, *q = y;
    if (p->a != q->a) return p->a > q->a ? -1 : 1;
    return (p->c > q->c) - (p->c < q->c);
}
static void dense_ilut(const mk_csr *A, double tau, int p, double *u, char *ukeep, double *lval, char *lkeep, double *dinv)
{
    const int n = A->n;
    double *w = malloc(sizeof(double) * (size_t)n), *d = calloc((size_t)n, sizeof(double));
    char *pres = malloc((size_t)n);
    ent *es = malloc(sizeof(ent) * (size_t)n);
    memset(ukeep, 0, (size_t)n * (size_t)n), memset(lkeep, 0, (size_t)n * (size_t)n);
    for (int i = 0; i < n; i++)
        for (int e = A->rowptr[i]; e < A->rowptr[i + 1]; e++) d[i] = fmax(d[i], fabs(A->val[e]));
    for (int i = 0; i < n; i++) {
        const double ti = tau * d[i];
        for (int j = 0; j < n; j++) w[j] = 0, pres[j] = j == i;
        for (int e = A->rowptr[i]; e < A->rowptr[i + 1]; e++) w[A->col[e]] = A->val[e], pres[A->col[e]] = 1;
        int ne = 0;
        for (int k = 0; k < i; k++) {
            if (!pres[k]) continue;
            const double l = w[k] * dinv[k];
            w[k] = l;
            if (fabs(l) * d[k] < ti) continue;
            es[ne++] = (ent){fabs(l) * d[k], l, k};
            for (int j = k + 1; j < n; j++) {
                if (!ukeep[k * n + j]) continue;
                if (!pres[j]) pres[j] = 1, w[j] = 0;
                w[j] -= l * u[k * n + j];
            }
        }
        qsort(es, (size_t)ne, sizeof *es, entcmp);
        for (int t = 0; t < ne && t < p; t++) lkeep[i * n + es[t].c] = 1, lval[i * n + es[t].c] = es[t].v;
        ne = 0;
        for (int j = i + 1; j < n; j++)
            if (pres[j] && fabs(w[j]) >= ti) es[ne++] = (ent){fabs(w[j]), w[j], j};
        qsort(es, (size_t)ne, sizeof *es, entcmp);
        for (int t = 0; t < ne && t < p; t++) ukeep[i * n + es[t].c] = 1, u[i * n + es[t].c] = es[t].v;
        dinv[i] = 1 / w[i];
    }
    free(w), free(d), free(pres), free(es);
}
/* F of A against F0 of D A, D = diag(2^k_i): l_ij 2^(k_i - k_j), u_ij 2^k_i, 1 / u_ii 2^-k_i, bit for bit (in A's order) */
static int scaled_same(const mk_ilu *F0, const mk_ilu *F, const int *k)
{
    if (F->nnz != F0->nnz || F->shift != F0->shift || F->stage != F0->stage) return 0;
    for (int i = 0; i < F->n; i++) {
        if (!same(F->dinv[i], ldexp(F0->dinv[i], -k[i])) || F->lp[i + 1] != F0->lp[i + 1] || F->up[i + 1] != F0->up[i + 1]) return 0;
        for (int e = F->lp[i]; e < F->lp[i + 1]; e++)
            if (F->lc[e] != F0->lc[e] || !same(F->lv[e], ldexp(F0->lv[e], k[i] - k[F->lc[e]]))) return 0;
        for (int e = F->up[i]; e < F->up[i + 1]; e++)
            if (F->uc[e] != F0->uc[e] || !same(F->uv[e], ldexp(F0->uv[e], k[i]))) return 0;
    }
    return 1;
}
/* |(L U)^-1 A x - x|_inf / |x|_inf for a random x */
static double back_err(const mk_csr *A, mk_ilu *F)
{
    const int n = A->n;
    double *x = calloc((size_t)n, sizeof(double)), *b = calloc((size_t)n, sizeof(double)), *z = malloc(sizeof(double) * (size_t)n), e = 0, s = 0;
    for (int i = 0; i < n; i++) x[i] = t_rand();
    mk_csr_matvec(A, x, b);
    if (mk_ilu_pc(F, b, z)) e = INFINITY;
    for (int i = 0; i < n && isfinite(e); i++) e = fmax(e, fabs(z[i] - x[i])), s = fmax(s, fabs(x[i]));
    free(x), free(b), free(z);
    return e / s;
}
/* IC(0) (mk_sparse.h's) against ILU(0) applied to one random vector: |z1 - z2|_inf / |z1|_inf */
static double ic0_diff(const mk_csr *A, const mk_ilu *F, double *icshift)
{
    const int n = A->n;
    mk_ic0_ L;
    if (mk_ic0_build_(&L, A)) return INFINITY;
    *icshift = L.shift;
    double *x = malloc(sizeof(double) * (size_t)n), *z1 = malloc(sizeof(double) * (size_t)n), *z2 = malloc(sizeof(double) * (size_t)n), e = 0, s = 0;
    for (int i = 0; i < n; i++) x[i] = t_rand();
    mk_ic0_apply_(&L, x, z1);
    if (mk_ilu_pc((void *)F, x, z2)) e = INFINITY;
    for (int i = 0; i < n && isfinite(e); i++) e = fmax(e, fabs(z1[i] - z2[i])), s = fmax(s, fabs(z1[i]));
    free(x), free(z1), free(z2), mk_ic0_free_(&L);
    return e / s;
}
static int csr_mv(void *A, const double *x, double *y)
{
    mk_csr_matvec(A, x, y);
    return 0;
}

int main(void)
{
    mk_csr A;
    mk_ilu F;
    mk_ilu_opts o;
    /* ---- ILU(0), ILU(1), ILU(2) against the dense rule, bit for bit; the complete factor ---- */
    rmat(&A, 120, 0.04, 1, 0);
    {
        const int n = A.n;
        double *a = malloc(sizeof(double) * (size_t)n * (size_t)n), *dv = malloc(sizeof(double) * (size_t)n);
        int *lev = malloc(sizeof(int) * (size_t)n * (size_t)n);
        for (int p = 0; p <= 2; p++) {
            dense_iluk(&A, p, a, lev, dv);
            o = mk_ilu_defaults(), o.level = p;
            const int r = mk_ilu_build(&F, &A, &o);
            const long d = r ? -1 : cmp_factor(&F, a, lev, p, dv);
            CHECK(r == 0 && d == 0 && F.shift == 0 && F.stage == 1,
                  "ILU(%d) of a random 120 x 120 nonsymmetric matrix against the dense level-of-fill rule written out here: the same pattern (%ld entries) and bits (%ld differ)", p,
                  r ? 0L : F.nnz, d);
            mk_ilu_free(&F);
        }
        free(a), free(dv), free(lev);
        o = mk_ilu_defaults(), o.level = 1 << 20;
        int r = mk_ilu_build(&F, &A, &o);
        double e = r ? INFINITY : back_err(&A, &F);
        CHECK(r == 0 && e < 1e-12, "ILU(k) with k past n is A's LU: (L U)^-1 A x = x to %.1e (%ld entries)", e, r ? 0L : F.nnz);
        mk_ilu_free(&F);
        o.order = MK_ILU_RCM;
        r = mk_ilu_build(&F, &A, &o), e = r ? INFINITY : back_err(&A, &F);
        CHECK(r == 0 && e < 1e-12, "the same with reverse Cuthill-McKee: x back to %.1e (%ld entries)", e, r ? 0L : F.nnz);
        mk_ilu_free(&F);
    }
    /* ILUT against its dense rule, bit for bit; with droptol 0 and fill n the complete LU */
    {
        const int n = A.n;
        double *u = malloc(sizeof(double) * (size_t)n * (size_t)n), *lv = malloc(sizeof(double) * (size_t)n * (size_t)n), *dv = malloc(sizeof(double) * (size_t)n);
        char *uk = malloc((size_t)n * (size_t)n), *lk = malloc((size_t)n * (size_t)n);
        const double taus[] = {0, 1e-2, 1e-1};
        const int ps[] = {120, 3, 1};
        for (int t = 0; t < 3; t++) {
            dense_ilut(&A, taus[t], ps[t], u, uk, lv, lk, dv);
            o = mk_ilu_defaults(), o.kind = MK_ILU_T, o.droptol = taus[t], o.fill = ps[t];
            const int r = mk_ilu_build(&F, &A, &o);
            long bad = 0, want = 0, kept = 0;
            int most = 0;
            for (int i = 0; i < n && !r; i++) {
                bad += !same(F.dinv[i], dv[i]);
                for (int e = F.lp[i]; e < F.lp[i + 1]; e++) bad += !lk[i * n + F.lc[e]] || !same(F.lv[e], lv[i * n + F.lc[e]]), kept++;
                for (int e = F.up[i]; e < F.up[i + 1]; e++) bad += !uk[i * n + F.uc[e]] || !same(F.uv[e], u[i * n + F.uc[e]]), kept++;
                for (int j = 0; j < n; j++) want += lk[i * n + j] + uk[i * n + j];
                most = F.lp[i + 1] - F.lp[i] > most ? F.lp[i + 1] - F.lp[i] : most;
                most = F.up[i + 1] - F.up[i] > most ? F.up[i + 1] - F.up[i] : most;
            }
            CHECK(r == 0 && bad == 0 && kept == want && most <= ps[t] && F.stage == 1,
                  "ILUT (droptol %g, fill %d) against the dual threshold in each row's own scale written out here: %ld entries of %ld kept, %ld differ, at most %d a row", taus[t], ps[t], kept,
                  want, bad, most);
            const double e = r ? INFINITY : back_err(&A, &F);
            if (t == 0) CHECK(r == 0 && e < 1e-12, "ILUT with droptol 0 and fill n is A's LU: x back to %.1e", e);
            mk_ilu_free(&F);
        }
        free(u), free(lv), free(dv), free(uk), free(lk);
    }
    /* every row of A times its own power of two: the factor scaled, every decision the same (ILU(1) and ILUT) */
    {
        const int n = A.n;
        int *k = malloc(sizeof(int) * (size_t)n);
        mk_csr D = {n, malloc(sizeof(int) * ((size_t)n + 1)), malloc(sizeof(int) * (size_t)A.rowptr[n]), malloc(sizeof(double) * (size_t)A.rowptr[n])};
        memcpy(D.rowptr, A.rowptr, sizeof(int) * ((size_t)n + 1)), memcpy(D.col, A.col, sizeof(int) * (size_t)A.rowptr[n]);
        for (int i = 0; i < n; i++) {
            k[i] = (int)(30 * t_rand());
            for (int e = A.rowptr[i]; e < A.rowptr[i + 1]; e++) D.val[e] = ldexp(A.val[e], k[i]);
        }
        mk_ilu F0;
        int ok = 1;
        const mk_ilu_opts ko[2] = {{MK_ILU_K, 1, 0, 0, MK_ILU_NATURAL}, {MK_ILU_T, 0, 1e-2, 3, MK_ILU_NATURAL}};
        for (int t = 0; t < 2; t++) {
            const int r0 = mk_ilu_build(&F0, &A, ko + t), r1 = mk_ilu_build(&F, &D, ko + t);
            ok = ok && r0 == 0 && r1 == 0 && scaled_same(&F0, &F, k);
            mk_ilu_free(&F0), mk_ilu_free(&F);
        }
        CHECK(ok, "every row times its own power of two (2^-29 to 2^29): ILU(1) and ILUT (1e-2, 3) the same decisions, L, U and 1 / u_ii scaled exactly");
        free(k), mk_csr_free(&D);
    }
    mk_csr_free(&A);
    /* ILUT with a droptol past every entry and fill 0: the diagonal alone, Jacobi's z = (1 / a_ii) r bit for bit */
    {
        cd2(&A, 16, 1);
        o = mk_ilu_defaults(), o.kind = MK_ILU_T, o.droptol = 10, o.fill = 0;
        const int r = mk_ilu_build(&F, &A, &o), n = A.n;
        mk_pc_ P;
        mk_pc_build_(&P, &A, MK_PC_JACOBI);
        double *x = malloc(sizeof(double) * (size_t)n), *z1 = malloc(sizeof(double) * (size_t)n), *z2 = malloc(sizeof(double) * (size_t)n);
        for (int i = 0; i < n; i++) x[i] = t_rand();
        mk_pc_apply_(&P, n, x, z1);
        const int ra = r ? -1 : mk_ilu_pc(&F, x, z2);
        int d = 0;
        for (int i = 0; i < n; i++) d += ra || !same(z1[i], z2[i]);
        CHECK(r == 0 && d == 0 && F.nnz == n, "ILUT with droptol 10 and fill 0 is Jacobi: %d of %d entries differ, %ld entries", d, n, r ? 0L : F.nnz);
        free(x), free(z1), free(z2), mk_pc_free_(&P), mk_ilu_free(&F), mk_csr_free(&A);
    }
    /* a tridiagonal matrix: ILU(0) drops nothing */
    {
        const int n = 400;
        int *ri = malloc(sizeof(int) * 3 * n), *ci = malloc(sizeof(int) * 3 * n);
        double *v = malloc(sizeof(double) * 3 * n);
        long z = 0;
        for (int i = 0; i < n; i++) {
            ri[z] = ci[z] = i, v[z++] = 4 + t_rand();
            if (i) ri[z] = i, ci[z] = i - 1, v[z++] = -1 + 0.3 * t_rand();
            if (i < n - 1) ri[z] = i, ci[z] = i + 1, v[z++] = -1 + 0.3 * t_rand();
        }
        mk_csr_from_triplets(&A, n, z, ri, ci, v);
        free(ri), free(ci), free(v);
        const int r = mk_ilu_build(&F, &A, NULL);
        const double e = r ? INFINITY : back_err(&A, &F);
        CHECK(r == 0 && e < 1e-13 && F.nnz == A.rowptr[n], "ILU(0) of a nonsymmetric tridiagonal matrix is its LU: x back to %.1e, %ld entries (A's %d)", e, r ? 0L : F.nnz, A.rowptr[n]);
        mk_ilu_free(&F), mk_csr_free(&A);
    }
    /* ILU(1) on the 5-point grid: two diagonals of fill, (k - 1)^2 entries each */
    {
        const int k = 20;
        cd2(&A, k, 0.5);
        o = mk_ilu_defaults(), o.level = 1;
        const int r = mk_ilu_build(&F, &A, &o);
        const long want = (long)A.rowptr[A.n] + 2L * (k - 1) * (k - 1);
        CHECK(r == 0 && F.nnz == want, "ILU(1) of the 5-point operator on a 20 x 20 grid: A's %d entries and 2 (k - 1)^2 of fill, %ld (want %ld)", A.rowptr[A.n], r ? 0L : F.nnz, want);
        mk_ilu_free(&F), mk_csr_free(&A);
    }
    /* reverse Cuthill-McKee: the 3 x 3 grid's order by hand (George and Liu's search keeps vertex 0; Cuthill-McKee
       0 1 3 2 4 6 5 7 8, reversed), and a shuffled path made a band of width 1 */
    {
        cd2(&A, 3, 0);
        o = mk_ilu_defaults(), o.order = MK_ILU_RCM;
        int r = mk_ilu_build(&F, &A, &o);
        const int want[9] = {8, 7, 5, 6, 4, 2, 3, 1, 0};
        int ok = r == 0 && F.perm, got[9];
        for (int i = 0; i < 9; i++) got[i] = ok ? F.perm[i] : -1, ok = ok && got[i] == want[i];
        CHECK(ok, "reverse Cuthill-McKee on the 3 x 3 grid: 8 7 5 6 4 2 3 1 0 (got %d %d %d %d %d %d %d %d %d)", got[0], got[1], got[2], got[3], got[4], got[5], got[6], got[7], got[8]);
        mk_ilu_free(&F), mk_csr_free(&A);
        const int n = 600;
        int *pi = malloc(sizeof(int) * n), *ri = malloc(sizeof(int) * 3 * n), *ci = malloc(sizeof(int) * 3 * n), *inv = malloc(sizeof(int) * n);
        double *v = malloc(sizeof(double) * 3 * n);
        for (int i = 0; i < n; i++) pi[i] = i;
        for (int i = n - 1; i > 0; i--) {
            const int j = (int)(0.5 * (t_rand() + 1) * (i + 1)), t = pi[i];
            pi[i] = pi[j], pi[j] = t;
        }
        long z = 0;
        for (int i = 0; i < n; i++) {
            ri[z] = ci[z] = pi[i], v[z++] = 4 + t_rand();
            if (i) ri[z] = pi[i], ci[z] = pi[i - 1], v[z++] = -1 + 0.3 * t_rand(), ri[z] = pi[i - 1], ci[z] = pi[i], v[z++] = -1.2 + 0.3 * t_rand();
        }
        mk_csr_from_triplets(&A, n, z, ri, ci, v);
        r = mk_ilu_build(&F, &A, &o);
        int bw = 0;
        for (int i = 0; i < n && !r; i++) inv[F.perm[i]] = i;
        for (int i = 0; i < n && !r; i++)
            for (int e = A.rowptr[F.perm[i]]; e < A.rowptr[F.perm[i] + 1]; e++) bw = abs(inv[A.col[e]] - i) > bw ? abs(inv[A.col[e]] - i) : bw;
        const double e0 = r ? INFINITY : back_err(&A, &F);
        CHECK(r == 0 && bw == 1 && e0 < 1e-13 && F.nnz == A.rowptr[n], "a shuffled nonsymmetric path: reverse Cuthill-McKee's band of width %d, where ILU(0) drops nothing (x back to %.1e)", bw, e0);
        mk_ilu_free(&F);
        r = mk_ilu_build(&F, &A, NULL);
        const double e1 = r ? INFINITY : back_err(&A, &F);
        CHECK(r == 0 && e1 > 1e-6, "the same path in its shuffled order: ILU(0) drops fill (x back to only %.1e)", e1);
        mk_ilu_free(&F), mk_csr_free(&A);
        free(pi), free(ri), free(ci), free(v), free(inv);
    }
    /* a symmetric positive-definite matrix: ILU(0) is IC(0) (U = D L^T), unshifted, and on Kershaw's matrix, where IC(0)
       breaks down, with IC(0)'s shift */
    {
        rmat(&A, 300, 0.02, 1, 1);
        int r = mk_ilu_build(&F, &A, NULL);
        double ics = -1, e = r ? INFINITY : ic0_diff(&A, &F, &ics);
        CHECK(r == 0 && e <= 1e-13 && F.shift == 0 && ics == 0 && F.stage == 1, "ILU(0) of a symmetric positive-definite matrix applies as IC(0) does, to %.1e relative", e);
        mk_ilu_free(&F), mk_csr_free(&A);
        const double ak[16] = {3, -2, 0, 2, -2, 3, -2, 0, 0, -2, 3, -2, 2, 0, -2, 3};
        from_dense(&A, 4, ak);
        mk_csr K;
        int *ri = malloc(sizeof(int) * 16), *ci = malloc(sizeof(int) * 16), m = 0;
        double *kv = malloc(sizeof(double) * 16);
        for (int t = 0; t < 16; t++)
            if (ak[t] != 0) ri[m] = t / 4, ci[m] = t % 4, kv[m++] = ak[t];
        mk_csr_from_triplets(&K, 4, m, ri, ci, kv); /* the pattern without its zeros: unshifted, the last pivot is 3 - 4/3 - 4/0.6 = -5 */
        free(ri), free(ci), free(kv), mk_csr_free(&A);
        const int u0 = mk_ilu_build(&F, &K, NULL) == 0;
        double ks = -1;
        e = u0 ? ic0_diff(&K, &F, &ks) : INFINITY;
        CHECK(u0 && F.stage == 1 && F.shift > 0 && F.shift == ks && e <= 1e-13, "Kershaw's matrix (IC(0) breaks down unshifted): ILU(0) takes IC(0)'s shift (%g, IC(0) %g) and applies as it does, to %.1e",
              u0 ? F.shift : -1.0, ks, e);
        mk_ilu_free(&F), mk_csr_free(&K);
    }
    /* the pivot rule's second stage: [[1, 2], [2, 1]] is indefinite, and its second pivot -3 has not its diagonal's
       sign at any shift up to 0.256; the second stage takes it unshifted, A's own LU */
    {
        const double ai[4] = {1, 2, 2, 1};
        from_dense(&A, 2, ai);
        const int r = mk_ilu_build(&F, &A, NULL);
        mk_ic0_ L;
        const int ri = mk_ic0_build_(&L, &A);
        if (!ri) mk_ic0_free_(&L);
        CHECK(r == 0 && F.stage == 2 && F.shift == 0 && same(F.dinv[1], 1 / (1 - (2 * (1 / 1.0)) * 2)) && back_err(&A, &F) < 1e-15,
              "an indefinite [[1, 2], [2, 1]]: the second stage, unshifted, its LU (pivot %g; IC(0) %s)", r ? 0.0 : 1 / F.dinv[1], ri ? "refuses it" : "takes it");
        mk_ilu_free(&F), mk_csr_free(&A);
    }
    /* a zero pivot and a tiny one (1e-12 of its row) are breakdowns at once; the factor is made again with every diagonal
       entry moved 1e-3 of its row's largest entry away from zero (here in the second stage: the second pivot then has
       the other sign) */
    {
        const double az[4] = {0, 1, 1, 0}, at[4] = {1e-12, 1, 1, 1};
        from_dense(&A, 2, az);
        int r = mk_ilu_build(&F, &A, NULL);
        CHECK(r == 0 && F.shift == 1e-3 && F.stage == 2 && same(F.dinv[0], 1 / (0 + 1e-3 * 1)) && same(F.dinv[1], 1 / ((0 + 1e-3 * 1) - (1 * (1 / (0 + 1e-3 * 1))) * 1)),
              "a zero pivot ([[0, 1], [1, 0]]): the factor made again shifted by 1e-3 (shift %g, stage %d, pivots %g and %g)", r ? -1.0 : F.shift, F.stage, r ? 0.0 : 1 / F.dinv[0],
              r ? 0.0 : 1 / F.dinv[1]);
        mk_ilu_free(&F), mk_csr_free(&A);
        from_dense(&A, 2, at);
        r = mk_ilu_build(&F, &A, NULL);
        CHECK(r == 0 && F.shift == 1e-3 && same(F.dinv[0], 1 / (1e-12 + 1e-3 * 1)), "a pivot 1e-12 of its row: a breakdown, shifted by 1e-3 (shift %g)", r ? -1.0 : F.shift);
        mk_ilu_free(&F), mk_csr_free(&A);
        /* the zero pivot with every entry times 2^600 and 2^-600: the same shift, L the same bits, U times 2^k, 1 / u_ii
           times 2^-k */
        mk_ilu F0;
        from_dense(&A, 2, az);
        r = mk_ilu_build(&F0, &A, NULL);
        mk_csr_free(&A);
        for (int s = -600; s <= 600; s += 1200) {
            double as[4];
            for (int t = 0; t < 4; t++) as[t] = ldexp(az[t], s);
            from_dense(&A, 2, as);
            const int r2 = mk_ilu_build(&F, &A, NULL);
            int ok = r == 0 && r2 == 0 && F.shift == F0.shift && F.stage == F0.stage && F.nnz == F0.nnz;
            for (int i = 0; ok && i < 2; i++) {
                ok = same(F.dinv[i], ldexp(F0.dinv[i], -s));
                for (int e = F.lp[i]; ok && e < F.lp[i + 1]; e++) ok = same(F.lv[e], F0.lv[e]);
                for (int e = F.up[i]; ok && e < F.up[i + 1]; e++) ok = same(F.uv[e], ldexp(F0.uv[e], s));
            }
            CHECK(ok, "the zero pivot times 2^%d: the same shift (%g) and stage, L the same bits, U and 1 / u_ii scaled exactly", s, r2 ? -1.0 : F.shift);
            mk_ilu_free(&F), mk_csr_free(&A);
        }
        mk_ilu_free(&F0);
        /* a random matrix times 2^-600, no shift: the same bits scaled */
        rmat(&A, 80, 0.06, 1, 0);
        o = mk_ilu_defaults(), o.level = 1;
        r = mk_ilu_build(&F0, &A, &o);
        for (int e = 0; e < A.rowptr[A.n]; e++) A.val[e] = ldexp(A.val[e], -600);
        const int r2 = mk_ilu_build(&F, &A, &o);
        int ok = r == 0 && r2 == 0 && F.shift == 0 && F.nnz == F0.nnz;
        for (int i = 0; ok && i < A.n; i++) {
            ok = same(F.dinv[i], ldexp(F0.dinv[i], 600));
            for (int e = F.lp[i]; ok && e < F.lp[i + 1]; e++) ok = same(F.lv[e], F0.lv[e]);
            for (int e = F.up[i]; ok && e < F.up[i + 1]; e++) ok = same(F.uv[e], ldexp(F0.uv[e], -600));
        }
        CHECK(ok, "ILU(1) of a random matrix times 2^-600: no shift, every entry scaled exactly");
        mk_ilu_free(&F), mk_ilu_free(&F0), mk_csr_free(&A);
    }
    /* past the doubles: S [[1, 1], [-1, 1]] with b = S (0.5, 0.5) at S 2^1023 (the elimination's u_22 is 2^1024, its
       reciprocal 0) and at 2^-1060 (1 / u_11 past the largest double): x (0, 0.5) exactly in both kinds and orders,
       the factor of A times its scale (2^-1024; 2^1023, the largest power of two); the same matrix at S 1 factored as
       before, its scale 1 */
    {
        int bad = 0, n2 = 0;
        double scs[2] = {0, 0}, s1 = 0;
        for (int e = 0; e < 3; e++) {
            const double S = e == 0 ? 0x1p1023 : e == 1 ? 0x1p-1060 : 1, av[4] = {S, S, -S, S}, b[2] = {0.5 * S, 0.5 * S};
            from_dense(&A, 2, av);
            for (int kind = 0; kind < 2; kind++)
                for (int order = 0; order < 2; order++) {
                    o = mk_ilu_defaults(), o.kind = kind, o.order = order, o.fill = 2, o.droptol = 0;
                    double x[2] = {7, 7};
                    const int r = mk_ilu_build(&F, &A, &o), rp = r ? -1 : mk_ilu_pc(&F, b, x);
                    bad += r != 0 || rp != 0 || x[0] != 0 || x[1] != 0.5, n2++;
                    if (!r && e < 2) scs[e] = F.scale;
                    if (!r && e == 2) s1 = F.scale, bad += !same(F.dinv[0], 1) || !same(F.dinv[1], 0.5);
                    mk_ilu_free(&F);
                }
            mk_csr_free(&A);
        }
        CHECK(bad == 0 && scs[0] == 0x1p-1024 && scs[1] == 0x1p1023 && s1 == 1, "S [[1, 1], [-1, 1]], b S (0.5, 0.5) at S 2^1023 and 2^-1060: x (0, 0.5) in %d of %d (both kinds and orders, and at S 1), the factors' scales %a, %a and %g",
              n2 - bad, n2, scs[0], scs[1], s1);
    }
    /* what no shift serves, and what is refused */
    {
        const double a0[4] = {0, 0, 0, 0}, an[4] = {1, NAN, 0.5, 1}, ainf[4] = {1, 0, INFINITY, 1};
        from_dense(&A, 2, a0);
        int r = mk_ilu_build(&F, &A, NULL);
        CHECK(r == -1 && !F.dinv && F.n == 0, "a zero matrix: no shift serves, -1 and the factor empty");
        mk_ilu_free(&F), mk_csr_free(&A);
        from_dense(&A, 2, an);
        r = mk_ilu_build(&F, &A, NULL);
        mk_csr_free(&A);
        from_dense(&A, 2, ainf);
        const int r2 = mk_ilu_build(&F, &A, NULL);
        CHECK(r == -1 && r2 == -1 && !F.dinv, "a NaN entry, an infinite one: -1");
        mk_ilu_free(&F), mk_csr_free(&A);
        cd2(&A, 4, 0);
        int bad = 0;
        mk_ilu_opts b[8];
        for (int t = 0; t < 8; t++) b[t] = mk_ilu_defaults();
        b[0].level = -1, b[1].order = 2, b[2].order = -1, b[3].kind = 2, b[4].kind = MK_ILU_T, b[4].droptol = -1, b[5].kind = MK_ILU_T, b[5].droptol = NAN;
        b[6].kind = MK_ILU_T, b[6].droptol = INFINITY, b[7].kind = MK_ILU_T, b[7].fill = -1;
        for (int t = 0; t < 8; t++) bad += mk_ilu_build(&F, &A, b + t) != -1 || F.dinv, mk_ilu_free(&F);
        bad += mk_ilu_build(&F, NULL, NULL) != -1, mk_ilu_free(&F);
        mk_csr An = A;
        An.n = -1;
        bad += mk_ilu_build(&F, &An, NULL) != -1, mk_ilu_free(&F);
        double x[16] = {0}, z[16];
        bad += mk_ilu_pc(&F, x, z) != -1 || mk_ilu_pc(NULL, x, z) != -1;
        CHECK(bad == 0, "refused: a negative level, an unknown order (2, -1) or kind, an ILUT droptol negative, NaN or infinite, a negative fill, no matrix, n < 0; mk_ilu_pc on an empty factor (%d accepted)", bad);
        mk_csr E = {0};
        E.rowptr = calloc(1, sizeof(int));
        r = mk_ilu_build(&F, &E, NULL);
        CHECK(r == 0 && F.n == 0 && mk_ilu_pc(&F, x, z) == 0, "n = 0: built and applied");
        mk_ilu_free(&F), mk_csr_free(&E), mk_csr_free(&A);
    }
    /* the solvers with it: upwind convection-diffusion (an M-matrix: ILU(0)'s pivots stay positive, no shift) */
    {
        cd2(&A, 64, 1);
        const int n = A.n;
        double *b = malloc(sizeof(double) * (size_t)n), *x = malloc(sizeof(double) * (size_t)n), rr;
        for (int i = 0; i < n; i++) b[i] = 1 + 0.5 * t_rand();
        int it[2], rc[3];
        mk_ilu Fr;
        const int r = mk_ilu_build(&F, &A, NULL);
        o = mk_ilu_defaults(), o.order = MK_ILU_RCM;
        const int r2 = mk_ilu_build(&Fr, &A, &o);
        memset(x, 0, sizeof(double) * (size_t)n), rc[0] = mk_bicgstab_pc(&A, b, x, mk_ilu_pc, &F, 1e-10, 2000, it, &rr);
        memset(x, 0, sizeof(double) * (size_t)n), rc[1] = mk_bicgstab(&A, b, x, MK_PC_JACOBI, 1e-10, 2000, it + 1, &rr);
        CHECK(r == 0 && F.shift == 0 && F.stage == 1 && rc[0] == 0 && rc[1] == 0 && 3 * it[0] < it[1], "mk_bicgstab_pc with ILU(0), convection-diffusion 64 x 64 c 1: %d iterations against Jacobi's %d, no shift",
              it[0], it[1]);
        mk_gmres_report rep[3];
        mk_gmres_opts go = mk_gmres_defaults();
        go.rtol = 1e-10, go.maxit = 3000;
        memset(x, 0, sizeof(double) * (size_t)n), rc[0] = mk_gmres_op(n, csr_mv, &A, mk_ilu_pc, &F, b, x, &go, NULL, rep);
        memset(x, 0, sizeof(double) * (size_t)n), rc[1] = mk_gmres(&A, b, x, MK_PC_JACOBI, &go, rep + 1);
        memset(x, 0, sizeof(double) * (size_t)n), rc[2] = mk_gmres_op(n, csr_mv, &A, mk_ilu_pc, &Fr, b, x, &go, NULL, rep + 2);
        CHECK(rc[0] == 0 && rc[1] == 0 && rc[2] == 0 && r2 == 0 && 3 * rep[0].iters < rep[1].iters && 3 * rep[2].iters < rep[1].iters,
              "mk_gmres_op with ILU(0): %d products (with reverse Cuthill-McKee %d) against Jacobi's %d, |b - A x| / |b| %.1e", rep[0].iters, rep[2].iters, rep[1].iters, rep[0].res / rep[0].bnorm);
        free(b), free(x), mk_ilu_free(&F), mk_ilu_free(&Fr), mk_csr_free(&A);
    }
    /* the symmetric positive-definite cases IC(0)'s rule leaves: Kershaw's matrix in other units, D K D with D = diag(8,
       1, 1, 1), where IC(0) moves each a_ii by s a_ii and keeps its shift 0.256 in any units while ILU(0) moves each row
       by s times its largest entry (16 in rows 0 and 3) and takes 0.064; and [[1, 1], [1, 1 + 1e-11]], whose pivot 1e-11
       IC(0) takes unshifted and ILU(0) calls tiny (within 1e-10 of its row) */
    {
        const double ak[16] = {3, -2, 0, 2, -2, 3, -2, 0, 0, -2, 3, -2, 2, 0, -2, 3}, d[4] = {8, 1, 1, 1};
        int ri[16], ci[16], m = 0;
        double kv[16];
        for (int t = 0; t < 16; t++)
            if (ak[t] != 0) ri[m] = t / 4, ci[m] = t % 4, kv[m++] = d[t / 4] * ak[t] * d[t % 4];
        mk_csr_from_triplets(&A, 4, m, ri, ci, kv);
        int r = mk_ilu_build(&F, &A, NULL);
        double ks = -1, e = r ? INFINITY : ic0_diff(&A, &F, &ks);
        CHECK(r == 0 && F.stage == 1 && F.shift == 0.064 && ks == 0.256 && e > 0.1,
              "Kershaw's matrix in other units (D K D, D = diag(8, 1, 1, 1)): IC(0)'s shift %g, ILU(0)'s %g (each row moved by s times its largest entry), applied %.2g apart",
              ks, r ? -1.0 : F.shift, e);
        mk_ilu_free(&F), mk_csr_free(&A);
        const double at[4] = {1, 1, 1, 1 + 1e-11};
        from_dense(&A, 2, at);
        r = mk_ilu_build(&F, &A, NULL);
        ks = -1, e = r ? INFINITY : ic0_diff(&A, &F, &ks);
        CHECK(r == 0 && F.shift == 1e-3 && ks == 0 && e > 0.1, "[[1, 1], [1, 1 + 1e-11]]: IC(0) takes its pivot 1e-11 unshifted, ILU(0) shifts by %g (a pivot within 1e-10 of its row's largest entry)",
              r ? -1.0 : F.shift);
        mk_ilu_free(&F), mk_csr_free(&A);
    }
    return wrong;
}
