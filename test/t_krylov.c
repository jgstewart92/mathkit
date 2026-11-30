/* mk_krylov.h: GMRES(m) against a reference written out here (the textbook steps, serial dots, no scaling: on one block
   of rows the same bits), its iteration count on a matrix with five distinct eigenvalues, matrix-free against mk_csr,
   b scaled by 2^600 and 2^-600, the residual it reports, the products it costs, a singular operator, refusals; the
   Chebyshev smoother against its polynomial on the eigenvectors of a 1-D Laplacian, from zero and from x, its power
   iterations; and mk_cg_pc and mk_bicgstab_pc with a caller's preconditioner (mk_sparse.h). */
#include "../include/mk_krylov.h"
#include "t.h"
#include <stdlib.h>
#include <string.h>

/* the 2-D upwind convection-diffusion operator on k x k (Dirichlet): diagonal 4 + 2 c, west and south -1 - c, east and
   north -1; c 0 is the 5-point Laplacian */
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
/* the same operator without a matrix, each row summed in mk_csr's column order (south, west, centre, east, north) */
typedef struct { int k; double c; long calls; } stencil;
static int st_apply(void *ctx, const double *x, double *y)
{
    stencil *s = ctx;
    const int k = s->k;
    s->calls++;
    for (int j = 0; j < k; j++)
        for (int i = 0; i < k; i++) {
            const int r = j * k + i;
            double a = 0;
            if (j > 0) a += (-1 - s->c) * x[r - k];
            if (i > 0) a += (-1 - s->c) * x[r - 1];
            a += (4 + 2 * s->c) * x[r];
            if (i < k - 1) a += -1 * x[r + 1];
            if (j < k - 1) a += -1 * x[r + k];
            y[r] = a;
        }
    return 0;
}
typedef struct { const mk_csr *A; long calls; int fail_at; } counted;
static int cnt_mv(void *ctx, const double *x, double *y)
{
    counted *c = ctx;
    if (c->fail_at && ++c->calls >= c->fail_at) return 1;
    if (!c->fail_at) c->calls++;
    mk_csr_matvec(c->A, x, y);
    return 0;
}
static int fail_pc(void *ctx, const double *x, double *y)
{
    (void)ctx, (void)x, (void)y;
    return 1;
}
static int nan_pc(void *ctx, const double *x, double *y)
{
    const mk_csr *A = ctx;
    for (int i = 0; i < A->n; i++) y[i] = i == 7 ? NAN : x[i];
    return 0;
}
/* y = d .* x: a diagonal operator */
typedef struct { int n; const double *d; } diagop;
static int diag_apply(void *ctx, const double *x, double *y)
{
    const diagop *D = ctx;
    for (int i = 0; i < D->n; i++) y[i] = D->d[i] * x[i];
    return 0;
}

/* GMRES(m) from x = 0 as the textbook writes it: right-preconditioned by Jacobi (or none), modified Gram-Schmidt, Givens
   rotations, each cycle from the true residual (formed after every cycle); stop at |r| <= target or maxit; a column under 1e-14 of its own
   size ends the cycle; serial dots, no scaling. Returns the iterations, *rn the residual */
static double sdot(const double *a, const double *b, int n)
{
    double s = 0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}
static int ref_gmres(const mk_csr *A, const double *dinv, const double *b, double *x, double target, int m, int maxit, double *rn)
{
    const int n = A->n;
    double *V = malloc(sizeof(double) * (size_t)(m + 1) * n), *r = malloc(sizeof(double) * n), *z = malloc(sizeof(double) * n), *w = malloc(sizeof(double) * n);
    double *H = calloc((size_t)(m + 1) * m, sizeof(double)), *cs = malloc(sizeof(double) * m), *sn = malloc(sizeof(double) * m), *g = malloc(sizeof(double) * (m + 1)),
           *y = malloc(sizeof(double) * m), bp = INFINITY;
    int it = 0;
    memcpy(r, b, sizeof(double) * n);
    memset(x, 0, sizeof(double) * n);
    for (;;) {
        const double beta = sqrt(sdot(r, r, n));
        *rn = beta;
        if (beta <= target || it >= maxit || !(beta < bp)) break;
        bp = beta;
        for (int i = 0; i < n; i++) V[i] = r[i] / beta;
        memset(g, 0, sizeof(double) * (m + 1));
        g[0] = beta;
        int j = 0;
        while (j < m && it < maxit) {
            double *vj = V + (size_t)j * n, *vn = V + (size_t)(j + 1) * n;
            for (int i = 0; i < n; i++) z[i] = dinv ? dinv[i] * vj[i] : vj[i];
            mk_csr_matvec(A, z, w);
            it++;
            for (int i = 0; i <= j; i++) {
                const double *vi = V + (size_t)i * n, h = sdot(w, vi, n);
                H[i * m + j] = h;
                for (int k = 0; k < n; k++) w[k] -= h * vi[k];
            }
            const double hn = sqrt(sdot(w, w, n));
            H[(j + 1) * m + j] = hn;
            double c2 = hn * hn;
            for (int i = 0; i <= j; i++) c2 += H[i * m + j] * H[i * m + j];
            const double cn = sqrt(c2);
            if (hn > 0)
                for (int k = 0; k < n; k++) vn[k] = w[k] / hn;
            for (int i = 0; i < j; i++) {
                const double a = H[i * m + j], c = H[(i + 1) * m + j];
                H[i * m + j] = cs[i] * a + sn[i] * c, H[(i + 1) * m + j] = -sn[i] * a + cs[i] * c;
            }
            const double a = H[j * m + j], c = H[(j + 1) * m + j], den = hypot(a, c);
            if (!(den > 1e-14 * cn)) break;
            cs[j] = a / den, sn[j] = c / den;
            H[j * m + j] = den, H[(j + 1) * m + j] = 0;
            g[j + 1] = -sn[j] * g[j], g[j] = cs[j] * g[j];
            *rn = fabs(g[j + 1]);
            j++;
            if (*rn <= target || !(hn > 1e-14 * cn)) break;
        }
        for (int i = j - 1; i >= 0; i--) {
            double s = g[i];
            for (int k = i + 1; k < j; k++) s -= H[i * m + k] * y[k];
            y[i] = H[i * m + i] != 0 ? s / H[i * m + i] : 0;
        }
        for (int k = 0; k < n; k++) {
            double s = 0;
            for (int i = 0; i < j; i++) s += y[i] * V[(size_t)i * n + k];
            w[k] = s;
        }
        for (int k = 0; k < n; k++) x[k] += dinv ? dinv[k] * w[k] : w[k];
        mk_csr_matvec(A, x, w);
        for (int k = 0; k < n; k++) r[k] = b[k] - w[k];
    }
    free(V), free(r), free(z), free(w), free(H), free(cs), free(sn), free(g), free(y);
    return it;
}
static double tresid(const mk_csr *A, const double *b, const double *x)
{
    double *w = malloc(sizeof(double) * A->n), s = 0;
    mk_csr_matvec(A, x, w);
    for (int i = 0; i < A->n; i++) s += (b[i] - w[i]) * (b[i] - w[i]);
    free(w);
    return sqrt(s);
}
/* T_d(t) for any real t */
static double cheb_t(int d, double t)
{
    double a = 1, b = t;
    if (d == 0) return 1;
    for (int k = 1; k < d; k++) {
        const double c = 2 * t * b - a;
        a = b, b = c;
    }
    return b;
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static int ident_op_(void *ctx, const double *x, double *y) { (void)ctx; y[0] = x[0]; return 0; }
static void range_rows(void)
{
    double b = 0, x = 0x1p-600;
    mk_gmres_report R;
    int r = mk_gmres_op(1, ident_op_, NULL, NULL, NULL, &b, &x, NULL, NULL, &R);
    CHECK(r == 0 && x == 0, "GMRES on 1 x = 0 from x 2^-600 (its square underflows): %d, x %a (0)", r, x);
    int rp[2] = {0, 1}, col[1] = {0};
    double val = 1e-310;
    mk_csr A = {1, rp, col, &val};
    mk_cheb C;
    r = mk_cheb_init(&C, &A, NULL);
    CHECK(r == -1, "mk_cheb_init on the 1 x 1 matrix 1e-310 (its inverse past the range): %d (-1)", r);
    if (!r) mk_cheb_free(&C);
    val = NAN;
    r = mk_cheb_init(&C, &A, NULL);
    CHECK(r == -1, "mk_cheb_init on a NaN matrix: %d (-1)", r);
    if (!r) mk_cheb_free(&C);
}
int main(void)
{
    CHECK(system("sh test/docs.sh gmres") == 0, "GMRES documents separation of the right-hand side and the solution");
    /* ---- GMRES against the reference: convection-diffusion 48 x 48 (2304 unknowns, one block of rows), m 10 ---- */
    mk_csr C;
    const int k = 48;
    cd2(&C, k, 2.0);
    const int n = C.n;
    double *xt = malloc(sizeof(double) * n), *b = malloc(sizeof(double) * n), *x = malloc(sizeof(double) * n), *xr = malloc(sizeof(double) * n);
    double *dinv = malloc(sizeof(double) * n);
    for (int i = 0; i < n; i++) xt[i] = sin(0.05 * i) + 0.5 * cos(0.3 * (i % k)), dinv[i] = 1 / (8.0 + (i % 3)); /* a Jacobi of a scaled A below */
    mk_csr_matvec(&C, xt, b);
    mk_gmres_opts o = mk_gmres_defaults();
    o.restart = 10, o.maxit = 2000, o.rtol = 1e-10;
    mk_gmres_report rp;
    memset(x, 0, sizeof(double) * n);
    int rc = mk_gmres(&C, b, x, MK_PC_NONE, &o, &rp);
    double rnr;
    const int itr = ref_gmres(&C, NULL, b, xr, o.rtol * sqrt(sdot(b, b, n)), o.restart, o.maxit, &rnr);
    CHECK(rc == 0 && rp.iters == itr && !memcmp(x, xr, sizeof(double) * n) && rp.res == rnr && rp.cycles > 5,
          "GMRES(10), upwind convection-diffusion 48 x 48, rtol 1e-10: %d iterations in %d cycles (reference %d), x and the residual %.3e the reference's bit for bit",
          rp.iters, rp.cycles, itr, rp.res);
    double emax = 0, xmax = 0;
    for (int i = 0; i < n; i++) emax = fmax(emax, fabs(x[i] - xt[i])), xmax = fmax(xmax, fabs(xt[i]));
    CHECK(emax <= 1e-7 * xmax && tresid(&C, b, x) <= 1.01e-10 * rp.bnorm, "  and x is the known solution to %.2e of its largest, |b - A x| %.3e of |b|", emax / xmax,
          tresid(&C, b, x) / rp.bnorm);
    /* the cost: no product for x = 0, then one for b - A x after each cycle */
    counted cc = {&C, 0, 0};
    memset(x, 0, sizeof(double) * n);
    rc = mk_gmres_op(n, cnt_mv, &cc, NULL, NULL, b, x, &o, NULL, &rp);
    CHECK(rc == 0 && rp.nop == rp.iters + rp.cycles && cc.calls == rp.nop, "  its products: %ld = %d iterations + %d for b - A x after each cycle (none for the zero first guess)", cc.calls,
          rp.iters, rp.cycles);
    {
        /* a first guess near the answer: one product more, and fewer iterations */
        for (int i = 0; i < n; i++) x[i] = xt[i] * (1 + 1e-3 * sin(1.7 * i));
        counted c2 = {&C, 0, 0};
        mk_gmres_report r2;
        rc = mk_gmres_op(n, cnt_mv, &c2, NULL, NULL, b, x, &o, NULL, &r2);
        CHECK(rc == 0 && r2.nop == r2.iters + r2.cycles + 1 && c2.calls == r2.nop && r2.iters < rp.iters, "  from a guess 1e-3 off: %d iterations, %ld products (one for b - A x0)",
              r2.iters, c2.calls);
    }
    /* Jacobi: the reference preconditioned by the same diagonal; mk_gmres's MK_PC_JACOBI on the matrix scaled to give it */
    {
        mk_csr D = C; /* the same pattern, row i scaled so its diagonal is 1 / dinv[i] */
        D.val = malloc(sizeof(double) * D.rowptr[n]);
        for (int i = 0; i < n; i++)
            for (int e = C.rowptr[i]; e < C.rowptr[i + 1]; e++) D.val[e] = C.val[e] * ((1 / dinv[i]) / (4 + 2 * 2.0));
        double *bd = malloc(sizeof(double) * n), *dj = malloc(sizeof(double) * n);
        mk_csr_matvec(&D, xt, bd);
        for (int i = 0; i < n; i++) {
            double a = 0;
            for (int e = D.rowptr[i]; e < D.rowptr[i + 1]; e++)
                if (D.col[e] == i) a = D.val[e];
            dj[i] = 1 / a;
        }
        mk_gmres_report rj, rn0;
        memset(x, 0, sizeof(double) * n);
        rc = mk_gmres(&D, bd, x, MK_PC_JACOBI, &o, &rj);
        const int itj = ref_gmres(&D, dj, bd, xr, o.rtol * sqrt(sdot(bd, bd, n)), o.restart, o.maxit, &rnr);
        const int same = !memcmp(x, xr, sizeof(double) * n);
        memset(x, 0, sizeof(double) * n);
        const int rc0 = mk_gmres(&D, bd, x, MK_PC_NONE, &o, &rn0);
        CHECK(rc == 0 && rc0 == 0 && rj.iters == itj && same && rj.iters < rn0.iters,
              "GMRES(10) with Jacobi on rows scaled 8 to 10: %d iterations (reference %d, x bit for bit %s), none %d", rj.iters, itj, same ? "equal" : "DIFFERENT", rn0.iters);
        free(D.val), free(bd), free(dj);
    }
    /* matrix-free: the stencil, summed in the matrix's column order, gives mk_gmres's bits */
    {
        stencil s = {k, 2.0, 0};
        double *xs = malloc(sizeof(double) * n);
        memset(x, 0, sizeof(double) * n), memset(xs, 0, sizeof(double) * n);
        mk_gmres_report r1, r2;
        const int a1 = mk_gmres(&C, b, x, MK_PC_NONE, &o, &r1), a2 = mk_gmres_op(n, st_apply, &s, NULL, NULL, b, xs, &o, NULL, &r2);
        CHECK(a1 == 0 && a2 == 0 && r1.iters == r2.iters && !memcmp(x, xs, sizeof(double) * n) && s.calls == r2.nop,
              "matrix-free (a stencil callback) against mk_csr: %d and %d iterations, x bit for bit %s, %ld products", r1.iters, r2.iters,
              memcmp(x, xs, sizeof(double) * n) ? "DIFFERENT" : "equal", s.calls);
        /* the caller's work array gives the same bits */
        double *wk = malloc(sizeof(double) * MK_GMRES_WORK(n, o.restart));
        memset(xs, 0, sizeof(double) * n);
        mk_gmres_op(n, st_apply, &s, NULL, NULL, b, xs, &o, wk, &r2);
        CHECK(!memcmp(x, xs, sizeof(double) * n), "  with the caller's work array of MK_GMRES_WORK(n, m) doubles: the same bits");
        free(wk), free(xs);
    }
    /* b scaled by 2^600 and 2^-600: the same iterations and x scaled exactly */
    {
        double *bs = malloc(sizeof(double) * n), *xs = malloc(sizeof(double) * n);
        memset(x, 0, sizeof(double) * n);
        mk_gmres_report r0, r1;
        mk_gmres(&C, b, x, MK_PC_NONE, &o, &r0);
        int ok = 1;
        for (int s = -1; s <= 1; s += 2) {
            for (int i = 0; i < n; i++) bs[i] = ldexp(b[i], 600 * s);
            memset(xs, 0, sizeof(double) * n);
            const int a = mk_gmres(&C, bs, xs, MK_PC_NONE, &o, &r1);
            for (int i = 0; i < n; i++) ok &= xs[i] == ldexp(x[i], 600 * s);
            ok &= a == 0 && r1.iters == r0.iters && r1.res == ldexp(r0.res, 600 * s) && r1.bnorm == ldexp(r0.bnorm, 600 * s);
        }
        CHECK(ok, "b times 2^600 and 2^-600: %d iterations each time, x and the residual scaled bit for bit", r0.iters);
        free(bs), free(xs);
    }
    /* five distinct eigenvalues: GMRES ends in five iterations (the minimal polynomial's degree), with m >= 5 */
    {
        enum { N5 = 300 };
        double d[N5], b5[N5], x5[N5];
        for (int i = 0; i < N5; i++) d[i] = 1 + i % 5, b5[i] = 1 + 0.3 * sin(i);
        diagop D = {N5, d};
        mk_gmres_opts o5 = mk_gmres_defaults();
        o5.rtol = 1e-12;
        memset(x5, 0, sizeof x5);
        mk_gmres_report r5;
        rc = mk_gmres_op(N5, diag_apply, &D, NULL, NULL, b5, x5, &o5, NULL, &r5);
        double e5 = 0;
        for (int i = 0; i < N5; i++) e5 = fmax(e5, fabs(x5[i] - b5[i] / d[i]));
        CHECK(rc == 0 && r5.iters == 5 && e5 < 1e-12, "a diagonal operator with 5 distinct values: %d iterations (5), x off by %.1e", r5.iters, e5);
        /* m 3: restarted, more cycles */
        o5.restart = 3, o5.maxit = 300;
        memset(x5, 0, sizeof x5);
        rc = mk_gmres_op(N5, diag_apply, &D, NULL, NULL, b5, x5, &o5, NULL, &r5);
        CHECK(rc == 0 && r5.cycles >= 3 && r5.iters > 5, "  with m 3: %d iterations in %d cycles", r5.iters, r5.cycles);
        /* a singular operator: half its values 0 and b in both halves; GMRES solves the range and stops with 1 when the
           next cycle cannot lower |b - A x|, long before maxit, and does not read a zero column as converged */
        for (int i = 0; i < N5; i++) d[i] = i < N5 / 2 ? 1 + i % 5 : 0;
        o5 = mk_gmres_defaults();
        o5.rtol = 1e-10, o5.maxit = 3000;
        memset(x5, 0, sizeof x5);
        rc = mk_gmres_op(N5, diag_apply, &D, NULL, NULL, b5, x5, &o5, NULL, &r5);
        double nb = 0;
        for (int i = N5 / 2; i < N5; i++) nb += b5[i] * b5[i];
        double nb0 = 0, tr = 0, w5[N5];
        for (int i = 0; i < N5; i++) nb0 += b5[i] * b5[i];
        diag_apply(&D, x5, w5);
        for (int i = 0; i < N5; i++) tr += (b5[i] - w5[i]) * (b5[i] - w5[i]);
        CHECK(rc == 1 && r5.iters <= 2 * o5.restart && r5.res <= sqrt(nb0) && fabs(sqrt(tr) - r5.res) <= 1e-12 * sqrt(nb0) && r5.res >= sqrt(nb),
              "a singular operator, b half in its null space: 1 after %d iterations, x no worse than 0 (|b - A x| %.6f = the reported %.6f, |b| %.6f, its null part %.6f)",
              r5.iters, sqrt(tr), r5.res, sqrt(nb0), sqrt(nb));
        for (int i = 0; i < N5; i++) b5[i] = i < N5 / 2 ? 0 : 1;
        memset(x5, 0, sizeof x5);
        rc = mk_gmres_op(N5, diag_apply, &D, NULL, NULL, b5, x5, &o5, NULL, &r5);
        CHECK(rc == 1 && r5.res == sqrt(N5 / 2.0) && r5.iters <= 2, "  b all in the null space (A v = 0 at once): 1, |r| %.6f, %d iterations, not a convergence", r5.res, r5.iters);
    }
    {
        /* singular, b outside the range: a cycle takes a nearly dependent
           column (MGS rounding) and its step is huge. Its end judges b - A x: at maxit x goes back to the start it
           raised, and the recurrence passing a target under the least-squares minimum |b_0| is not a convergence */
        const double da[4] = {0, 0x1.36p+1, 0x1.8cp+0, 0x1.a4p+0}, ba[4] = {0x1.5b34p+8, -0x1.aa4p+3, 0x1.104p-1, -0x1.482p+3}, x0a[4] = {0, 0x1.98p-1, -0x1.6p-1, 0};
        const double db[6] = {0, 0x1.1cp+1, 0x1.62p+1, 0x1.0ap+1, 0x1.a8p+1, 0x1.86p+1}, bb[6] = {0x1.aecp+6, -0x1.31p+3, 0x1.a68p+3, -0x1.8dp+2, 0x1.338p+3, -0x1.fa8p+3};
        double xa[4], xb[6] = {0}, ta = 0, t0 = 0, tb = 0, nbb = 0;
        memcpy(xa, x0a, sizeof xa);
        diagop Da = {4, da}, Db = {6, db};
        mk_gmres_opts oa = {5, 4, 0x1.ad7f29abcaf48p-24, 0}, ob = {7, 200, 0x1.a728e9d17b6e6p-1, 0};
        mk_gmres_report qa, qb;
        const int ra = mk_gmres_op(4, diag_apply, &Da, NULL, NULL, ba, xa, &oa, NULL, &qa), rb = mk_gmres_op(6, diag_apply, &Db, NULL, NULL, bb, xb, &ob, NULL, &qb);
        for (int i = 0; i < 4; i++) ta += (ba[i] - da[i] * xa[i]) * (ba[i] - da[i] * xa[i]), t0 += (ba[i] - da[i] * x0a[i]) * (ba[i] - da[i] * x0a[i]);
        for (int i = 0; i < 6; i++) tb += (bb[i] - db[i] * xb[i]) * (bb[i] - db[i] * xb[i]), nbb += bb[i] * bb[i];
        ta = sqrt(ta), t0 = sqrt(t0), tb = sqrt(tb), nbb = sqrt(nbb);
        CHECK(ra == 1 && qa.iters == 4 && ta <= t0 && fabs(qa.res - ta) <= 1e-12 * t0 && rb == 1 && tb <= nbb && fabs(qb.res - tb) <= 1e-12 * nbb,
              "a singular diagonal, b outside its range: maxit 4 gives 1, |b - A x| %.6g (start %.6g, reported %.6g); a target %.6g under the least-squares minimum %.6g gives %d, |b - A x| %.6g (|b| %.6g, reported %.6g)",
              ta, t0, qa.res, ob.rtol * nbb, bb[0], rb, tb, nbb, qb.res);
    }
    /* the operator's units: A scaled by 1e-15 takes the iterations A does (the cycle's end is judged against the column,
       not against b's residual) */
    {
        mk_csr L;
        cd2(&L, 30, 0);
        const int m2 = L.n;
        double *b2 = malloc(sizeof(double) * m2), *x2 = malloc(sizeof(double) * m2);
        for (int i = 0; i < m2; i++) b2[i] = 1 + 0.5 * sin(0.3 * i);
        mk_gmres_opts os = mk_gmres_defaults();
        os.rtol = 1e-10;
        mk_gmres_report r1, r2;
        memset(x2, 0, sizeof(double) * m2);
        const int a1 = mk_gmres(&L, b2, x2, MK_PC_NONE, &os, &r1);
        for (int e = 0; e < L.rowptr[m2]; e++) L.val[e] *= 1e-15;
        memset(x2, 0, sizeof(double) * m2);
        const int a2 = mk_gmres(&L, b2, x2, MK_PC_NONE, &os, &r2);
        CHECK(a1 == 0 && a2 == 0 && abs(r1.iters - r2.iters) <= 2, "the 30 x 30 Laplacian and the same times 1e-15: %d and %d iterations", r1.iters, r2.iters);
        /* b's largest entry 2^-1030 and 2^-1060 (under the smallest normal): it converges as at b's own scale */
        int ok = 1, its[2] = {0, 0};
        for (int s = 0; s < 2; s++) {
            double *bs = malloc(sizeof(double) * m2);
            for (int i = 0; i < m2; i++) bs[i] = ldexp(b2[i], s ? -1060 : -1030);
            memset(x2, 0, sizeof(double) * m2);
            mk_gmres_report rt;
            const int rr = mk_gmres(&L, bs, x2, MK_PC_NONE, &os, &rt);
            /* at 2^-1030 the solve as at b's own scale; at 2^-1060 the products themselves keep 14 bits, so 1 is allowed,
               but never -1 and never a residual over |b| */
            ok &= s ? rr >= 0 && rt.res <= rt.bnorm && rt.bnorm > 0 : rr == 0 && rt.res <= 1e-10 * rt.bnorm && rt.bnorm > 0;
            its[s] = rt.iters;
            free(bs);
        }
        CHECK(ok && abs(its[0] - r2.iters) <= 2, "b scaled to 2^-1030 and 2^-1060 (subnormal: 44 and 14 bits left): %d iterations to the target, and %d before it stopped (%d at its own scale)", its[0], its[1],
              r2.iters);
        mk_csr_free(&L), free(b2), free(x2);
    }
    /* a singular operator whose column falls into the span of the last ones: diag(1, 0, 1), b = (1, 2, 3), m 2. The least
       |b - A x| is 2; x must not take a huge null-space part */
    {
        double d3[3] = {1, 0, 1}, b3[3] = {1, 2, 3}, x3[3] = {0, 0, 0};
        diagop D3 = {3, d3};
        mk_gmres_opts o3 = mk_gmres_defaults();
        o3.restart = 2, o3.rtol = 1e-12;
        mk_gmres_report r3;
        const int a3 = mk_gmres_op(3, diag_apply, &D3, NULL, NULL, b3, x3, &o3, NULL, &r3);
        CHECK(a3 == 1 && fabs(r3.res - 2) <= 1e-12 && fabs(x3[0] - 1) < 1e-12 && fabs(x3[2] - 3) < 1e-12 && fabs(x3[1]) < 10,
              "diag(1, 0, 1) x = (1, 2, 3), m 2: 1, |r| %.15g (least 2), x = (%.3g, %.3g, %.3g)", r3.res, x3[0], x3[1], x3[2]);
    }
    /* maxit, zero b, and the stop's report */
    {
        mk_gmres_opts om = o;
        om.maxit = 7;
        memset(x, 0, sizeof(double) * n);
        rc = mk_gmres(&C, b, x, MK_PC_NONE, &om, &rp);
        const double tr = tresid(&C, b, x);
        CHECK(rc == 1 && rp.iters == 7 && tr < rp.bnorm && fabs(tr - rp.res) <= 1e-9 * rp.bnorm, "maxit 7: 1 after 7 iterations, |b - A x| %.6e = the reported %.6e", tr, rp.res);
        double *z0 = calloc(n, sizeof(double));
        for (int i = 0; i < n; i++) x[i] = 0;
        rc = mk_gmres(&C, z0, x, MK_PC_NONE, &o, &rp);
        int allz = 1;
        for (int i = 0; i < n; i++) allz &= x[i] == 0;
        CHECK(rc == 0 && rp.iters == 0 && rp.res == 0 && allz, "b = 0: 0 at once, x stays 0");
        om = o, om.rtol = 0, om.atol = 1e-6 * rp.bnorm + 1e-3;
        memset(x, 0, sizeof(double) * n);
        rc = mk_gmres(&C, b, x, MK_PC_NONE, &om, &rp);
        CHECK(rc == 0 && rp.res <= om.atol && rp.res > 0.01 * om.atol, "atol %.3e alone: stops at |r| %.3e", om.atol, rp.res);
        free(z0);
    }
    /* IC(0) on a symmetric matrix: fewer iterations than none */
    {
        mk_csr L;
        cd2(&L, k, 0);
        mk_csr_matvec(&L, xt, b);
        mk_gmres_report ri, r0;
        memset(x, 0, sizeof(double) * n);
        const int a = mk_gmres(&L, b, x, MK_PC_IC0, &o, &ri);
        memset(x, 0, sizeof(double) * n);
        const int a0 = mk_gmres(&L, b, x, MK_PC_NONE, &o, &r0);
        CHECK(a == 0 && a0 == 0 && 2 * ri.iters < r0.iters, "GMRES(10) on the 48 x 48 Laplacian: IC(0) %d iterations, none %d", ri.iters, r0.iters);
        memset(x, 0, sizeof(double) * n);
        const int a3 = mk_gmres(&L, b, x, MK_PC_BJACOBI3, &o, &ri);
        CHECK(a3 == 0, "  block-Jacobi 3 x 3: %d, %d iterations", a3, ri.iters);
        mk_csr_free(&L);
        mk_csr_matvec(&C, xt, b);
    }
    /* refusals and failures */
    {
        mk_gmres_opts bad = o;
        int r = 0;
        r += mk_gmres_op(-1, cnt_mv, &cc, NULL, NULL, b, x, &o, NULL, NULL) == -1;
        r += mk_gmres_op(n, NULL, &cc, NULL, NULL, b, x, &o, NULL, NULL) == -1;
        bad.restart = 0, r += mk_gmres_op(n, cnt_mv, &cc, NULL, NULL, b, x, &bad, NULL, NULL) == -1;
        bad = o, bad.restart = MK_GMRES_MAXM + 1, r += mk_gmres_op(n, cnt_mv, &cc, NULL, NULL, b, x, &bad, NULL, NULL) == -1;
        bad = o, bad.maxit = -1, r += mk_gmres_op(n, cnt_mv, &cc, NULL, NULL, b, x, &bad, NULL, NULL) == -1;
        bad = o, bad.rtol = NAN, r += mk_gmres_op(n, cnt_mv, &cc, NULL, NULL, b, x, &bad, NULL, NULL) == -1;
        bad = o, bad.atol = -1, r += mk_gmres_op(n, cnt_mv, &cc, NULL, NULL, b, x, &bad, NULL, NULL) == -1;
        r += mk_gmres(&C, b, x, MK_PC_JACOBI | MK_PC_MEANFREE, &o, NULL) == -1;
        r += mk_gmres(&C, b, x, 4, &o, NULL) == -1;
        CHECK(r == 9, "refused: n < 0, no operator, m 0, m past MK_GMRES_MAXM, maxit < 0, rtol NaN, atol < 0, MK_PC_MEANFREE, kind 4 (%d of 9)", r);
        counted cf = {&C, 0, 5};
        memset(x, 0, sizeof(double) * n);
        const int f1 = mk_gmres_op(n, cnt_mv, &cf, NULL, NULL, b, x, &o, NULL, &rp);
        memset(x, 0, sizeof(double) * n);
        const int f2 = mk_gmres_op(n, cnt_mv, &cc, fail_pc, NULL, b, x, &o, NULL, NULL);
        memset(x, 0, sizeof(double) * n);
        const int f3 = mk_gmres_op(n, cnt_mv, &cc, nan_pc, &C, b, x, &o, NULL, NULL);
        double *bn = malloc(sizeof(double) * n);
        memcpy(bn, b, sizeof(double) * n), bn[3] = NAN;
        memset(x, 0, sizeof(double) * n);
        const int f4 = mk_gmres(&C, bn, x, MK_PC_NONE, &o, NULL);
        CHECK(f1 == -1 && rp.iters == 4 && f2 == -1 && f3 == -1 && f4 == -1, "-1 for an operator failing at its 5th product (after %d iterations), a failing preconditioner, a NaN from it, a NaN in b",
              rp.iters);
        free(bn);
    }

    /* ---- the Chebyshev smoother on the 1-D Laplacian: D^-1 A has eigenvalues 1 - cos(j pi / (N + 1)), vectors sin ---- */
    {
        enum { N = 200 };
        int ri[3 * N], ci[3 * N], z = 0;
        double v[3 * N];
        for (int i = 0; i < N; i++) {
            ri[z] = i, ci[z] = i, v[z++] = 2;
            if (i) ri[z] = i, ci[z] = i - 1, v[z++] = -1;
            if (i < N - 1) ri[z] = i, ci[z] = i + 1, v[z++] = -1;
        }
        mk_csr L;
        mk_csr_from_triplets(&L, N, z, ri, ci, v);
        mk_cheb S1, S15, S400;
        mk_cheb_opts co = mk_cheb_defaults();
        co.power_its = 1, mk_cheb_init(&S1, &L, &co);
        mk_cheb_init(&S15, &L, NULL);
        co.power_its = 400, mk_cheb_init(&S400, &L, &co);
        const double lx = 1 + cos(T_PI / (N + 1));
        CHECK(S1.lmax < S15.lmax && S15.lmax < S400.lmax && S400.lmax <= lx * (1 + 1e-14) && S400.lmax > lx * (1 - 1e-2) && S15.lmax > 0.75 * lx,
              "power iterations on D^-1 A: 1 gives %.6f, 30 (the default) %.6f, 400 %.6f, rising to its largest value %.6f", S1.lmax, S15.lmax, S400.lmax, lx);
        mk_cheb_free(&S1);
        /* from zero, b = A v_j: x = (1 - r(lambda_j)) v_j, r the Chebyshev residual polynomial over [hi / ratio, hi] */
        const double hi = 1.1 * S15.lmax, lo = hi / 20, th = 0.5 * (hi + lo), de = 0.5 * (hi - lo);
        double vj[N], bj[N], xx[N], worst = 0;
        static const int js[] = {1, 7, 60, 150, 199}, ds[] = {1, 2, 3, 5};
        for (int a = 0; a < 5; a++)
            for (int q = 0; q < 4; q++) {
                const int j = js[a], d = ds[q];
                const double lam = 1 - cos(j * T_PI / (N + 1)), rr = cheb_t(d, (th - lam) / de) / cheb_t(d, th / de);
                for (int i = 0; i < N; i++) vj[i] = sin(j * T_PI * (i + 1) / (N + 1));
                mk_csr_matvec(&L, vj, bj);
                mk_cheb_smooth(&S15, bj, xx, 1, d);
                for (int i = 0; i < N; i++) worst = fmax(worst, fabs(xx[i] - (1 - rr) * vj[i]));
            }
        CHECK(worst < 1e-12, "the smoother from zero on 5 eigenvectors at degrees 1, 2, 3 and 5: (1 - r(lambda)) v within %.1e", worst);
        /* from x = v_i with b = A v_j: x = v_j - r(lambda_j) v_j + r(lambda_i) v_i */
        worst = 0;
        double vi[N];
        for (int a = 0; a < 4; a++) {
            const int j = js[a], i2 = js[a + 1], d = 3;
            const double lj = 1 - cos(j * T_PI / (N + 1)), li = 1 - cos(i2 * T_PI / (N + 1));
            const double rj = cheb_t(d, (th - lj) / de) / cheb_t(d, th / de), rI = cheb_t(d, (th - li) / de) / cheb_t(d, th / de);
            for (int i = 0; i < N; i++) vj[i] = sin(j * T_PI * (i + 1) / (N + 1)), vi[i] = sin(i2 * T_PI * (i + 1) / (N + 1)), xx[i] = vi[i];
            mk_csr_matvec(&L, vj, bj);
            mk_cheb_smooth(&S15, bj, xx, 0, d);
            for (int i = 0; i < N; i++) worst = fmax(worst, fabs(xx[i] - (vj[i] - rj * vj[i] + rI * vi[i])));
        }
        CHECK(worst < 1e-12, "the smoother from x on pairs of eigenvectors at degree 3: within %.1e of its polynomial", worst);
        /* as a preconditioner: CG with it on the 1-D Laplacian, fewer iterations than none */
        double bb[N], x1[N], x2[N];
        for (int i = 0; i < N; i++) bb[i] = 1 + sin(0.1 * i), x1[i] = x2[i] = 0;
        int i1, i2;
        double r1, r2;
        const int c1 = mk_cg_pc(&L, bb, x1, mk_cheb_pc, &S15, 1e-10, 2000, &i1, &r1), c2 = mk_cg(&L, bb, x2, MK_PC_NONE, 1e-10, 2000, &i2, &r2);
        double dx = 0;
        for (int i = 0; i < N; i++) dx = fmax(dx, fabs(x1[i] - x2[i]));
        CHECK(c1 == 0 && c2 == 0 && 3 * i1 < 2 * i2 && dx < 1e-6, "mk_cg_pc with the smoother (degree 2): %d iterations, mk_cg none %d, the answers %.1e apart", i1, i2, dx);
        int r = 0;
        for (int i = 0; i < N; i++) x1[i] = 0;
        co = mk_cheb_defaults(), co.deg = 0, r += mk_cheb_init(&S1, &L, &co) == -1;
        co = mk_cheb_defaults(), co.ratio = 1, r += mk_cheb_init(&S1, &L, &co) == -1;
        co = mk_cheb_defaults(), co.boost = 0, r += mk_cheb_init(&S1, &L, &co) == -1;
        co = mk_cheb_defaults(), co.power_its = 0, r += mk_cheb_init(&S1, &L, &co) == -1;
        r += mk_cheb_init(&S1, NULL, NULL) == -1;
        r += mk_cheb_smooth(&S15, bb, x1, 1, 0) == -1;
        r += mk_cheb_smooth(&S1, bb, x1, 1, 2) == -1; /* not built: its init failed */
        r += mk_cg_pc(&L, bb, x1, NULL, NULL, 1e-10, 100, &i1, &r1) == -1 && i1 == 0 && isnan(r1);
        r += mk_cg_pc(&L, bb, x1, fail_pc, NULL, 1e-10, 100, &i1, &r1) == -1;
        r += mk_bicgstab_pc(&L, bb, x1, NULL, NULL, 1e-10, 100, &i1, &r1) == -1;
        r += mk_bicgstab_pc(&L, bb, x1, fail_pc, NULL, 1e-10, 100, &i1, &r1) == -1;
        CHECK(r == 11, "refused: degree 0, ratio 1, boost 0, no power iteration, no matrix, smoothing of degree 0 or unbuilt; mk_cg_pc and mk_bicgstab_pc without or with a failing M (%d of 11)", r);
        mk_cheb_free(&S15), mk_cheb_free(&S400), mk_csr_free(&L);
    }
    /* the start reaches the top modes: 15 iterations on the 256 x 256 Laplacian come within 5 % of its largest value
       (a smooth start, 1 + sin(1 + i) / 2, reached 0.84) */
    {
        mk_csr L;
        cd2(&L, 256, 0);
        mk_cheb S;
        mk_cheb_opts co = mk_cheb_defaults();
        co.power_its = 15;
        mk_cheb_init(&S, &L, &co);
        const double lx = 1 + cos(T_PI / 257);
        CHECK(S.lmax > 0.95 * lx && S.lmax <= lx * (1 + 1e-14), "15 power iterations on the 256 x 256 Laplacian: %.4f of D^-1 A's largest value", S.lmax / lx);
        mk_cheb_free(&S), mk_csr_free(&L);
    }
    /* mk_bicgstab_pc with the smoother on mild convection-diffusion: fewer iterations than none */
    {
        mk_csr M;
        cd2(&M, k, 0.3);
        mk_csr_matvec(&M, xt, b);
        mk_cheb S;
        mk_cheb_init(&S, &M, NULL);
        int i1, i2;
        double r1, r2;
        memset(x, 0, sizeof(double) * n), memset(xr, 0, sizeof(double) * n);
        const int c1 = mk_bicgstab_pc(&M, b, x, mk_cheb_pc, &S, 1e-10, 3000, &i1, &r1), c2 = mk_bicgstab(&M, b, xr, MK_PC_NONE, 1e-10, 3000, &i2, &r2);
        CHECK(c1 == 0 && c2 == 0 && 3 * i1 < 2 * i2 && r1 <= 1e-10, "mk_bicgstab_pc with the smoother, convection-diffusion c 0.3: %d iterations (relres %.1e), none %d", i1, r1, i2);
        mk_gmres_report rg, r0;
        memset(x, 0, sizeof(double) * n);
        const int g1 = mk_gmres_op(n, mk_gm_mv_, &(mk_gm_csr_){&M, {0}}, mk_cheb_pc, &S, b, x, &o, NULL, &rg);
        memset(x, 0, sizeof(double) * n);
        const int g0 = mk_gmres(&M, b, x, MK_PC_NONE, &o, &r0);
        CHECK(g1 == 0 && g0 == 0 && 3 * rg.iters < 2 * r0.iters, "mk_gmres_op with the smoother: %d iterations, none %d", rg.iters, r0.iters);
        mk_cheb_free(&S), mk_csr_free(&M);
    }
    mk_csr_free(&C), free(xt), free(b), free(x), free(xr), free(dinv);
    range_rows();
    return wrong;
}
