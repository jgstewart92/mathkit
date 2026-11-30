/* mathkit: minimization inside a box, lo_i <= x_i <= hi_i, each bound per variable. A bound may be infinite (-INFINITY
   below, INFINITY above), and lo or hi NULL is no bound on that side for every variable. A variable with lo_i == hi_i is
   fixed: it is left out of the search, which runs on the other variables as a smaller problem, and fn or fg sees it at
   that value. A start outside the box is moved onto it (each x_i clamped to [lo_i, hi_i]), as L-BFGS-B does. Refused,
   with nothing called: a NaN bound, lo_i > hi_i, lo_i = +inf or hi_i = -inf (no point), a start not finite. Every point
   fn or fg sees is inside the box (a variable with no bound on either side passes a NaN the search makes through, as
   the unbounded call would).

   mk_nm_box, mk_cmaes_box: mk_opt.h's mk_nm and mk_cmaes, unchanged, search y over all of R^n while fn sees x = T(y).
   T, per variable, is Hansen's linear-quadratic box transformation (the cma package's BoxConstraintsLinQuadTransformation):
   the identity more than a margin a inside a bound; over the margin a quadratic, lo + (y - (lo - a))^2 / (4 a), that
   meets the bound with slope 0 at y = lo - a; mirrored beyond, and periodic between two finite bounds. T is once
   differentiable, so a minimum on a bound is an ordinary smooth minimum in y: the simplex and CMA-ES's step size shrink
   onto it as onto any other, x nearing the bound as the square of y's distance (y within 1e-8 puts x within about
   1e-16 / a, a few units of rounding, of the bound; L-BFGS-B lands on it exactly). (Clamping y instead leaves a flat region
   outside the box: there a simplex stops early and CMA-ES's step size wanders and can diverge; folding y leaves a kink
   at the bound, which slows both.) The margin is a = min((hi - lo) / 2, (1 + |bound|) / 20), Hansen's default. While
   every point stays a margin inside every bound, and always for infinite bounds, fn sees y itself: the result is the
   unbounded call's, bit for bit.
     mk_nm_box: as mk_nm, with lo and hi; step is the first simplex's size in x's units (in y, the same inside the
     margins). Returns the value at p, or NaN (*evals 0) for n outside 1..MK_NM_MAX or a refused box or start.
     mk_cmaes_box: as mk_cmaes, with lo and hi; sigma0 and scale in x's units (a fixed variable's scale is not read).
     Returns f at x, or NaN with status -1 for what mk_cmaes refuses or a refused box or start. With every variable
     fixed: one call of fn, status 0 at or under ftarget, else 1. Without ftarget give xtol about 1e-8: at a bound T's
     slope 0 makes f the same to rounding for y within about sqrt(4 a eps |f| / |f'|) (1e-8) of it, where x is already
     within eps |f| / |f'| of the bound (f's own resolution), and the default 1e-12 then waits for the step size to
     reach it by chance (as mk_cmaes does at any minimum where f is not 0), sometimes to the budget or a status of -1.

   mk_lbfgsb: L-BFGS-B (Byrd, Lu, Nocedal and Zhu 1995) with gradients. Each iteration: the generalized Cauchy point,
   the first minimum of the limited-memory model B = theta I - W M W^T along the projected steepest-descent path
   (breakpoints in order, variables reaching their bounds at the same point leaving together, the path scaled by the
   gradient of the variables that move); the model's minimum over the variables still free there, by the direct
   primal method (Sherman-Morrison-Woodbury on the 2k x 2k middle matrix, two Cholesky factors), projected onto the
   box (Morales and Nocedal 2011), or cut back along it to stay in the box when the projection is not downhill or the
   model there is above its value at the Cauchy point (a test beyond Morales and Nocedal's: a projection can undo the
   Cauchy point's progress, leaving g.d at rounding); a strong-Wolfe search (c1 1e-4, c2
   0.9, safeguarded cubic interpolation, as mk_lbfgs's) along the line to that point, its longest step the box's edge;
   from an empty memory a first step of length min(|d|, 1). It takes the best sufficient-decrease step if zoom stops
   short of the curvature condition. A pair (s, y) is kept when the cosine of s and y is over
   1e-12 and s.y >= DBL_MIN, as in mk_lbfgs; theta = y.y / s.y of the newest. A variable held at a bound through a step
   (s_i = 0 there) gives that pair y_i = 0, so the changes of its gradient, which the bound absorbs, do not enter theta
   or the curvature of the free variables. Directions and the path are scaled by powers of two, so gradients to about
   1e300 neither overflow nor change the iterates.
   With no finite bound on any free variable the call is mk_lbfgs (on the free variables when some are fixed): the same
   bytes, iterations and status, mk_lbfgs's statuses then applying in place of these. With every variable fixed: one
   call, status 0 (-1 when f is not finite).
   Stops (o->status): 0 when the projected gradient is small, max_i |P(x - g)_i - x_i| <= gtol, P clamping to the box
   (Byrd et al.'s measure: a variable at a bound with g pushing out counts 0, one within d of it at most d); also 0, or
   1 when that is not small, when a step lowers f by under ftol max(|f|, 1); 1 when no lower f is found along the
   model's direction even after the memory is dropped, and again with the empty model's theta rescaled to 2^(e(g) - e(x))
   when its step rounded to nothing or theta 1 is past 2^30 out of that scale (f at its rounding: x is then resolved to
   about sqrt(eps |f| / lambda), lambda the curvature); 2 at the iteration limit; -1 when f or g is not finite at the start. o is mk_lbfgs's
   options, read the same way (m, iters, gtol on the projected gradient, ftol; iters_used, status, evals out); NULL for
   the defaults. Returns f at x, or NaN with status -1 (counts 0) for n < 1, a refused box or start, a work size past
   SIZE_MAX or m over 46340 (on the L-BFGS-B path), or no memory. Memory: about (2 m + 12) n doubles and 3 n ints.

   No state: fn and fg are called from the calling thread. Header only, C23 (and C11); uses mk_opt.h and mk_linalg.h. */
#ifndef MK_BOPT_H
#define MK_BOPT_H
#include "mk_linalg.h"
#include "mk_opt.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static inline double mk_box_lo_(const double *lo, int i) { return lo ? lo[i] : -(double)INFINITY; }
static inline double mk_box_hi_(const double *hi, int i) { return hi ? hi[i] : (double)INFINITY; }
static inline double mk_box_clamp_(double x, double l, double h) { return x < l ? l : x > h ? h : x; }

/* 0, or -1 for a NaN bound, lo > hi, a box with no point (lo +inf or hi -inf) or a start not finite */
static inline int mk_box_args_(int n, const double *x, const double *lo, const double *hi)
{
    for (int i = 0; i < n; i++) {
        const double l = mk_box_lo_(lo, i), h = mk_box_hi_(hi, i);
#if defined(MK_MUTATE) && MK_MUTATE == 590
        if (!(l <= h) || !isfinite(x[i])) return -1; /* planted fault: an empty side let through */
#else
        if (!(l <= h) || l == (double)INFINITY || h == -(double)INFINITY || !isfinite(x[i])) return -1;
#endif
    }
    return 0;
}

/* T's margin at bound b of [l, h]: min((h - l) / 2, (1 + |b|) / 20) */
static inline double mk_box_margin_(double l, double h, double b)
{
    if (!isfinite(b)) return 0;
    const double a = (1 + fabs(b)) / 20, w = (h - l) / 2;
    return w < a ? w : a;
}

/* x = T(y) for [l, h] with margins al, au; inside the box for every finite y */
static inline double mk_box_t_(double y, double l, double h, double al, double au)
{
#if !(defined(MK_MUTATE) && MK_MUTATE == 613) /* planted fault 613: no bounds, and a NaN y taken to a bound */
    if (!isfinite(l) && !isfinite(h)) return y; /* no bounds: the identity, a NaN included (as the unbounded call sees it) */
#endif
    if (y >= l + al && y <= h - au) return y; /* the identity */
    const double a = l - al, b = h + au;
    if (isfinite(l) && isfinite(h)) {
        if (y < a || y > b) {
            const double per = 2 * (b - a);
            if (isfinite(per) && isfinite(y - a)) { /* into one period [a, a + 2 (b - a)) */
                double t = fmod(y - a, per);
                if (t < 0) t += per;
                y = a + t;
            } else y = y > b ? b - (y - b) : a + (a - y); /* a box near the range of doubles: one mirror */
        }
#if !(defined(MK_MUTATE) && MK_MUTATE == 591) /* planted fault 591: no mirror at the upper end of the period */
        if (y > b) y = b - (y - b);
#endif
    } else if (isfinite(l)) {
        if (y < a) y = a + (a - y);
    } else if (y > b) y = b - (y - b);
    double x = y;
#if defined(MK_MUTATE) && MK_MUTATE == 592
    if (isfinite(l) && y < l + al) x = l + (y - a) * (y - a) / (2 * al); /* planted fault: the quadratic twice as steep */
#else
#if defined(MK_MUTATE) && MK_MUTATE == 747
    if (isfinite(l) && y < l + al) x = l + (y - a) * (y - a) / (4 * al); /* planted fault: the square at any margin */
#else
    if (isfinite(l) && y < l + al) x = al < 0x1p500 ? l + (y - a) * (y - a) / (4 * al) : l + al * ((y - a) / (2 * al)) * ((y - a) / (2 * al));
#endif
#endif
    /* past a margin of 2^500 the square is formed in units of 2 a: (y - a)^2 overflows from a margin of about 6.7e153 */
    else if (isfinite(h) && y > h - au) x = au < 0x1p500 ? h - (y - b) * (y - b) / (4 * au) : h - au * ((y - b) / (2 * au)) * ((y - b) / (2 * au));
#if defined(MK_MUTATE) && MK_MUTATE == 593
    return x; /* planted fault: an overflow past a bound let out */
#else
    return x >= l ? (x <= h ? x : h) : l; /* in the box whatever overflowed (a NaN to l) */
#endif
}
/* a y with T(y) = x (to rounding), for x in [l, h] */
static inline double mk_box_tinv_(double x, double l, double h, double al, double au)
{
    if (x >= l + al && x <= h - au) return x;
#if defined(MK_MUTATE) && MK_MUTATE == 608
    return x; /* planted fault: the start taken as y inside a margin */
#endif
    /* the root of a product past 2^500 as the product of roots: a (x - l) overflows from a margin of about 1.3e154 */
    if (isfinite(l) && x < l + al) return l - al + 2 * (al < 0x1p500 ? sqrt(al * (x - l)) : sqrt(al) * sqrt(x - l));
    return h + au - 2 * (au < 0x1p500 ? sqrt(au * (h - x)) : sqrt(au) * sqrt(h - x));
}

/* the search's view of the caller's problem: the free variables, their bounds and margins, the full point */
typedef struct {
    mk_fn fn;
    mk_fgfn fg;
    void *ctx;
    int nf;               /* free variables */
    const int *ix;        /* the free variables' indices */
    double *x, *g;        /* the full point (fixed variables at their value), the full gradient */
    const double *l, *h, *al, *au;
} mk_box_ctx_;

static inline double mk_box_fn_(const double *y, void *c)
{
    const mk_box_ctx_ *b = (const mk_box_ctx_ *)c;
    for (int k = 0; k < b->nf; k++) b->x[b->ix[k]] = mk_box_t_(y[k], b->l[k], b->h[k], b->al[k], b->au[k]);
    return b->fn(b->x, b->ctx);
}
static inline double mk_box_fg_(const double *y, double *gy, void *c)
{
    const mk_box_ctx_ *b = (const mk_box_ctx_ *)c;
    for (int k = 0; k < b->nf; k++) b->x[b->ix[k]] = y[k];
    const double f = b->fg(b->x, b->g, b->ctx);
    for (int k = 0; k < b->nf; k++) gy[k] = b->g[b->ix[k]];
    return f;
}
/* the start clamped into x[n]; the free variables' indices, bounds, margins (when al is given) and y = T^-1(x); their
   count */
static inline int mk_box_setup_(int n, const double *p, const double *lo, const double *hi, double *x, int *ix, double *l, double *h, double *al,
                                double *au, double *y)
{
    int nf = 0;
    for (int i = 0; i < n; i++) {
        const double li = mk_box_lo_(lo, i), hi_ = mk_box_hi_(hi, i);
#if defined(MK_MUTATE) && MK_MUTATE == 609
        x[i] = p[i]; /* planted fault: a start outside the box kept */
#else
        x[i] = mk_box_clamp_(p[i], li, hi_);
#endif
        if (li == hi_) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 594
        ix[nf] = i, l[nf] = mk_box_lo_(lo, nf), h[nf] = mk_box_hi_(hi, nf); /* planted fault: the bounds of the variable by its place among the free ones */
#else
        ix[nf] = i, l[nf] = li, h[nf] = hi_;
#endif
        if (al) {
            al[nf] = mk_box_margin_(li, hi_, li), au[nf] = mk_box_margin_(li, hi_, hi_);
            y[nf] = mk_box_tinv_(x[i], li, hi_, al[nf], au[nf]);
        }
        nf++;
    }
    return nf;
}

static inline double mk_nm_box(mk_fn fn, void *ctx, int n, double *p, const double *step, const double *lo, const double *hi, int iters, double tol,
                               long *evals)
{
    if (n < 1 || n > MK_NM_MAX || mk_box_args_(n, p, lo, hi)) { if (evals) *evals = 0; return NAN; }
    int ix[MK_NM_MAX];
    double x[MK_NM_MAX], l[MK_NM_MAX], h[MK_NM_MAX], al[MK_NM_MAX], au[MK_NM_MAX], y[MK_NM_MAX], st[MK_NM_MAX];
    const int nf = mk_box_setup_(n, p, lo, hi, x, ix, l, h, al, au, y);
    if (nf == 0) {
        const double v = fn(x, ctx);
        memcpy(p, x, sizeof *p * (size_t)n);
        if (evals) *evals = 1;
        return v;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 607
    for (int k = 0; k < nf; k++) st[k] = step[k]; /* planted fault: the steps of the first variables, not the free ones */
#else
    for (int k = 0; k < nf; k++) st[k] = step[ix[k]];
#endif
    mk_box_ctx_ b = {fn, NULL, ctx, nf, ix, x, NULL, l, h, al, au};
    const double v = mk_nm(mk_box_fn_, &b, nf, y, st, iters, tol, evals);
    for (int k = 0; k < nf; k++) x[ix[k]] = mk_box_t_(y[k], l[k], h[k], al[k], au[k]);
    memcpy(p, x, sizeof *p * (size_t)n);
    return v;
}

static inline double mk_cmaes_box(mk_fn fn, void *ctx, int n, double *x, const double *lo, const double *hi, mk_cmaes_opts *o)
{
    if (n < 1 || n > MK_CMA_MAX || !o || o->lambda == 1 || mk_box_args_(n, x, lo, hi)) { if (o) o->status = -1, o->evals = 0; return NAN; }
    int ix[MK_CMA_MAX];
    double xf[MK_CMA_MAX], l[MK_CMA_MAX], h[MK_CMA_MAX], al[MK_CMA_MAX], au[MK_CMA_MAX], y[MK_CMA_MAX], sc[MK_CMA_MAX];
    const int nf = mk_box_setup_(n, x, lo, hi, xf, ix, l, h, al, au, y);
    if (nf == 0) {
        const double v = fn(xf, ctx);
        memcpy(x, xf, sizeof *x * (size_t)n);
        o->evals = 1, o->status = o->ftarget != 0 && v <= o->ftarget ? 0 : 1;
        return v;
    }
    mk_cmaes_opts oo = *o;
    if (o->scale) {
#if defined(MK_MUTATE) && MK_MUTATE == 606
        for (int k = 0; k < nf; k++) sc[k] = o->scale[k]; /* planted fault: the scales of the first variables */
#else
        for (int k = 0; k < nf; k++) sc[k] = o->scale[ix[k]];
#endif
        oo.scale = sc;
    }
    mk_box_ctx_ b = {fn, NULL, ctx, nf, ix, xf, NULL, l, h, al, au};
    const double v = mk_cmaes(mk_box_fn_, &b, nf, y, &oo);
    o->evals = oo.evals, o->status = oo.status;
    for (int k = 0; k < nf; k++) xf[ix[k]] = mk_box_t_(y[k], l[k], h[k], al[k], au[k]);
    memcpy(x, xf, sizeof *x * (size_t)n);
    return v;
}

/* ---- L-BFGS-B ---- */

/* the limited memory: k pairs, oldest first; pair j is in slot (head - k + j) mod m of S and Y (m n each). SY[a m + b] =
   s_a.y_b and SS[a m + b] = s_a.s_b, oldest first; K the Cholesky factor of theta S'S + L D^-1 L' (k x k, dense), where
   D = diag(s_j.y_j) and L the strictly lower part of S'Y; theta = y.y / s.y of the newest pair */
typedef struct {
    int n, m, k, head;
    double *S, *Y, *SY, *SS, *K, theta;
} mk_lbb_mem_;

static inline size_t mk_lbb_slot_(const mk_lbb_mem_ *q, int j) { const int s = q->head - q->k + j; return (size_t)(s < 0 ? s + q->m : s) * (size_t)q->n; }
static inline const double *mk_lbb_s_(const mk_lbb_mem_ *q, int j) { return q->S + mk_lbb_slot_(q, j); }
static inline const double *mk_lbb_y_(const mk_lbb_mem_ *q, int j) { return q->Y + mk_lbb_slot_(q, j); }

/* K formed and factored: 0, or -1 when it is not positive definite */
static inline int mk_lbb_factor_(mk_lbb_mem_ *q)
{
    const int k = q->k, m = q->m;
    for (int a = 0; a < k; a++)
        for (int b = 0; b <= a; b++) {
            double s = q->theta * q->SS[a * m + b];
            for (int c = 0; c < b; c++) s += q->SY[a * m + c] * (q->SY[b * m + c] / q->SY[c * m + c]); /* divided first: s.y up to 1e308 */
            q->K[a * k + b] = q->K[b * k + a] = s;
        }
    return mk_chol(q->K, k);
}
/* out[2k] = M v (M the inverse of [-D L'; L theta S'S]), by K: b = K^-1 (v2 + L D^-1 v1), a = D^-1 (L' b - v1) */
static inline void mk_lbb_msolve_(const mk_lbb_mem_ *q, const double *v, double *out)
{
    const int k = q->k, m = q->m;
    double *a = out, *b = out + k;
    for (int i = 0; i < k; i++) {
        double s = v[k + i];
        for (int j = 0; j < i; j++) { /* past 1e154 SY v overflows: then v / SY_jj first, as mk_lbb_factor_ does (the bytes below kept) */
            const double t = q->SY[i * m + j] * v[j];
#if defined(MK_MUTATE) && MK_MUTATE == 750
            s += t / q->SY[j * m + j]; /* planted fault: the product first at any size */
#else
            s += isfinite(t) ? t / q->SY[j * m + j] : q->SY[i * m + j] * (v[j] / q->SY[j * m + j]);
#endif
        }
        b[i] = s;
    }
    mk_chol_solve(q->K, k, b);
    for (int i = 0; i < k; i++) {
        double s = -v[i];
        for (int c = i + 1; c < k; c++) s += q->SY[c * m + i] * b[c];
#if defined(MK_MUTATE) && MK_MUTATE == 595
        a[i] = s; /* planted fault: D^-1 left out */
#else
        a[i] = s / q->SY[i * m + i];
#endif
    }
}
/* row i of W = [Y, theta S]: w[2k] */
static inline void mk_lbb_wrow_(const mk_lbb_mem_ *q, int i, double *w)
{
    for (int j = 0; j < q->k; j++) w[j] = mk_lbb_y_(q, j)[i], w[q->k + j] = q->theta * mk_lbb_s_(q, j)[i];
}
static inline double mk_lbb_dot_(const double *a, const double *b, int n)
{
    double s = 0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}
/* a pair added (the oldest dropped when the memory is full): S'Y, S'S and theta brought up to date; 0, or -1 when K is
   not positive definite (the memory is then emptied) */
static inline int mk_lbb_push_(mk_lbb_mem_ *q, const double *s, const double *y)
{
    const int n = q->n, m = q->m;
    memcpy(q->S + (size_t)q->head * n, s, sizeof *s * (size_t)n);
    memcpy(q->Y + (size_t)q->head * n, y, sizeof *y * (size_t)n);
    q->head = (q->head + 1) % m;
    if (q->k < m) q->k++;
#if !(defined(MK_MUTATE) && MK_MUTATE == 610) /* planted fault 610: a full memory's products not moved up with the ring */
    else
        for (int a = 0; a + 1 < m; a++)
            for (int b = 0; b + 1 < m; b++) q->SY[a * m + b] = q->SY[(a + 1) * m + b + 1], q->SS[a * m + b] = q->SS[(a + 1) * m + b + 1];
#endif
    const int k = q->k, z = k - 1;
    for (int a = 0; a < k; a++) {
        const double *sa = mk_lbb_s_(q, a), *ya = mk_lbb_y_(q, a);
        q->SY[a * m + z] = mk_lbb_dot_(sa, y, n), q->SY[z * m + a] = mk_lbb_dot_(s, ya, n);
        q->SS[a * m + z] = q->SS[z * m + a] = mk_lbb_dot_(sa, s, n);
    }
    double ym = 0; /* y.y / s.y with y scaled by a power of two (exact), as in mk_lbfgs */
    for (int i = 0; i < n; i++) ym = fmax(ym, fabs(y[i]));
    const int e = ilogb(ym);
    double sy = 0, yy = 0;
    for (int i = 0; i < n; i++) {
        const double yi = ldexp(y[i], -e);
        sy += s[i] * yi, yy += yi * yi;
    }
    q->theta = ldexp(yy / sy, e);
    if (!(q->theta > 0) || !isfinite(q->theta) || mk_lbb_factor_(q)) { q->k = 0, q->theta = 1; return -1; }
    return 0;
}

/* the breakpoint heap: indices ordered by t, then index */
static inline int mk_lbb_less_(const double *t, int a, int b) { return t[a] < t[b] || (t[a] == t[b] && a < b); }
static inline void mk_lbb_down_(int *hp, int nh, int r, const double *t)
{
    for (;;) {
        int c = 2 * r + 1;
        if (c >= nh) return;
        if (c + 1 < nh && mk_lbb_less_(t, hp[c + 1], hp[c])) c++;
        if (!mk_lbb_less_(t, hp[c], hp[r])) return;
        const int s = hp[c];
        hp[c] = hp[r], hp[r] = s, r = c;
    }
}

/* the generalized Cauchy point xc; act[i] 1 for a variable at a bound there (held or reached on the path), c = W'(xc - x).
   wk: 8k doubles; hp, t: n */
static inline void mk_lbb_cauchy_(const mk_lbb_mem_ *q, int n, const double *x, const double *g, const double *l, const double *h, double *xc, double *d,
                                  int *act, double *c, double *t, int *hp, double *wk)
{
    const int k = q->k, k2 = 2 * k;
    double *p = wk, *wb = p + k2, *mw = wb + k2, *mp = mw + k2, f1 = 0, dd = 0, gm = 0;
    int nh = 0, nmove = 0;
    for (int i = 0; i < n; i++) /* the largest gradient of a variable that moves (one held at a bound does not) */
#if defined(MK_MUTATE) && MK_MUTATE == 612
        gm = fmax(gm, fabs(g[i])); /* planted fault: a held variable's gradient sets the scale */
#else
        if (!((g[i] < 0 && x[i] == h[i]) || (g[i] > 0 && x[i] == l[i]))) gm = fmax(gm, fabs(g[i]));
#endif
    const int e = gm > 0 && isfinite(gm) ? ilogb(gm) : 0; /* the path's direction -g scaled by 2^-e (exact): f1 and f2 cannot overflow */
    for (int i = 0; i < n; i++) {
        const double di = -ldexp(g[i], -e);
        double ti = INFINITY;
        if (g[i] < 0 && h[i] < (double)INFINITY) ti = (h[i] - x[i]) / di;
        else if (g[i] > 0 && l[i] > -(double)INFINITY) ti = (l[i] - x[i]) / di;
        t[i] = ti, xc[i] = x[i];
        if (ti == 0) d[i] = 0, act[i] = 1;
        else {
            d[i] = di, act[i] = 0, f1 += g[i] * di, dd += di * di, nmove += di != 0;
            if (ti < (double)INFINITY) hp[nh++] = i;
        }
    }
    for (int j = 0; j < k; j++) {
        const double *yj = mk_lbb_y_(q, j), *sj = mk_lbb_s_(q, j);
        double a = 0, b = 0;
        for (int i = 0; i < n; i++) a += yj[i] * d[i], b += sj[i] * d[i];
        p[j] = a, p[k + j] = q->theta * b;
    }
    for (int j = 0; j < k2; j++) c[j] = 0;
    mk_lbb_msolve_(q, p, mp);
    double f2 = q->theta * dd - mk_lbb_dot_(p, mp, k2);
    if (!(f2 > 0)) f2 = q->theta * dd; /* d'Bd lost to rounding: theta d'd */
    const double f2o = f2;
    double dtm = f1 < 0 ? -f1 / f2 : 0, told = 0;
    for (int r = nh / 2 - 1; r >= 0; r--) mk_lbb_down_(hp, nh, r, t);
    while (nh > 0) {
        const int b = hp[0];
        const double dt = t[b] - told;
#if defined(MK_MUTATE) && MK_MUTATE == 611
        if (!(f1 < 0 && dtm >= dt)) break; /* planted fault: a tie's zero-length segment decides */
#else
        if (dt > 0 && !(f1 < 0 && dtm >= dt)) break; /* the minimum is in this segment, or the model rises from here; at a tie (dt
                                                         0) every variable reaching its bound there leaves first */
#endif
        hp[0] = hp[--nh];
        mk_lbb_down_(hp, nh, 0, t);
        /* variable b reaches its bound: the slope and curvature of the next segment (d_b leaves the direction) */
        const double xb = d[b] > 0 ? h[b] : l[b], zb = xb - x[b], db = d[b];
        xc[b] = xb;
        for (int j = 0; j < k2; j++) c[j] += dt * p[j];
        mk_lbb_wrow_(q, b, wb);
        mk_lbb_msolve_(q, wb, mw);
#if defined(MK_MUTATE) && MK_MUTATE == 596
        f1 += dt * f2 - g[b] * db - q->theta * db * zb - db * mk_lbb_dot_(mw, c, k2); /* planted fault: the sign of the memory's term */
#else
        f1 += dt * f2 - g[b] * db - q->theta * db * zb + db * mk_lbb_dot_(mw, c, k2);
#endif
        f2 += -q->theta * db * db + 2 * db * mk_lbb_dot_(mw, p, k2) - db * db * mk_lbb_dot_(mw, wb, k2);
        f2 = fmax(DBL_EPSILON * f2o, f2);
        for (int j = 0; j < k2; j++) p[j] -= db * wb[j];
        d[b] = 0, act[b] = 1, told = t[b], nmove -= db != 0;
        dtm = -f1 / f2;
    }
    if (!(dtm > 0) || nmove == 0) dtm = 0; /* no slope left, or nothing left to move */
#if defined(MK_MUTATE) && MK_MUTATE == 597
    dtm = 0; /* planted fault: the path stopped at the last breakpoint passed */
#endif
    told += dtm;
    for (int i = 0; i < n; i++)
        if (!act[i] && d[i] != 0) xc[i] = mk_box_clamp_(x[i] + told * d[i], l[i], h[i]);
    for (int j = 0; j < k2; j++) c[j] += dtm * p[j];
}

/* the model g'v + v'Bv / 2 at z, v = z - x (Bv = theta v - W M W'v); t1, t2: 2k */
static inline double mk_lbb_model_(const mk_lbb_mem_ *q, int n, const double *x, const double *g, const double *z, double *t1, double *t2)
{
    const int k = q->k;
    double m = 0, vv = 0;
    for (int j = 0; j < 2 * k; j++) t1[j] = 0;
    for (int i = 0; i < n; i++) {
        const double v = z[i] - x[i];
        if (v == 0) continue;
        m += g[i] * v, vv += v * v;
        for (int j = 0; j < k; j++) t1[j] += mk_lbb_y_(q, j)[i] * v, t1[k + j] += q->theta * mk_lbb_s_(q, j)[i] * v;
    }
    mk_lbb_msolve_(q, t1, t2);
    return m + 0.5 * (q->theta * vv - mk_lbb_dot_(t1, t2, 2 * k));
}
/* the free variables' model minimum from xc, xb: projected (Morales and Nocedal 2011), or cut back along it when the
   projection is not downhill from x or the model there is higher than at xc. r, du: n; wk: 2k (4 + 5k) doubles */
static inline void mk_lbb_subspace_(const mk_lbb_mem_ *q, int n, const double *x, const double *g, const double *l, const double *h, const double *xc,
                                    const int *act, const double *c, double *xb, double *r, double *du, double *wk)
{
    const int k = q->k, k2 = 2 * k;
    const double th = q->theta;
    double *mc = wk, *v = mc + k2, *w = v + k2, *u = w + k2, *Np = u + k2, *Q = Np + k * k, *Sc = Q + k * k, *X = Sc + k * k, *cc = X + k * k;
    mk_lbb_msolve_(q, c, mc);
    double rm = 0;
    for (int i = 0; i < n; i++) {
        xb[i] = xc[i];
        if (act[i]) continue;
        double wm = 0;
        for (int j = 0; j < k; j++) wm += mk_lbb_y_(q, j)[i] * mc[j] + th * mk_lbb_s_(q, j)[i] * mc[k + j];
        r[i] = g[i] + th * (xc[i] - x[i]) - wm, rm = fmax(rm, fabs(r[i]));
    }
    /* du is linear in r: r scaled by 2^-e (exact) and du by 2^e after, so W'r cannot overflow */
    const int e = rm > 0 && isfinite(rm) ? ilogb(rm) : 0;
    for (int j = 0; j < k2; j++) v[j] = 0;
    for (int i = 0; i < n; i++) {
        if (act[i]) continue;
        r[i] = ldexp(r[i], -e);
        for (int j = 0; j < k; j++) v[j] += mk_lbb_y_(q, j)[i] * r[i], v[k + j] += th * mk_lbb_s_(q, j)[i] * r[i];
    }
    int ok = k > 0;
    if (ok) {
        /* N = [P Q'; Q R] = M^-1 - W_F'W_F / theta: P = -(D + Y_F'Y_F / theta), Q = L - S_F'Y_F, R = theta S_A'S_A */
        for (int a = 0; a < k; a++)
            for (int b = 0; b < k; b++) {
                const double *sa = mk_lbb_s_(q, a), *ya = mk_lbb_y_(q, a), *sb = mk_lbb_s_(q, b), *yb = mk_lbb_y_(q, b);
                double yy = 0, sy = 0, ss = 0;
                for (int i = 0; i < n; i++)
                    if (act[i]) ss += sa[i] * sb[i];
                    else yy += ya[i] * (yb[i] / th), sy += sa[i] * yb[i];
                Np[a * k + b] = yy + (a == b ? q->SY[a * q->m + a] : 0);
                Q[a * k + b] = (a > b ? q->SY[a * q->m + b] : 0) - sy;
                Sc[a * k + b] = th * ss;
            }
        memcpy(X, Np, sizeof *X * (size_t)(k * k));
        ok = !mk_chol(X, k);
        if (ok) { /* Sc = R + Q Np^-1 Q' */
            memcpy(Np, X, sizeof *X * (size_t)(k * k));
            for (int b = 0; b < k; b++) {
                for (int a = 0; a < k; a++) cc[a] = Q[b * k + a];
                mk_chol_solve(Np, k, cc);
                for (int a = 0; a < k; a++) X[a * k + b] = cc[a];
            }
            for (int a = 0; a < k; a++)
                for (int b = 0; b < k; b++) {
                    double s = 0;
                    for (int j = 0; j < k; j++) s += Q[a * k + j] * X[j * k + b];
                    Sc[a * k + b] += s;
                }
            for (int a = 0; a < k; a++)
                for (int b = 0; b < a; b++) Sc[a * k + b] = Sc[b * k + a] = 0.5 * (Sc[a * k + b] + Sc[b * k + a]);
            ok = !mk_chol(Sc, k);
        }
        if (ok) { /* N w = v: b = Sc^-1 (v2 + Q Np^-1 v1), a = -Np^-1 (v1 - Q' b) */
            for (int a = 0; a < k; a++) u[a] = v[a];
            mk_chol_solve(Np, k, u);
            for (int a = 0; a < k; a++) {
                double s = v[k + a];
                for (int j = 0; j < k; j++) s += Q[a * k + j] * u[j];
                w[k + a] = s;
            }
            mk_chol_solve(Sc, k, w + k);
            for (int a = 0; a < k; a++) {
                double s = v[a];
                for (int j = 0; j < k; j++) s -= Q[j * k + a] * w[k + j];
                w[a] = s;
            }
            mk_chol_solve(Np, k, w);
            for (int a = 0; a < k; a++) w[a] = -w[a];
            for (int j = 0; j < k2; j++) ok &= isfinite(w[j]);
        }
    }
    double gd = 0;
    for (int i = 0; i < n; i++) {
        if (act[i]) { du[i] = 0, gd += g[i] * (xb[i] - x[i]); continue; }
        double wm = 0;
        if (ok)
            for (int j = 0; j < k; j++) wm += mk_lbb_y_(q, j)[i] * w[j] + th * mk_lbb_s_(q, j)[i] * w[k + j];
#if defined(MK_MUTATE) && MK_MUTATE == 598
        du[i] = ldexp(-r[i] / th + wm / th / th, e); /* planted fault: the memory's correction with the wrong sign */
#else
        du[i] = ldexp(-r[i] / th - wm / th / th, e);
#endif
        xb[i] = mk_box_clamp_(xc[i] + du[i], l[i], h[i]);
        gd += g[i] * (xb[i] - x[i]);
    }
    /* a projection can undo the Cauchy point's progress (g.(xb - x) down to rounding, the model above its value at xc): then
       cut back too. Along du from xc the model falls all the way to the step 1. */
#if defined(MK_MUTATE) && MK_MUTATE == 599
    const int up = 0; /* planted fault: the model test left out (the descent test alone) */
#else
    const int up = mk_lbb_model_(q, n, x, g, xb, mc, v) > mk_lbb_model_(q, n, x, g, xc, mc, v);
#endif
    if (!(gd < 0) || up) { /* cut back: the longest step along du from xc that stays in the box, at most 1 */
        double al = 1;
        for (int i = 0; i < n; i++) {
            if (act[i] || du[i] == 0) continue;
            const double lim = du[i] > 0 ? (h[i] - xc[i]) / du[i] : (l[i] - xc[i]) / du[i];
            if (lim < al) al = lim > 0 ? lim : 0;
        }
        for (int i = 0; i < n; i++)
            if (!act[i]) xb[i] = mk_box_clamp_(xc[i] + al * du[i], l[i], h[i]);
    }
}

/* phi(a) = f(P(x + a d)) and its slope along d, into xn and gn */
static inline double mk_lbb_eval_(mk_fgfn fg, void *ctx, int n, const double *x, const double *d, double a, const double *l, const double *h, double *xn,
                                  double *gn, double *slope, long *ev)
{
#if defined(MK_MUTATE) && MK_MUTATE == 600
    for (int i = 0; i < n; i++) xn[i] = x[i] + a * d[i], (void)l, (void)h; /* planted fault: the search's points not kept in the box */
#elif defined(MK_MUTATE) && MK_MUTATE == 614
    for (int i = 0; i < n; i++) xn[i] = mk_box_clamp_(x[i] + a * d[i], l[i], h[i]); /* planted fault: 0 inf, a NaN, at an overflowed step */
#else
    for (int i = 0; i < n; i++) /* a held coordinate (d_i 0) stays put even at a step that overflowed (0 inf is NaN) */
        xn[i] = d[i] == 0 ? x[i] : mk_box_clamp_(x[i] + a * d[i], l[i], h[i]);
#endif
    const double f = fg(xn, gn, ctx);
    (*ev)++;
    *slope = mk_lbb_dot_(gn, d, n);
#if defined(MK_MUTATE) && MK_MUTATE == 1139
    return f; /* planted fault: a nonfinite slope can accept a step at the bound */
#else
    return isfinite(*slope) ? f : (double)NAN;
#endif
}
/* mk_opt.h's strong-Wolfe search (c1 1e-4, c2 0.9; Nocedal and Wright 2006, Algorithms 3.5 and 3.6), its steps at most
   amax: a step that reaches amax still going down with sufficient decrease is taken. 0 for either condition, 1 for a
   sufficient-decrease-only step (xn, gn, *fn hold it), -1 for no step. */
static inline int mk_lbb_search_(mk_fgfn fg, void *ctx, int n, const double *x, double f0, double s0, const double *d, double a1, double amax,
                                 const double *l, const double *h, double *xn, double *gn, double *fn, long *ev)
{
    const double c1 = 1e-4, c2 = 0.9;
    double ap = 0, fp = f0, sp = s0, a = a1 < amax ? a1 : amax, lo = 0, flo = 0, slo = 0, hi = 0, fhi = 0, shi = 0;
    int zoom = 0;
    for (int i = 0; i < 40 && !zoom; i++) {
        double s, f = mk_lbb_eval_(fg, ctx, n, x, d, a, l, h, xn, gn, &s, ev);
        if (!isfinite(f) || f > f0 + c1 * a * s0 || (i > 0 && f >= fp)) { lo = ap, flo = fp, slo = sp, hi = a, fhi = f, shi = s, zoom = 1; break; }
        if (fabs(s) <= -c2 * s0) { *fn = f; return 0; }
        if (s >= 0) { lo = a, flo = f, slo = s, hi = ap, fhi = fp, shi = sp, zoom = 1; break; }
#if !(defined(MK_MUTATE) && MK_MUTATE == 601) /* planted fault 601: no stop at the box's edge */
        if (a >= amax) { *fn = f; return 0; }
#endif
        ap = a, fp = f, sp = s, a = 2 * a < amax ? 2 * a : amax;
    }
    if (!zoom) return -1;
    for (int i = 0; i < 60; i++) {
        double lft = fmin(lo, hi), rgt = fmax(lo, hi), w = rgt - lft, at;
        if (w <= 1e-16 * fmax(1, rgt)) break;
        double d1 = slo + shi - 3 * (flo - fhi) / (lo - hi), qq = d1 * d1 - slo * shi;
        at = 0.5 * (lo + hi);
        if (isfinite(fhi) && qq >= 0) {
            double d2 = (hi > lo ? 1 : -1) * sqrt(qq), cu = hi - (hi - lo) * (shi + d2 - d1) / (shi - slo + 2 * d2);
            if (isfinite(cu) && cu > lft + 0.1 * w && cu < rgt - 0.1 * w) at = cu;
        }
        double s, f = mk_lbb_eval_(fg, ctx, n, x, d, at, l, h, xn, gn, &s, ev);
        if (!isfinite(f) || f > f0 + c1 * at * s0 || f >= flo) hi = at, fhi = f, shi = s;
        else {
            if (fabs(s) <= -c2 * s0) { *fn = f; return 0; }
            if (s * (hi - lo) >= 0) hi = lo, fhi = flo, shi = slo;
            lo = at, flo = f, slo = s;
        }
    }
    if (lo > 0 && flo < f0) {
        double s;
        *fn = mk_lbb_eval_(fg, ctx, n, x, d, lo, l, h, xn, gn, &s, ev);
#if defined(MK_MUTATE) && MK_MUTATE == 1140
        return 0; /* planted fault: report the sufficient-decrease fallback as a Wolfe step */
#else
        return 1;
#endif
    }
    return -1;
}

/* max_i |P(x - g)_i - x_i|, a NaN kept */
static inline double mk_lbb_pg_(int n, const double *x, const double *g, const double *l, const double *h)
{
    double pg = 0;
    for (int i = 0; i < n; i++) {
#if defined(MK_MUTATE) && MK_MUTATE == 602
        const double v = fabs(g[i]); /* planted fault: the plain gradient, so a bound's push never reads as converged */
        (void)l, (void)h, (void)x;
#else
        /* P(x - g) - x without forming x - g (which rounds to x for |g| under half an ulp of x) */
        const double v = isnan(g[i]) ? g[i] : fabs(g[i] < 0 ? fmax(x[i] - h[i], g[i]) : fmin(x[i] - l[i], g[i]));
#endif
        pg = v > pg || isnan(v) ? v : pg;
    }
    return pg;
}

/* the empty memory's curvature in the units of g and x: 2^(e(g) - e(x)), of the largest gradient of a variable that moves
   and the largest |x| of those (at least 1) */
static inline double mk_lbb_theta0_(int n, const double *x, const double *g, const double *l, const double *h)
{
    double gm = 0, xm = 1;
    for (int i = 0; i < n; i++)
        if (!((g[i] < 0 && x[i] == h[i]) || (g[i] > 0 && x[i] == l[i]))) gm = fmax(gm, fabs(g[i])), xm = fmax(xm, fabs(x[i]));
#if defined(MK_MUTATE) && MK_MUTATE == 746
    return 1; /* planted fault: theta 1 in x's units */
#else
    return gm > 0 && isfinite(gm) && isfinite(xm) ? ldexp(1, ilogb(gm) - ilogb(xm)) : 1;
#endif
}

/* the iterations, on n variables none of them fixed; x inside [l, h] */
static inline double mk_lbb_run_(mk_fgfn fg, void *ctx, int n, double *x, const double *l, const double *h, int m, int iters, double gtol, double ftol,
                                 double *w, int *iw, mk_lbfgs_opts *o)
{
    mk_lbb_mem_ q = {n, m, 0, 0, w, w + (size_t)m * n, NULL, NULL, NULL, 1};
    double *g = q.Y + (size_t)m * n, *d = g + n, *xc = d + n, *xn = xc + n, *gn = xn + n, *t = gn + n, *r = t + n;
    q.SY = r + n, q.SS = q.SY + (size_t)m * m, q.K = q.SS + (size_t)m * m;
    double *c = q.K + (size_t)m * m, *wk = c + 2 * (size_t)m, *s = d, *y = t;
    int *act = iw, *hp = iw + n;
    long ev = 1;
    double f = fg(x, g, ctx);
    int status = 2, it = 0, bad = !isfinite(f), rescaled = 0;
    for (int i = 0; i < n; i++) bad |= !isfinite(g[i]);
    if (bad) iters = 0, status = -1; /* f or g not finite at the start: no search */
    for (; it < iters; it++) {
        if (mk_lbb_pg_(n, x, g, l, h) <= gtol) { status = 0; break; }
        mk_lbb_cauchy_(&q, n, x, g, l, h, xc, d, act, c, t, hp, wk);
        mk_lbb_subspace_(&q, n, x, g, l, h, xc, act, c, xn, r, gn, wk);
        /* d = xn - x scaled by 2^-e (exact; the steps by 2^e), so neither g.d nor |d| overflows */
        double s0 = 0, amax = INFINITY, dm = 0, dn = 0;
        for (int i = 0; i < n; i++) d[i] = xn[i] - x[i], dm = fmax(dm, fabs(d[i]));
        const int e = dm > 0 && isfinite(dm) ? ilogb(dm) : 0;
        const double sc = ldexp(1, e);
        for (int i = 0; i < n; i++) d[i] = ldexp(d[i], -e), s0 += g[i] * d[i], dn += d[i] * d[i];
        if (!(s0 < 0)) {
            if (q.k) { q.k = 0, q.theta = 1; continue; } /* drop the memory: the projected gradient's path next */
            /* the step P(x - g / theta) - x rounded to nothing (|g| under half an ulp of x, theta 1): the model rescaled once */
            const double t0 = mk_lbb_theta0_(n, x, g, l, h);
            if (!rescaled && dm == 0 && t0 != q.theta) { q.theta = t0, rescaled = 1; continue; }
            status = 1;
            break;
        }
        for (int i = 0; i < n; i++) {
            const double lim = d[i] > 0 ? (h[i] - x[i]) / d[i] : d[i] < 0 ? (l[i] - x[i]) / d[i] : (double)INFINITY;
            if (lim < amax) amax = lim;
        }
        if (amax < sc) amax = sc; /* xn is in the box: rounding only */
        const double a1 = q.k ? sc : fmin(sc, 1 / sqrt(dn)); /* from an empty memory, a step of length min(|d|, 1) */
        double fnew;
        int search = mk_lbb_search_(fg, ctx, n, x, f, s0, d, a1, amax, l, h, xn, gn, &fnew, &ev);
#if defined(MK_MUTATE) && MK_MUTATE == 1141
        if (search == 1) search = -1; /* planted fault: discard the sufficient-decrease fallback */
#endif
        if (search < 0) {
            if (q.k) { q.k = 0, q.theta = 1; continue; }
            /* the projected gradient's step with theta 1 far out of scale (|g| past 2^30 |x|): the model rescaled once */
            const double t0 = mk_lbb_theta0_(n, x, g, l, h);
            if (!rescaled && t0 > 0x1p30 * q.theta) { q.theta = t0, rescaled = 1; continue; }
            status = 1; /* no lower f along the projected gradient's direction either: f at its rounding */
            break;
        }
        double sm = 0, ym = 0;
        for (int i = 0; i < n; i++) {
            s[i] = xn[i] - x[i], y[i] = gn[i] - g[i];
#if !(defined(MK_MUTATE) && MK_MUTATE == 603) /* planted fault 603: a variable held at a bound keeps its y_i */
            if (s[i] == 0 && (xn[i] == l[i] || xn[i] == h[i])) y[i] = 0;
#endif
            sm = fmax(sm, fabs(s[i])), ym = fmax(ym, fabs(y[i]));
        }
        /* mk_lbfgs's guard, s and y scaled by powers of two (exact) */
        const int es = sm > 0 ? ilogb(sm) : 0, ey = ym > 0 ? ilogb(ym) : 0;
        double sy = 0, ss = 0, yy = 0, sn = 0;
        for (int i = 0; i < n; i++) {
            const double a = ldexp(s[i], -es), b = ldexp(y[i], -ey);
            sy += s[i] * y[i], sn += a * b, ss += a * a, yy += b * b;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 604
        if (sy != 0 || sn + ss + yy == 0) mk_lbb_push_(&q, s, y); /* planted fault: a pair of negative curvature kept */
#else
        if (sn > 1e-12 * sqrt(ss * yy) && sy >= 0x1p-1022) mk_lbb_push_(&q, s, y);
#endif
        const double drop = f - fnew;
        rescaled = 0;
        memcpy(x, xn, sizeof *x * (size_t)n), memcpy(g, gn, sizeof *g * (size_t)n);
        f = fnew;
        if (drop <= ftol * fmax(fabs(f), 1)) {
            status = mk_lbb_pg_(n, x, g, l, h) <= gtol ? 0 : 1;
            it++;
            break;
        }
    }
    if (o) o->iters_used = it, o->status = status, o->evals = ev;
    return f;
}

static inline double mk_lbfgsb(mk_fgfn fg, void *ctx, int n, double *x, const double *lo, const double *hi, mk_lbfgs_opts *o)
{
    const int m = o && o->m > 0 ? o->m : 8, iters = o && o->iters > 0 ? o->iters : 1000;
    const double gtol = o && o->gtol > 0 ? o->gtol : 1e-10, ftol = o && o->ftol > 0 ? o->ftol : 1e-16;
    double *bx = NULL, *w = NULL, f = NAN;
    int *ix = NULL, *iw = NULL, ok = n >= 1 && (size_t)n <= SIZE_MAX / (5 * sizeof(double)) && !mk_box_args_(n, x, lo, hi);
    if (ok) bx = malloc(sizeof(double) * 5 * (size_t)n), ix = malloc(sizeof(int) * (size_t)n), ok = bx && ix;
    if (ok) {
        double *full = bx, *gfull = full + n, *l = gfull + n, *h = l + n, *xp = h + n;
        const int nf = mk_box_setup_(n, x, lo, hi, full, ix, l, h, NULL, NULL, NULL);
        int fin = 0; /* a finite bound on a free variable: L-BFGS-B; none: mk_lbfgs itself, the same bytes */
        for (int k = 0; k < nf; k++) fin |= isfinite(l[k]) || isfinite(h[k]);
#if defined(MK_MUTATE) && MK_MUTATE == 605
        fin = 1; /* planted fault: no bounds still run as L-BFGS-B */
#endif
        /* L-BFGS-B's work: S, Y and seven vectors a variable; S'Y, S'S, K, the subspace's matrices, c. m at most 46340, as
           mk_chol's k x k */
        const double need = ((2.0 * m + 7) * nf + 13.0 * m * m + 10.0 * m) * sizeof(double) + 2.0 * nf * sizeof(int);
        if (nf && fin && (m > 46340 || need > (double)SIZE_MAX)) ok = 0;
        else if (nf && fin) {
            w = malloc(sizeof(double) * ((2 * (size_t)m + 7) * (size_t)nf + 13 * (size_t)m * m + 10 * (size_t)m));
            iw = malloc(sizeof(int) * 2 * (size_t)nf);
            ok = w && iw;
        }
        mk_box_ctx_ b = {NULL, fg, ctx, nf, ix, full, gfull, l, h, NULL, NULL};
        if (!ok) {
        } else if (nf == 0) {
            f = fg(full, gfull, ctx);
            memcpy(x, full, sizeof *x * (size_t)n);
            if (o) o->iters_used = 0, o->status = isfinite(f) ? 0 : -1, o->evals = 1;
        } else if (nf == n) {
            memcpy(x, full, sizeof *x * (size_t)n);
            f = fin ? mk_lbb_run_(fg, ctx, n, x, l, h, m, iters, gtol, ftol, w, iw, o) : mk_lbfgs(fg, ctx, n, x, o);
        } else {
            for (int k = 0; k < nf; k++) xp[k] = full[ix[k]];
            f = fin ? mk_lbb_run_(mk_box_fg_, &b, nf, xp, l, h, m, iters, gtol, ftol, w, iw, o) : mk_lbfgs(mk_box_fg_, &b, nf, xp, o);
            for (int k = 0; k < nf; k++) full[ix[k]] = xp[k];
            memcpy(x, full, sizeof *x * (size_t)n);
        }
    }
    if (!ok && o) o->status = -1, o->iters_used = 0, o->evals = 0;
    free(bx), free(ix), free(w), free(iw);
    return f;
}
#endif
