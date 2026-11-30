/* mathkit: one-dimensional roots and minima without derivatives (Brent 1973, chapters 4 and 5).
   mk_root_brent   a zero of f in [a, b], where f(a) and f(b) differ in sign: inverse quadratic or secant steps, a
                   bisection whenever they would not shrink the bracket fast enough, so it never takes more calls than
                   about the square of bisection's and usually takes far fewer (Brent's zero; Dekker 1969 before it).
   mk_min_brent    a minimum of f in [a, b]: parabolic steps through the three best points, golden-section steps where
                   a parabola is not trusted (Brent's localmin). Finds a low place, not necessarily the lowest: f should
                   have one minimum in [a, b] (mk_opt.h's mk_golden assumes the same).
   mk_root_expand  a bracket for mk_root_brent: keeps a, moves b away from it, doubling b - a, until f changes sign.
   mk_root_scan    the first adjacent finite sign change on a fixed linear or logarithmic grid; see its contract below.

   Tolerances (mk_root_opts; NULL for the defaults of mk_root_defaults):
     xtol   absolute, the caller's units; default 0
     rtol   relative; default 0, the method's own: 2 eps = 2^-51 for a zero, sqrt(eps) = 2^-26 for a minimum (Brent's:
            a minimum's place is known only to about sqrt(eps) relative, since f is flat there to rounding)
     maxit  calls of f after the first ones; MADE UP 200 (Brent's zero on smooth functions takes under 20)
   A zero: tol = rtol |x| + xtol / 2, at least half the gap from x to the next double toward the bracket's other end;
   no step is shorter than tol or that gap. The call returns 0 when the bracket [lo, hi] that holds the sign change is
   no wider than 2 tol, or f(x) is exactly 0; x is the end of the bracket where |f| is the smaller. So |x - root| <=
   2 tol for an f whose sign is computed right (a zero of a rounded f is only as good as f near it), and an rtol under
   eps / 2 with xtol 0 closes the bracket to two adjacent doubles, as bisection to the end does.
   A minimum: tol = rtol |x| + xtol / 3, at least the smallest subnormal; 0 when x is within 2 tol of every point of the
   interval [lo, hi] left; no step is shorter than tol, nor lands nearer than 2 tol to an end.

   mk_root_out: x and f(x), the last bracket or interval lo <= hi, iters (steps, one call of f each) and evals (calls of
   f in all: iters + 2 for a zero, iters + 1 for a minimum, the doublings + 2 for mk_root_expand).
   The iterative calls return 0; 1 when maxit steps ran out (out holds the best point so far and its bracket); -1 for a refusal: a or b not
   finite, a tolerance negative or NaN, maxit under 1, f(a) and f(b) of one sign and neither 0 (mk_root_brent), a == b
   (mk_min_brent), a value of f that is NaN (out holds the bracket reached), or b - a past the largest double
   (mk_min_brent, mk_root_expand; mk_root_brent takes any finite bracket). out may be NULL only when the answer is not
   wanted.
   No state; f is called from the calling thread. Header only, C23. */
#ifndef MK_ROOT_H
#define MK_ROOT_H
#include <float.h>
#include <math.h>

typedef double (*mk_fn1)(double x, void *ctx); /* the same type as mk_opt.h's */

typedef struct {
    double xtol; /* absolute tolerance, default 0 */
    double rtol; /* relative tolerance; 0: the method's own (2^-51 for a zero, 2^-26 for a minimum) */
    int maxit;   /* MADE UP 200: steps, one call of f each */
} mk_root_opts;

typedef struct {
    double x, fx;  /* the answer and f there */
    double lo, hi; /* the last bracket (a zero: f changes sign in it) or interval (a minimum) */
    int iters;     /* steps */
    long evals;    /* calls of f */
} mk_root_out;

static inline void mk_root_defaults(mk_root_opts *o) { o->xtol = 0, o->rtol = 0, o->maxit = 200; }

/* the options checked; 0, or -1 */
static inline int mk_root_args_(const mk_root_opts *o, mk_root_opts *u, double rtol0)
{
    if (o) *u = *o;
    else mk_root_defaults(u);
    if (!(u->xtol >= 0) || !(u->rtol >= 0) || !isfinite(u->xtol) || !isfinite(u->rtol) || u->maxit < 1) return -1;
    if (u->rtol == 0) u->rtol = rtol0;
    return 0;
}

static inline void mk_root_put_(mk_root_out *out, double x, double fx, double lo, double hi, int iters, long evals)
{
    if (!out) return;
    out->x = x, out->fx = fx, out->lo = lo < hi ? lo : hi, out->hi = lo < hi ? hi : lo, out->iters = iters, out->evals = evals;
}

/* Brent's zero from a bracket whose values are known: fa = f(a), fb = f(b), of opposite signs or one of them 0 */
static inline int mk_root_brent_(mk_fn1 f, void *ctx, double a, double fa, double b, double fb, const mk_root_opts *u, mk_root_out *out, long evals0)
{
    double c = a, fc = fa, d = b - a, e = d;
    int it = 0;
    for (;;) {
        if ((fb > 0) == (fc > 0) && fb != 0 && fc != 0) c = a, fc = fa, d = e = b - a; /* the bracket is [b, a] again */
        if (fabs(fc) < fabs(fb)) a = b, b = c, c = a, fa = fb, fb = fc, fc = fa;        /* b the best point */
        double tol = u->rtol * fabs(b) + 0.5 * u->xtol;
        const double ulp = fabs(nextafter(b, c) - b); /* the gap to the next double toward c */
#if !(defined(MK_MUTATE) && MK_MUTATE == 552) /* planted fault: no floor, so a step can leave b where it is */
        if (tol < 0.5 * ulp) tol = 0.5 * ulp;
#endif
        const double m = isfinite(c - b) ? 0.5 * (c - b) : 0.5 * c - 0.5 * b; /* b - a past the largest double: halves first */
        if (fabs(m) <= tol || fb == 0) { mk_root_put_(out, b, fb, b, c, it, evals0 + it); return 0; }
        if (it >= u->maxit) { mk_root_put_(out, b, fb, b, c, it, evals0 + it); return 1; }
#if defined(MK_MUTATE) && MK_MUTATE == 550
        if (fa != fb) { /* planted fault: interpolation always, no bisection forced */
#else
        if (fabs(e) >= tol && fabs(fa) > fabs(fb)) { /* an interpolation step, if it shrinks fast enough */
#endif
            double p, q, s = fb / fa;
            if (a == c) p = 2 * m * s, q = 1 - s; /* secant */
            else {                                 /* inverse quadratic through a, b, c */
                const double r = fb / fc;
                q = fa / fc;
                p = s * (2 * m * q * (q - r) - (b - a) * (r - 1));
                q = (q - 1) * (r - 1) * (s - 1);
            }
            if (p > 0) q = -q;
            else p = -p;
            s = e, e = d;
#if defined(MK_MUTATE) && MK_MUTATE == 550
            d = q != 0 ? p / q : m;
#else
            if (2 * p < 3 * m * q - fabs(tol * q) && p < fabs(0.5 * s * q)) d = p / q;
            else d = m, e = m; /* bisection */
#endif
        } else d = m, e = m; /* bisection */
        a = b, fa = fb;
        b += fabs(d) > tol ? d : copysign(tol > ulp ? tol : ulp, m); /* at least one double toward c */
        fb = f(b, ctx), it++;
        if (isnan(fb)) { mk_root_put_(out, b, fb, a, c, it, evals0 + it); return -1; }
    }
}

/* a zero of f in [a, b] (either order), where f(a) and f(b) differ in sign or one is 0; see the top of the file */
static inline int mk_root_brent(mk_fn1 f, void *ctx, double a, double b, const mk_root_opts *o, mk_root_out *out)
{
    mk_root_opts u;
    if (mk_root_args_(o, &u, 2 * DBL_EPSILON) || !isfinite(a) || !isfinite(b)) return -1;
    const double fa = f(a, ctx), fb = f(b, ctx);
    if (isnan(fa) || isnan(fb)) { mk_root_put_(out, isnan(fa) ? a : b, isnan(fa) ? fa : fb, a, b, 0, 2); return -1; }
    if (fa == 0) { mk_root_put_(out, a, fa, a, a, 0, 2); return 0; }
    if (fb == 0) { mk_root_put_(out, b, fb, b, b, 0, 2); return 0; }
#if !(defined(MK_MUTATE) && MK_MUTATE == 551) /* planted fault: a bracket without a sign change taken */
    if ((fa > 0) == (fb > 0)) { mk_root_put_(out, fabs(fa) < fabs(fb) ? a : b, fabs(fa) < fabs(fb) ? fa : fb, a, b, 0, 2); return -1; }
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 553
    return mk_root_brent_(f, ctx, a, fa, b, fb, &u, out, 0); /* planted fault: the two first calls not counted */
#endif
    return mk_root_brent_(f, ctx, a, fa, b, fb, &u, out, 2);
}

/* a bracket from [a, b]: a kept, b moved to a + 2 (b - a) until f(b) differs in sign from f(a) (or is 0); on 0, out->lo
   and out->hi are the last two places of b (or a and the first b where f changed sign at once), out->x the one with the
   smaller |f|; at most maxit doublings */
static inline int mk_root_expand(mk_fn1 f, void *ctx, double a, double b, const mk_root_opts *o, mk_root_out *out)
{
    mk_root_opts u;
    if (mk_root_args_(o, &u, 2 * DBL_EPSILON) || !isfinite(a) || !isfinite(b) || a == b) return -1;
    double fa = f(a, ctx), prev = a, fprev = fa, fb = f(b, ctx);
    long ev = 2;
    for (int it = 0;; it++) {
        if (isnan(fa) || isnan(fb)) { mk_root_put_(out, b, fb, prev, b, it, ev); return -1; }
        if (fa == 0 || fb == 0 || (fa > 0) != (fb > 0)) {
            if (fa == 0) prev = a, fprev = fa;
            const int nb = fabs(fb) <= fabs(fprev);
            mk_root_put_(out, nb ? b : prev, nb ? fb : fprev, prev, b, it, ev);
            return 0;
        }
        if (it >= u.maxit) { mk_root_put_(out, b, fb, prev, b, it, ev); return 1; }
#if defined(MK_MUTATE) && MK_MUTATE == 557
        const double nb = b + 2 * (b - a); /* planted fault: the width tripled, the last bracket left behind */
        prev = a, fprev = fa;
#else
        const double nb = a + 2 * (b - a);
        prev = b, fprev = fb;
#endif
        if (!isfinite(nb)) { mk_root_put_(out, b, fb, a, b, it, ev); return -1; }
        b = nb, fb = f(b, ctx), ev++;
    }
}

/* n samples including lo and hi, in nondecreasing order (rounding can repeat a point), exactly n calls of f even
   after a bracket is found. log_spacing is 0 (linear) or 1 (logarithmic, lo > 0). Returns 0 with the first adjacent
   pair whose values are both finite and have opposite signs or include a zero. Returns -1, leaving a and b alone,
   for no such pair or bad arguments: NULL f/a/b, aliased a/b, n < 2, non-finite ends, lo >= hi, or bad spacing.
   Non-finite samples break adjacency. Roots without a sampled sign change, and zeros next to no finite sample,
   are missed. No allocations or saved state; the callback runs on the calling thread. */
static inline int mk_root_scan(mk_fn1 f, void *ctx, double lo, double hi, long n, int log_spacing, double *a, double *b)
{
    if (!f || !a || !b || a == b || n < 2 || !isfinite(lo) || !isfinite(hi) || !(lo < hi) ||
        (log_spacing != 0 && log_spacing != 1) || (log_spacing && !(lo > 0))) {
#if defined(MK_MUTATE) && MK_MUTATE == 1100
        return 0; /* planted fault: bad arguments reported as a bracket */
#else
        return -1;
#endif
    }
    const double ratio = log_spacing ? hi / lo : 0;
    double prev = lo, fp = 0, first = 0, last = 0;
    int found = 0, have = 0;
    for (long i = 0; i < n; i++) {
        const double t = (double)i / (double)(n - 1);
        double x;
        if (!i) x = lo;
        else if (i == n - 1) x = hi;
#if defined(MK_MUTATE) && MK_MUTATE == 1101
        else if (log_spacing && 0) { /* planted fault: logarithmic spacing becomes linear */
#else
        else if (log_spacing) {
#endif
            x = isfinite(ratio) ? lo * pow(ratio, t) : exp(log(lo) + t * (log(hi) - log(lo)));
        } else {
#if defined(MK_MUTATE) && MK_MUTATE == 1107
            x = lo + t * (hi - lo); /* planted fault: no protection against a width past DBL_MAX */
#else
            x = isfinite(hi - lo) ? lo + t * (hi - lo) : (1 - t) * lo + t * hi;
#endif
        }
        if (x < prev) x = prev;
        if (x > hi) x = hi;
        const double fx = f(x, ctx);
#if defined(MK_MUTATE) && MK_MUTATE == 1102
        const int finite = !isnan(fx); /* planted fault: infinities can bound a bracket */
#else
        const int finite = isfinite(fx);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 1104
        if (have && finite && /* planted fault: later pairs replace the first */
#else
        if (!found && have && finite &&
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 1106
            fp != 0 && fx != 0 && ((fp > 0) != (fx > 0))) { /* planted fault: zeros are missed */
#else
            (fp == 0 || fx == 0 || (fp > 0) != (fx > 0))) {
#endif
            first = prev, last = x, found = 1;
#if defined(MK_MUTATE) && MK_MUTATE == 1105
            *a = first, *b = last;
            return 0; /* planted fault: later callbacks are skipped */
#endif
        }
#if defined(MK_MUTATE) && MK_MUTATE == 1103
        if (finite) prev = x, fp = fx, have = finite; /* planted fault: bridge a non-finite sample */
#else
        prev = x, fp = fx, have = finite;
#endif
    }
    if (!found) return -1;
    *a = first, *b = last;
    return 0;
}

/* a minimum of f in [a, b] (either order); see the top of the file */
static inline int mk_min_brent(mk_fn1 f, void *ctx, double a, double b, const mk_root_opts *o, mk_root_out *out)
{
    mk_root_opts u;
    if (mk_root_args_(o, &u, 0x1p-26) || !isfinite(a) || !isfinite(b) || a == b || !isfinite(b - a)) return -1;
    if (a > b) { const double t = a; a = b, b = t; }
#if defined(MK_MUTATE) && MK_MUTATE == 555
    const double g = 0.5; /* planted fault: halving for golden section */
#else
    const double g = 0.38196601125010515180; /* (3 - sqrt 5) / 2 */
#endif
    double x = a + g * (b - a), w = x, v = x, fx = f(x, ctx), fw = fx, fv = fx, d = 0, e = 0;
    if (isnan(fx)) { mk_root_put_(out, x, fx, a, b, 0, 1); return -1; }
    for (int it = 0;; it++) {
        const double xm = isfinite(a + b) ? 0.5 * (a + b) : 0.5 * a + 0.5 * b; /* ends past half the largest: halves first */
        double tol = u.rtol * fabs(x) + u.xtol / 3;
        if (tol < DBL_TRUE_MIN) tol = DBL_TRUE_MIN;
        const double tol2 = 2 * tol;
#if defined(MK_MUTATE) && MK_MUTATE == 556
        if (fabs(x - xm) <= tol2) { /* planted fault: stops while the interval is still wide */
#else
        if (fabs(x - xm) <= tol2 - 0.5 * (b - a)) {
#endif
            mk_root_put_(out, x, fx, a, b, it, it + 1);
            return 0;
        }
        if (it >= u.maxit) { mk_root_put_(out, x, fx, a, b, it, it + 1); return 1; }
        int golden = 1;
        if (fabs(e) > tol) { /* a parabola through x, w, v */
            double r = (x - w) * (fx - fv), q = (x - v) * (fx - fw), p = (x - v) * q - (x - w) * r;
            q = 2 * (q - r);
            if (q > 0) p = -p;
            q = fabs(q);
            r = e, e = d;
#if defined(MK_MUTATE) && MK_MUTATE == 554
            if (q != 0) { /* planted fault: any parabola taken, inside the interval or not */
#else
            if (fabs(p) < fabs(0.5 * q * r) && p > q * (a - x) && p < q * (b - x)) {
#endif
                d = p / q, golden = 0;
                const double t = x + d;
                if (t - a < tol2 || b - t < tol2) d = copysign(tol, xm - x);
            }
        }
        if (golden) e = (x >= xm ? a : b) - x, d = g * e;
        const double t = x + (fabs(d) >= tol ? d : copysign(tol, d)), ft = f(t, ctx);
        if (isnan(ft)) { mk_root_put_(out, x, fx, a, b, it + 1, it + 2); return -1; }
        if (ft <= fx) {
            if (t >= x) a = x;
            else b = x;
            v = w, fv = fw, w = x, fw = fx, x = t, fx = ft;
        } else {
            if (t < x) a = t;
            else b = t;
            if (ft <= fw || w == x) v = w, fv = fw, w = t, fw = ft;
            else if (ft <= fv || v == x || v == w) v = t, fv = ft;
        }
    }
}
#endif
