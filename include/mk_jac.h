/* mathkit: the Jacobian J[i * n + j] = d f_i / d x_j of a vector function f: R^n -> R^m by finite differences.
   mk_jac_fwd: forward differences, one call of f per column (and one at x unless fx is given).
   mk_jac_cen: central differences, two calls of f per column.
   The step for column j: h = rel * max(|x_j|, typ_j), taken away from zero (toward +h for x_j >= 0, -h below; forward
   differences step back the other way if that side overflows), then made the step the arithmetic can take: hj = (x_j +
   h) - x_j, and central differences divide by (x_j + h) - (x_j - h), each as rounded (Dennis and Schnabel 1983, section
   5.4). For the identity either gives exactly 1. A central column whose two sides cannot both be taken (x_j within a
   step of overflow, or a step so small that one side rounds back to x_j) is NaN, and the call returns -1. A difference
   of two finite values of f, or a central divisor, past DBL_MAX is taken in halves.
     forward  error <= hj |f''| / 2 + 2 delta / hj      the default rel 2^-26 = sqrt(eps) balances the two when delta, the
                                                       error of f's values, is about eps |f| and |f''| about |f| over
                                                       typ^2 (MADE UP where f's curvature or noise are otherwise)
     central  error <= hj^2 |f'''| / 6 + delta / hj    the default rel 6.06e-6 = cbrt(eps), on the same assumption
   Both bounds leave out the quotient's own rounding, about 2 eps |J|, and for central near 0 the two sides' unequal
   rounding: with those terms added the bounds held over 26 M entries, without them they were passed by up to 10.5 x.
   typ is the size of x below which the step stops shrinking (MADE UP 1, Dennis and Schnabel's default): give it per
   component (typv) when x's components are in units far from 1. With typ 0, a component at 0 has no step: its column
   is NaN (as for any step that underflows to 0), and the call returns -1.
   mk_jac_defaults(&o): rel 0 (the method's own), typ 1, typv NULL. The opts argument of mk_jac_fwd and mk_jac_cen may be
   NULL for the defaults; typ is read only when typv is NULL.
   x[n] is only read: f sees a copy with one component moved. fx (forward only) is f(x) when the caller has it, or NULL.
   work: MK_JAC_WORK(m, n) doubles. 0; or -1 for m or n under 1, m n past 2^40, an x_j, rel or typ not finite or
   negative (J untouched, f not called), or an entry of J not finite (J holds every column, NaN where a step underflowed
   or a central column could not be taken).
   No state; f is called from the calling thread, in column order. Header only, C23. */
#ifndef MK_JAC_H
#define MK_JAC_H
#include <math.h>
#include <stddef.h>
#include <string.h>

typedef void (*mk_vecfn)(const double *x, double *fx, void *ctx); /* fx[m] = f(x[n]) */

typedef struct {
    double rel;         /* the step over max(|x_j|, typ_j); 0: 2^-26 forward, 6.06e-6 central */
    double typ;         /* MADE UP 1: the typical size of x's components */
    const double *typv; /* typ per component, or NULL */
} mk_jac_opts;

#define MK_JAC_WORK(m, n) ((size_t)(n) + 2 * (size_t)(m))
#define MK_JAC_REL_FWD 1.4901161193847656e-8  /* 2^-26 = sqrt(eps) */
#define MK_JAC_REL_CEN 6.0554544523933395e-06 /* cbrt(eps) */

static inline void mk_jac_defaults(mk_jac_opts *o) { o->rel = 0, o->typ = 1, o->typv = NULL; }

/* the arguments checked; the step's relative size, or -1 */
static inline double mk_jac_args_(int m, int n, const double *x, const mk_jac_opts *o, double rel0)
{
    if (m < 1 || n < 1 || (double)m * n > 0x1p40) return -1;
    const double rel = o && o->rel != 0 ? o->rel : rel0, typ = o ? o->typ : 1;
    if (!(rel > 0) || !isfinite(rel) || (!(o && o->typv) && (!(typ >= 0) || !isfinite(typ)))) return -1;
    for (int j = 0; j < n; j++) {
        if (!isfinite(x[j])) return -1;
        if (o && o->typv && (!(o->typv[j] >= 0) || !isfinite(o->typv[j]))) return -1;
    }
    return rel;
}
/* x_j moved by the column's step: the moved value, and the step it is (0 when the step underflowed) */
static inline double mk_jac_step_(double xj, double rel, double typ, double sg, double *hj)
{
    const double base = fabs(xj) > typ ? fabs(xj) : typ, h = rel * base;
#if defined(MK_MUTATE) && MK_MUTATE == 492
    double s = sg; /* planted fault: always up, whatever x's sign */
#else
    double s = xj < 0 ? -sg : sg;
#endif
    double xt = xj + s * h;
#if !(defined(MK_MUTATE) && MK_MUTATE == 493) /* planted fault 493: no way back from an overflowing side */
    if (!isfinite(xt)) s = -s, xt = xj + s * h;
#endif
    *hj = xt - xj;
    return xt;
}
static inline int mk_jac_fwd(mk_vecfn f, void *ctx, int m, int n, const double *x, const double *fx, double *J, const mk_jac_opts *o, double *work)
{
    const double rel = mk_jac_args_(m, n, x, o, MK_JAC_REL_FWD);
    if (rel < 0) return -1;
    double *xh = work, *fh = xh + n, *f0 = fh + m;
    memcpy(xh, x, sizeof *x * (size_t)n);
    if (!fx) f(xh, f0, ctx), fx = f0;
    int bad = 0;
    for (int j = 0; j < n; j++) {
        double hj;
        const double typ = o && o->typv ? o->typv[j] : o ? o->typ : 1;
#if defined(MK_MUTATE) && MK_MUTATE == 494
        const double xt = mk_jac_step_(x[j], rel, o ? o->typ : 1, 1, &hj); /* planted fault: typv ignored */
        (void)typ;
#else
        const double xt = mk_jac_step_(x[j], rel, typ, 1, &hj);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 490
        hj = (x[j] < 0 ? -1 : 1) * rel * (fabs(x[j]) > typ ? fabs(x[j]) : typ); /* planted fault: divided by the step asked for */
#endif
        if (hj == 0 || !isfinite(hj)) {
            for (int i = 0; i < m; i++) J[(size_t)i * n + j] = (double)NAN;
            bad = 1;
            continue;
        }
        xh[j] = xt;
        f(xh, fh, ctx);
        xh[j] = x[j];
        for (int i = 0; i < m; i++) {
#if defined(MK_MUTATE) && MK_MUTATE == 496
            const double q = (fh[i] - fx[i]) / fabs(hj); /* planted fault: the step's sign lost */
#else
            const double q = (fh[i] - fx[i]) / hj;
#endif
            /* f(x_t) - f(x) past DBL_MAX: the two values are of opposite signs, so their quotients add without loss */
#if defined(MK_MUTATE) && MK_MUTATE == 624
            const double qq = q; /* planted fault: the difference past DBL_MAX taken whole */
#else
            const double qq = isfinite(fh[i] - fx[i]) || !isfinite(fh[i]) || !isfinite(fx[i]) ? q : fh[i] / hj - fx[i] / hj;
#endif
            J[(size_t)i * n + j] = qq;
            bad |= !isfinite(qq);
        }
    }
    return bad ? -1 : 0;
}
static inline int mk_jac_cen(mk_vecfn f, void *ctx, int m, int n, const double *x, double *J, const mk_jac_opts *o, double *work)
{
#if defined(MK_MUTATE) && MK_MUTATE == 497
    const double rel = mk_jac_args_(m, n, x, o, MK_JAC_REL_FWD); /* planted fault: the forward step's size */
#else
    const double rel = mk_jac_args_(m, n, x, o, MK_JAC_REL_CEN);
#endif
    if (rel < 0) return -1;
    double *xh = work, *fp = xh + n, *fm = fp + m;
    memcpy(xh, x, sizeof *x * (size_t)n);
    int bad = 0;
    for (int j = 0; j < n; j++) {
        double hp, hm;
        const double typ = o && o->typv ? o->typv[j] : o ? o->typ : 1;
        const double xp = mk_jac_step_(x[j], rel, typ, 1, &hp), xm = mk_jac_step_(x[j], rel, typ, -1, &hm);
#if defined(MK_MUTATE) && MK_MUTATE == 495
        const double d = 2 * rel * (fabs(x[j]) > typ ? fabs(x[j]) : typ) * (x[j] < 0 ? -1 : 1); /* planted fault: over twice the step asked for */
#elif defined(MK_MUTATE) && MK_MUTATE == 498
        const double d = hp - hm; /* planted fault: the two steps added, which rounds unlike xp - xm */
#else
        const double d = xp - xm; /* what f(xp) - f(xm) is for the identity, so that it gives exactly 1 */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 625
        if (!isfinite(xp) || !isfinite(xm) || (hp > 0) == (hm > 0)) { /* planted fault: a side on x let through */
#else
        if (hp == 0 || hm == 0 || !isfinite(xp) || !isfinite(xm) || (hp > 0) == (hm > 0)) {
#endif
            for (int i = 0; i < m; i++) J[(size_t)i * n + j] = (double)NAN;
            bad = 1;
            continue;
        }
        xh[j] = xp;
        f(xh, fp, ctx);
#if defined(MK_MUTATE) && MK_MUTATE == 491
        xh[j] = x[j], (void)xm; /* planted fault: the lower point at x itself, a forward difference over the wider step */
#else
        xh[j] = xm;
#endif
        f(xh, fm, ctx);
        xh[j] = x[j];
        for (int i = 0; i < m; i++) {
            const double q = (fp[i] - fm[i]) / d;
            double qq = q;
#if defined(MK_MUTATE) && MK_MUTATE == 626
            if (0) { /* planted fault: no halves */
#else
            if (isfinite(fp[i]) && isfinite(fm[i]) && !(isfinite(fp[i] - fm[i]) && isfinite(d))) { /* the difference or the divisor past DBL_MAX: in halves */
#endif
                const double dh = isfinite(d) ? d / 2 : xp / 2 - xm / 2;
                qq = (fp[i] / 2 - fm[i] / 2) / dh;
                if (!isfinite(qq)) qq = (fp[i] / 2) / dh - (fm[i] / 2) / dh;
            }
            J[(size_t)i * n + j] = qq;
            bad |= !isfinite(qq);
        }
    }
    return bad ? -1 : 0;
}
#endif
