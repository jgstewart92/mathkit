#include "../include/mk_jac.h"
#include "t.h"
#include <float.h>
#include <stdlib.h>

static long calls;
/* f: R^3 -> R^4 with every first, second and third derivative known */
static void f4(const double *x, double *y, void *ctx)
{
    (void)ctx, calls++;
    y[0] = sin(x[0]) * cos(x[1]);
    y[1] = x[0] * exp(0.5 * x[2]);
    y[2] = x[0] * x[1] * x[2];
    y[3] = log(1 + x[1] * x[1]) + x[2] * x[2] * x[2];
}
static void d4(const double *x, double *J) /* the exact Jacobian */
{
    const double e = exp(0.5 * x[2]);
    const double r[12] = {cos(x[0]) * cos(x[1]), -sin(x[0]) * sin(x[1]), 0, e, 0, 0.5 * x[0] * e,
                          x[1] * x[2], x[0] * x[2], x[0] * x[1], 0, 2 * x[1] / (1 + x[1] * x[1]), 3 * x[2] * x[2]};
    for (int k = 0; k < 12; k++) J[k] = r[k];
}
/* |d^2 f_i / dx_j^2| (o 2) or |d^3 f_i / dx_j^3| (o 3) bounded over |t - x_j| <= w */
static double dbound(int o, int i, int j, const double *x, double w)
{
    const double ax = fabs(x[0]) + w, e = exp(0.5 * (x[2] + w));
    switch (i * 3 + j) {
    case 0: case 1: return 1;                                 /* sin x0 cos x1: each derivative at most 1 */
    case 5: return ax * e / (o == 2 ? 4 : 8);                 /* x0 e^{x2 / 2} along x2 */
    case 10: return o == 2 ? 2 : 4;                           /* log(1 + x1^2): 2 (1 - x1^2) / (1 + x1^2)^2 and its next */
    case 11: return o == 2 ? 6 * (fabs(x[2]) + w) : 6;        /* x2^3 */
    default: return 0;                                        /* linear along j */
    }
}
/* |f_i| over the points used, from above (the rounding term's scale) */
static void fmaxes(const double *x, double w, double *F)
{
    for (int i = 0; i < 4; i++) F[i] = 0;
    for (int s = -1; s <= 1; s++)
        for (int j = 0; j < 3; j++) {
            double z[3] = {x[0], x[1], x[2]}, y[4];
            z[j] += s * w;
            f4(z, y, NULL);
            for (int i = 0; i < 4; i++) F[i] = fmax(F[i], fabs(y[i]));
        }
}
static void ident(const double *x, double *y, void *ctx) { (void)ctx; y[0] = x[0], y[1] = x[1], y[2] = x[2]; }
static void scaled(const double *x, double *y, void *ctx) { (void)ctx; y[0] = 1e300 * x[0] + x[0] * x[0], y[1] = 3 * x[1]; }
static void tiny(const double *x, double *y, void *ctx) { (void)ctx; y[0] = x[0] * 1e-300, y[1] = sqrt(-x[1]); }
static void sq(const double *x, double *y, void *ctx) { (void)ctx; y[0] = x[0] * x[0], y[1] = x[1] * x[1]; }
static void lg(const double *x, double *y, void *ctx) { (void)ctx; y[0] = log(x[0]); }
static void id1(const double *x, double *y, void *ctx) { (void)ctx; calls++, y[0] = x[0]; }
static double aff_a, aff_c;
static void aff(const double *x, double *y, void *ctx) { (void)ctx; y[0] = aff_a * (x[0] - aff_c); }

int main(void)
{
    const double u = DBL_EPSILON / 2;
    /* forward and central against the exact Jacobian, every entry within its bound: truncation (the second or third
       derivative over the step) plus the rounding of f's values (4 ulps each) and of the quotient */
    {
        static const double pts[][3] = {{0.3, -1.2, 0.7}, {-1.9, 0.05, -2.0}, {2.0, 1.7, 1.1}, {1e3, -2e-3, 50}, {-4e-7, 3e-9, 1e-12}, {0.5, -0.25, -40}};
        const int np = sizeof pts / sizeof *pts;
        for (int cen = 0; cen < 2; cen++) {
            double worst = 0, worst_tr = 0;
            int ok = 1, rc = 0;
            for (int p = 0; p < np; p++) {
                const double *x = pts[p];
                double J[12], E[12], F[4], work[MK_JAC_WORK(4, 3)], h[3];
                for (int j = 0; j < 3; j++) h[j] = (cen ? MK_JAC_REL_CEN : MK_JAC_REL_FWD) * fmax(fabs(x[j]), 1) * (1 + 1e-15);
                rc |= cen ? mk_jac_cen(f4, NULL, 4, 3, x, J, NULL, work) : mk_jac_fwd(f4, NULL, 4, 3, x, NULL, J, NULL, work);
                d4(x, E);
                fmaxes(x, fmax(fmax(h[0], h[1]), h[2]), F);
                for (int i = 0; i < 4; i++)
                    for (int j = 0; j < 3; j++) {
                        const double tr = cen ? dbound(3, i, j, x, h[j]) * h[j] * h[j] / 6 : dbound(2, i, j, x, h[j]) * h[j] / 2;
                        const double B = tr + (cen ? 8 * u * F[i] / h[j] : 16 * u * F[i] / h[j]) + 4 * u * fabs(E[i * 3 + j]);
                        const double err = fabs(J[i * 3 + j] - E[i * 3 + j]);
                        if (!(err <= B)) ok = 0;
                        if (B > 0 && err / B > worst) worst = err / B;
                        if (tr > 0.5 * B && err / B > worst_tr) worst_tr = err / B;
                    }
            }
            CHECK(!rc && ok, "%s differences at %d points, x from 1e-12 to 1e3: every entry within its bound (%s plus rounding); the worst at %.3f of it, %.3f where truncation dominates",
                  cen ? "central" : "forward", np, cen ? "h^2 |f'''| / 6" : "h |f''| / 2", worst, worst_tr);
        }
    }
    /* the step it divides by is the step taken: the identity's Jacobian exactly I */
    {
        const double x[3] = {0.1, -3.7, 12345.678};
        double J[9], work[MK_JAC_WORK(3, 3)];
        int r0 = mk_jac_fwd(ident, NULL, 3, 3, x, NULL, J, NULL, work), exact = 1;
        for (int k = 0; k < 9; k++) exact &= J[k] == (k % 4 == 0 ? 1 : 0);
        int r1 = mk_jac_cen(ident, NULL, 3, 3, x, J, NULL, work);
        for (int k = 0; k < 9; k++) exact &= J[k] == (k % 4 == 0 ? 1 : 0);
        CHECK(!r0 && !r1 && exact, "the identity at (0.1, -3.7, 12345.678): forward and central give exactly I (the representable step)");
        /* and at 200000 random points of magnitude 1e-40 to 1e40, each sign */
        long miss_f = 0, miss_c = 0;
        for (int k = 0; k < 200000; k++) {
            double z[3], Jf[9], Jc[9];
            for (int j = 0; j < 3; j++) {
                const double re = t_rand(), rm = t_rand(), rs = t_rand();
                z[j] = copysign(pow(10, 40 * re) * (1.5 + rm), rs);
            }
            mk_jac_fwd(ident, NULL, 3, 3, z, NULL, Jf, NULL, work), mk_jac_cen(ident, NULL, 3, 3, z, Jc, NULL, work);
            for (int q = 0; q < 9; q++) miss_f += Jf[q] != (q % 4 == 0 ? 1 : 0), miss_c += Jc[q] != (q % 4 == 0 ? 1 : 0);
        }
        CHECK(!miss_f && !miss_c, "the identity at 200000 random points from 1e-40 to 1e40: exactly I every time (entries off: forward %ld, central %ld)", miss_f, miss_c);
    }
    /* central differences within a step of overflow: the column NaN and -1, as stated; typ unread when typv is given */
    {
        const double x[2] = {3, 1}, tv[2] = {1, 1};
        double J[4], work[MK_JAC_WORK(2, 2)];
        int r = mk_jac_cen(tiny, NULL, 2, 2, (const double[2]){DBL_MAX, -1}, J, NULL, work);
        CHECK(r == -1 && isnan(J[0]) && isnan(J[2]) && isfinite(J[3]), "central at x0 = DBL_MAX: that column NaN and -1 (both sides cannot be taken), the other finite");
        mk_jac_opts o;
        mk_jac_defaults(&o), o.typ = NAN, o.typv = tv;
        r = mk_jac_fwd(sq, NULL, 2, 2, x, NULL, J, &o, work);
        CHECK(r == 0 && fabs(J[0] - 6) < 1e-6 && fabs(J[3] - 2) < 1e-6, "typ NaN with typv given: typ is not read, the call runs (%.9g, %.9g)", J[0], J[3]);
    }
    /* fx given or not: the same bytes; the calls counted */
    {
        const double x[3] = {0.4, 0.9, -0.3};
        double J1[12], J2[12], fx[4], work[MK_JAC_WORK(4, 3)];
        f4(x, fx, NULL);
        calls = 0;
        mk_jac_fwd(f4, NULL, 4, 3, x, fx, J1, NULL, work);
        long c1 = calls;
        calls = 0;
        mk_jac_fwd(f4, NULL, 4, 3, x, NULL, J2, NULL, work);
        long c2 = calls;
        calls = 0;
        mk_jac_cen(f4, NULL, 4, 3, x, J2 + 0, NULL, work);
        long c3 = calls;
        mk_jac_fwd(f4, NULL, 4, 3, x, NULL, J2, NULL, work);
        CHECK(!memcmp(J1, J2, sizeof J1) && c1 == 3 && c2 == 4 && c3 == 6, "fx given or computed: the same bytes; f called n, n + 1 and 2 n times (%ld, %ld, %ld)", c1, c2, c3);
    }
    /* typ per component: at 0 the step is rel typ_j, which x^2's forward difference returns */
    {
        const double x[2] = {0, 0}, tv[2] = {1e-3, 1e3};
        mk_jac_opts o;
        mk_jac_defaults(&o);
        o.typv = tv;
        double J[4], work[MK_JAC_WORK(2, 2)];
        int r = mk_jac_fwd(sq, NULL, 2, 2, x, NULL, J, &o, work);
        CHECK(!r && fabs(J[0] - MK_JAC_REL_FWD * 1e-3) < 1e-15 * MK_JAC_REL_FWD && fabs(J[3] - MK_JAC_REL_FWD * 1e3) < 1e-12 * MK_JAC_REL_FWD && J[1] == 0 && J[2] == 0,
              "typ per component: x^2 at 0 gives the steps rel typ_j back, %.6g and %.6g", J[0], J[3]);
    }
    /* steps that underflow: x_j = 0 with typ 0, and x_j = 5e-324: that column NaN, -1, the others right; a subnormal step
       that does not underflow gives a derivative within its rounding bound */
    {
        mk_jac_opts o;
        mk_jac_defaults(&o);
        o.typ = 0;
        const double x1[2] = {0, 1}, x2[2] = {4.9406564584124654e-324, -2}, x3[2] = {1e-310, 0.5};
        double J[4], work[MK_JAC_WORK(2, 2)];
        int r1 = mk_jac_fwd(scaled, NULL, 2, 2, x1, NULL, J, &o, work);
        const int c1 = isnan(J[0]) && isnan(J[2]) && J[1] == 0 && fabs(J[3] - 3) < 1e-7;
        int r2 = mk_jac_cen(scaled, NULL, 2, 2, x2, J, &o, work);
        const int c2 = isnan(J[0]) && isnan(J[2]) && J[1] == 0 && fabs(J[3] - 3) < 1e-9;
        CHECK(r1 == -1 && c1 && r2 == -1 && c2, "a step that underflows (x_j 0 and 5e-324, typ 0): its column NaN and -1, the other column 3 (forward and central)");
        int r3 = mk_jac_fwd(scaled, NULL, 2, 2, x3, NULL, J, &o, work);
        const double h = MK_JAC_REL_FWD * 1e-310, F = 1e300 * 1e-310, B = 8 * u * F / h + h + 4 * u * 1e300;
        CHECK(!r3 && fabs(J[0] - (1e300 + 2e-310)) <= B, "a subnormal step (x_j 1e-310, typ 0, step 1.5e-318): d(1e300 x + x^2)/dx within its bound, %.3g of it", fabs(J[0] - 1e300) / B);
    }
    /* the step away from zero keeps x's sign (sqrt(-x) at -1e-9 with typ 1); a side that overflows is stepped back from */
    {
        const double x[2] = {DBL_MAX * 0.9999999999, -1e-9};
        double J[4], work[MK_JAC_WORK(2, 2)];
        int r = mk_jac_fwd(tiny, NULL, 2, 2, x, NULL, J, NULL, work);
        CHECK(!r && fabs(J[0] - 1e-300) < 1e-306 && J[1] == 0 && J[2] == 0 && isfinite(J[3]) && J[3] < 0,
              "forward at x0 near DBL_MAX (the step taken down) and at x1 = -1e-9 for sqrt(-x) (the step taken further below 0): %.6g, %.6g", J[0], J[3]);
    }
    /* a value of f that is not finite: -1 with J filled */
    {
        const double x[1] = {0};
        double J[1] = {7}, work[MK_JAC_WORK(1, 1)];
        int r = mk_jac_fwd(lg, NULL, 1, 1, x, NULL, J, NULL, work);
        CHECK(r == -1 && !isfinite(J[0]), "log at 0: f(x) not finite, -1 with J[0] = %g", J[0]);
    }
    /* refusals: J untouched and f not called */
    {
        const double x[3] = {1, 2, 3}, xn[3] = {1, NAN, 3}, tvb[3] = {1, -1, 1};
        double J[12], work[MK_JAC_WORK(4, 3)];
        for (int k = 0; k < 12; k++) J[k] = -5;
        mk_jac_opts o;
        int ok = 0;
        calls = 0;
        ok += mk_jac_fwd(f4, NULL, 0, 3, x, NULL, J, NULL, work) == -1;
        ok += mk_jac_cen(f4, NULL, 4, 0, x, J, NULL, work) == -1;
        ok += mk_jac_fwd(f4, NULL, 1 << 21, 1 << 20, x, NULL, J, NULL, work) == -1;
        ok += mk_jac_fwd(f4, NULL, 4, 3, xn, NULL, J, NULL, work) == -1;
        ok += mk_jac_cen(f4, NULL, 4, 3, xn, J, NULL, work) == -1;
        mk_jac_defaults(&o), o.rel = -1e-8;
        ok += mk_jac_fwd(f4, NULL, 4, 3, x, NULL, J, &o, work) == -1;
        mk_jac_defaults(&o), o.rel = NAN;
        ok += mk_jac_cen(f4, NULL, 4, 3, x, J, &o, work) == -1;
        mk_jac_defaults(&o), o.typ = -1;
        ok += mk_jac_fwd(f4, NULL, 4, 3, x, NULL, J, &o, work) == -1;
        mk_jac_defaults(&o), o.typ = INFINITY;
        ok += mk_jac_fwd(f4, NULL, 4, 3, x, NULL, J, &o, work) == -1;
        mk_jac_defaults(&o), o.typv = tvb;
        ok += mk_jac_cen(f4, NULL, 4, 3, x, J, &o, work) == -1;
        int untouched = calls == 0;
        for (int k = 0; k < 12; k++) untouched &= J[k] == -5;
        CHECK(ok == 10 && untouched, "refusals: m 0, n 0, m n past 2^40, an x_j NaN (both), rel negative or NaN, typ negative or infinite, a typ_j negative (%d of 10); J untouched, f not called", ok);
    }

    /* a side that rounds back onto x refuses at -1 as at +1; sides whose difference passes DBL_MAX, and values of f whose
       difference does, still give the derivative when it is in range */
    {
        double J1[1], w1[MK_JAC_WORK(1, 1)];
        mk_jac_opts o;
        mk_jac_defaults(&o), o.rel = 0x1.8p-54, o.typ = 0;
        const double xm[1] = {-1}, xp[1] = {1};
        const int rm = mk_jac_cen(id1, NULL, 1, 1, xm, J1, &o, w1), rp = mk_jac_cen(id1, NULL, 1, 1, xp, J1, &o, w1);
        CHECK(rm == -1 && rp == -1, "central, rel 1.5 2^-54: a side rounding back onto x refused at x = -1 (%d) as at +1 (%d)", rm, rp);
        mk_jac_defaults(&o), o.rel = 1, o.typ = 0.75 * DBL_MAX;
        const double x0[1] = {0};
        const int r2 = mk_jac_cen(id1, NULL, 1, 1, x0, J1, &o, w1);
        CHECK(r2 == 0 && J1[0] == 1, "central, x 0, a step of 0.75 DBL_MAX (sides finite, their difference not): %d, J %.17g", r2, J1[0]);
        const double x9[1] = {1e9}, h = MK_JAC_REL_FWD * 1e9, hc = MK_JAC_REL_CEN * 1e9;
        aff_a = 1.5 * (DBL_MAX / h), aff_c = 1e9 + h / 2;
        const double a1 = aff_a;
        const int r3 = mk_jac_fwd(aff, NULL, 1, 1, x9, NULL, J1, NULL, w1);
        const double e3 = fabs(J1[0] - a1) / a1;
        aff_a = 0.75 * DBL_MAX / hc, aff_c = 1e9;
        const double a2 = aff_a;
        const int r4 = mk_jac_cen(aff, NULL, 1, 1, x9, J1, NULL, w1);
        const double e4 = fabs(J1[0] - a2) / a2;
        CHECK(r3 == 0 && r4 == 0 && e3 < 1e-12 && e4 < 1e-12, "f's values differing past DBL_MAX, the slope in range (%.3g): forward %d (rel err %.2g), central %d (%.2g)", a1, r3, e3, r4, e4);
    }
    return wrong;
}
