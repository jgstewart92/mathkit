/* Manufactured one-term and two-term error expansions, with independent answers
   for the order, limit and fine-grid error. All three spacings are inputs. */
#include "../include/mk_conv.h"
#include "t.h"
#include <string.h>

static int fit(const double h[3], const double v[3], double safety,
               double order, double limit, double error, double tol)
{
    mk_conv_out out;
    if (mk_conv3(h, v, safety, &out) != MK_CONV_OK) return 0;
    return fabs(out.order - order) <= tol * order &&
           fabs(out.extrapolated - limit) <= tol * fmax(fabs(limit), error) &&
           fabs(out.gci_abs - safety*error) <= tol * (safety*error);
}

static int refused(const double h[3], const double v[3], double safety, int want)
{
    mk_conv_out out = {-27, 35, -49};
    unsigned char saved[sizeof out];
    memcpy(saved, &out, sizeof out);
    return mk_conv3(h, v, safety, &out) == want && memcmp(&out, saved, sizeof out) == 0;
}

int main(void)
{
    const double h[] = {0.125, 0.25, 0.75}, equal[] = {1, 2, 4};
    const double tol = 64 * DBL_EPSILON;
    for (int p = 1; p <= 4; p *= 2) {
        double v[3];
        int ok = 1;
        for (int sign = -1; sign <= 1; sign += 2) {
            for (int i = 0; i < 3; ++i) v[i] = -2 + sign*3*pow(h[i], p);
            ok &= fit(h, v, 3, p, -2, 3*pow(h[0], p), tol);
        }
        CHECK(ok, "convergence: order %d, limit and absolute error band for both signs on ratios 2 and 3", p);
    }

    /* The last two changes are 3 and 1. Widening a grid step can make its
       change larger although the field is exactly linear in the spacing. */
    const double uneven[] = {1, 4, 5}, zero_fine[] = {0, 3, 4};
    CHECK(fit(uneven, zero_fine, 1.25, 1, -1, 1, tol),
          "convergence: fine value zero, finer change larger, absolute band [-1.25, 1.25]");

    double prev = 10;
    int closer = 1;
    for (int k = 0; k < 4; ++k) {
        double hh[3], vv[3];
        for (int i = 0; i < 3; ++i) {
            hh[i] = ldexp(h[i], -k);
            const double hh2 = hh[i]*hh[i];
            vv[i] = 2 + hh2 + hh2*hh2;
        }
        mk_conv_out out;
        if (mk_conv3(hh, vv, 3, &out) || !(out.order > 2 && out.order < prev &&
            fabs(out.extrapolated - 2) < vv[0] - 2 && out.gci_abs >= vv[0] - 2)) {
            closer = 0;
            break;
        }
        prev = out.order;
    }
    CHECK(closer && prev < 2.02, "convergence: successive halvings of 2 + h^2 + h^4 approach order 2 and the continuum value");

    const double wide_h[] = {0x1p-1000, 0x1p100, 0x1p900}, wide_v[] = {0x1p-10, 2, 512};
    const double huge_v[] = {-0x1.cp1022, -0x1p1022, 0x1.8p1023}, huge_h[] = {1, 4, 20};
    const double u = DBL_TRUE_MIN, tiny_h[] = {u, 4*u, 9*u}, tiny_v[] = {1232*u, 1328*u, 1488*u};
    CHECK(fit(wide_h, wide_v, 3, 0.01, 0, wide_v[0], 4*tol) &&
          fit(huge_h, huge_v, 1.25, 1, -0x1p1023, 0x1p1020, tol) &&
          fit(tiny_h, tiny_v, 3, 1, 1200*u, 32*u, tol),
          "convergence: spacings with a ratio above the largest double, overflowing raw differences, subnormal units");

    const double near_zero[] = {0, 1, 2 + 0x1p-20};
    CHECK(fit(equal, near_zero, 1.25, log1p(0x1p-20)/log(2.0), -0x1p20, 0x1p20, 1e-12),
          "convergence: an exactly specified slow positive order with a large extrapolation");

    const double swing1[] = {1, -1, 2}, swing2[] = {2, 4, 3};
    CHECK(refused(h, swing1, 3, MK_CONV_OSCILLATING) &&
          refused(h, swing2, 3, MK_CONV_OSCILLATING),
          "convergence: both signs of oscillation leave all output bytes untouched");
    const double grid[] = {1, 1.5, 6}, negative_p[] = {6, 4, 1}, log_limit[] = {2, 4, 6};
    CHECK(refused(grid, negative_p, 3, MK_CONV_DIVERGING) &&
          refused(equal, log_limit, 3, MK_CONV_DIVERGING),
          "convergence: unequal-ratio divergence and the zero-order boundary leave the output untouched");

    const double flat[] = {5, 5, 5}, coarse_same[] = {2, 5, 5};
    const double one_step[] = {1, 1+DBL_EPSILON, 2}, at_zero[] = {0, -DBL_TRUE_MIN, 1}, smallest[] = {0, 2*DBL_TRUE_MIN, 1};
    CHECK(refused(h, flat, 3, MK_CONV_ROUNDING) && refused(h, coarse_same, 3, MK_CONV_ROUNDING) &&
          refused(h, one_step, 3, MK_CONV_ROUNDING) && refused(h, at_zero, 3, MK_CONV_ROUNDING) &&
          refused(equal, smallest, 3, MK_CONV_ROUNDING),
          "convergence: equal values and adjacent representable values, including at zero, leave the output untouched");

    /* limit + C h^order, rounded to double, down to changes of one step: what is accepted holds the limit in its band */
    const double grids[] = {1, 2, 4};
    int told = 0, missed = 0, total = 0;
    double worst = 0;
    for (int order = 1; order <= 8; order *= 2)
        for (int e = -60; e < 0; ++e)
            for (int k = 1; k < 100; ++k, ++total) {
                const double limit = 1 + k/128.0;
                double v[3];
                for (int i = 0; i < 3; ++i) v[i] = limit + ldexp(1 + k/97.0, e)*pow(grids[i], order);
                mk_conv_out out;
                if (mk_conv3(grids, v, 1.25, &out)) { ++told; continue; }
                missed += fabs(v[0] - limit) > out.gci_abs;
                worst = fmax(worst, fabs(v[0] - limit)/out.gci_abs);
            }
    CHECK(missed == 0 && told < total/4,
          "convergence: the band holds the limit down to the values' rounding (%d of %d outside, %d refused, error to band at most %.2f)",
          missed, total, told, worst);

    const double bad_h[][3] = {{0, 1, 2}, {2, 2, 3}, {3, 2, 1}, {1, 2, INFINITY}, {1, NAN, 3}};
    const double bad_v[][3] = {{NAN, 1, 3}, {1, -INFINITY, 3}, {1, 2, INFINITY}};
    int invalid = mk_conv3(h, zero_fine, 3, NULL) == MK_CONV_INVALID &&
                  refused(NULL, zero_fine, 3, MK_CONV_INVALID) && refused(h, NULL, 3, MK_CONV_INVALID) &&
                  refused(h, zero_fine, 0.5, MK_CONV_INVALID) &&
                  refused(h, zero_fine, NAN, MK_CONV_INVALID) && refused(h, zero_fine, INFINITY, MK_CONV_INVALID);
    for (size_t i = 0; i < sizeof bad_h / sizeof *bad_h; ++i)
        invalid &= refused(bad_h[i], zero_fine, 3, MK_CONV_INVALID);
    for (size_t i = 0; i < sizeof bad_v / sizeof *bad_v; ++i)
        invalid &= refused(h, bad_v[i], 3, MK_CONV_INVALID);
    CHECK(invalid, "convergence: missing pointers, invalid spacing, nonfinite values and invalid safety factors");

    const double outside[] = {-DBL_MAX, -DBL_MAX/2, DBL_MAX/2};
    const double oversized[] = {0, 1, 2.5};
    CHECK(refused(equal, outside, 3, MK_CONV_RANGE) && refused(equal, oversized, DBL_MAX, MK_CONV_RANGE),
          "convergence: out-of-range limit or overflowing error width leave the output untouched");
    return wrong;
}
