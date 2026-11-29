/* mk_f32.h: flush-to-zero on and off (a denormal product, a denormal input, double precision, nesting, the mode back
   after mk_ftz_end), its refusal; the reciprocal table against long double within its two roundings, its exact cases
   and its special values, and under flushing. The cards' own bits are compared outside these tests. */
#include "../include/mk_f32.h"
#include "t.h"
#include <float.h>
#include <stdint.h>
#include <string.h>

static volatile float va = 1e-30f, vb = 1e-10f, vden, vscale = 0x1p30f;
static volatile double vd = 1e-310, vdone = 1.0;
[[gnu::noinline]] static float prod(void) { return va * vb; }    /* 1e-40: a denormal result */
[[gnu::noinline]] static float din(void) { return vden * vscale; } /* a denormal input, a normal result */
[[gnu::noinline]] static double ddin(void) { return vd * vdone; }

int main(void)
{
    vden = 1e-40f;
    const float p0 = prod(), d0 = din();
    const double dd0 = ddin();
    CHECK(p0 != 0 && p0 < FLT_MIN && d0 >= FLT_MIN && dd0 != 0, "without flushing: a denormal product %g, a denormal input times 2^30 %g, a double %g", p0, d0, dd0);
    unsigned long s = 0, s2 = 0;
#if MK_FTZ_HAVE
    const int r = mk_ftz_begin(&s);
    const float p1 = prod(), d1 = din();
    const double dd1 = ddin();
    mk_ftz_end(s);
    const float p2 = prod(), d2 = din();
    CHECK(r == 0 && p1 == 0, "flushing: a denormal product becomes 0 (%g)", p1);
    CHECK(r == 0 && d1 == 0, "flushing: a denormal input reads as 0, so times 2^30 it is 0 (%g)", d1);
    CHECK(r == 0 && dd1 == 0, "flushing: double precision too (%g)", dd1);
    CHECK(p2 == p0 && d2 == d0, "after mk_ftz_end the denormals are back (%g, %g)", p2, d2);
    mk_ftz_begin(&s), mk_ftz_begin(&s2);
    mk_ftz_end(s2);
    const float p3 = prod();
    mk_ftz_end(s);
    const float p4 = prod();
    CHECK(p3 == 0 && p4 == p0, "nested: the inner end keeps flushing (%g), the outer one gives the first mode back (%g)", p3, p4);
#else
    CHECK(mk_ftz_begin(&s) == -1 && prod() == p0, "no flushing here: mk_ftz_begin refuses and nothing changes");
#endif
    CHECK(mk_ftz_begin(NULL) == -1 && prod() == p0, "no place for the mode refused, nothing changed");

    /* reciprocals: within (2^-24 + 2^-52) of 1 / x, the error of 1 / x in double and its rounding to float */
    enum { N = 200000 };
    static double x[N];
    static float inv[N];
    for (int i = 0; i < N; i++) {
        const double rm = t_rand(), re = t_rand();
        x[i] = (rm + 2) * exp2(100 * re);
    }
    mk_recip_f32(x, inv, N);
    long over = 0;
    double worst = 0;
    for (int i = 0; i < N; i++) {
        const long double ref = 1.0L / x[i], e = fabsl(inv[i] - ref) / ref;
        if (e > 0x1p-24 + 0x1p-52) over++;
        if ((double)e > worst) worst = (double)e;
    }
    CHECK(over == 0, "%d reciprocals within 2^-24 + 2^-52 of 1 / x (worst %.3g 2^-24, %ld over)", N, worst / 0x1p-24, over);
    {
        double sx[] = {1, 2, 0.25, 0x1p-100, 3, 0, -0.0, INFINITY, -INFINITY, NAN, 1e39 * vdone, -1e39 * vdone}; /* the last two read at run time: a folded reciprocal is not flushed */
        float si[sizeof sx / sizeof *sx];
        mk_recip_f32(sx, si, sizeof sx / sizeof *sx);
        uint32_t third;
        memcpy(&third, &si[4], 4);
        CHECK(si[0] == 1 && si[1] == 0.5f && si[2] == 4 && si[3] == 0x1p100f && third == 0x3eaaaaabu, "powers of two exact; 1/3 is 0x3eaaaaab");
        CHECK(si[5] == INFINITY && si[6] == -INFINITY && si[7] == 0 && !signbit(si[7]) && si[8] == 0 && signbit(si[8]) && isnan(si[9]),
              "0 and -0 give +-INFINITY, +-INFINITY give +-0, NaN gives NaN");
        CHECK(si[10] != 0 && si[10] < FLT_MIN && si[11] < 0 && si[11] > -FLT_MIN, "1 / 1e39 a denormal float (%g)", si[10]);
#if MK_FTZ_HAVE
        mk_ftz_begin(&s);
        mk_recip_f32(sx + 10, si + 10, 2);
        mk_ftz_end(s);
        CHECK(si[10] == 0 && si[11] == 0, "flushing: 1 / 1e39 becomes 0 (%g)", si[10]);
#endif
    }
    mk_recip_f32(x, inv, 0);
    return wrong;
}
