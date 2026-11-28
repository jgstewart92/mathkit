/* mk_root.h: Brent's zero on smooth, flat, stepped and steep functions (the answer, the bracket's width against the
   tolerance, the calls counted), to adjacent doubles against a bisection run to the end, every refusal, a NaN met
   inside, the step cap; Brent's minimum on smooth, kinked and end-point minima (the interval against the tolerance,
   every point inside it, the calls); the bracket search's last doubling. */
#include "../include/mk_root.h"
#include "../include/mk_opt.h" /* both define mk_fn1, the same type */
#include "t.h"
#include <float.h>
#include <math.h>

typedef struct { long calls; double lo, hi; double (*g)(double); } cnt;
static double callf(double x, void *c)
{
    cnt *k = c;
    k->calls++;
    if (x < k->lo) k->lo = x;
    if (x > k->hi) k->hi = x;
    return k->g(x);
}
static cnt mk(double (*g)(double)) { return (cnt){0, INFINITY, -INFINITY, g}; }

static double sq2(double x) { return x * x - 2; }
static double pow9(double x) { return x * x * x * x * x * x * x * x * x - 1e-9; } /* flat about its root 0.1 */
static double step(double x) { return x < 1.0 / 3 ? -1 + 1e-12 * x : 1 + 1e-12 * x; } /* a jump at 1/3 */
static double steep(double x) { return exp(x) - 1e10; }
static double cube(double x) { return (x - 1) * (x - 1) * (x - 1); }
static double lin(double x) { return 3 * x - 1; }
static double nanmid(double x) { return x > 1.9 ? 1 : x > 1 ? NAN : x - 1.5; }
static double pos(double x) { return x * x + 1; }
static double par(double x) { return (x - 0.3) * (x - 0.3); }
static double flat(double x) { return (x - 0.3) * (x - 0.3) + 1; }
static double vee(double x) { return fabs(x - 0.3); }
static double decay(double x) { return exp(-x); }
static double cosx(double x) { return cos(x); }
static double far(double x) { return x - 1000; }
static double one(double x) { return x - 1; }
static double bowl1(double x) { return (x - 1) * (x - 1); }
static double bowlbig(double x) { const double d = x * 0x1p-1023 - 1.25; return d * d; } /* its minimum 1.25 2^1023 */
static double negx(double x) { return -x; }

int main(void)
{
    mk_root_out r;
    mk_root_opts o;
    mk_root_defaults(&o);
    CHECK(o.xtol == 0 && o.rtol == 0 && o.maxit == 200, "defaults: xtol 0, rtol 0 (the method's own), maxit 200");

    /* zeros: the answer within 2 tol, the bracket at most 2 tol wide and holding the sign change */
    {
        cnt k = mk(sq2);
        const int e = mk_root_brent(callf, &k, 0, 2, NULL, &r);
        const double tol = 2 * DBL_EPSILON * r.x;
        CHECK(e == 0 && fabs(r.x - sqrt(2)) <= 2 * tol && r.hi - r.lo <= 2 * tol && sq2(r.lo) * sq2(r.hi) <= 0,
              "x^2 - 2 on [0, 2]: %.17g, bracket %.3g wide (2 tol %.3g)", r.x, r.hi - r.lo, 2 * tol);
        CHECK(r.evals == r.iters + 2 && k.calls == r.evals && r.iters <= 10, "x^2 - 2: %d steps, %ld calls counted, %ld by the test", r.iters, r.evals, k.calls);
        CHECK(r.fx == sq2(r.x) && fabs(r.fx) <= fabs(sq2(r.lo == r.x ? r.hi : r.lo)), "x^2 - 2: fx is f(x), the smaller |f| of the bracket's ends");
        cnt k2 = mk(sq2);
        mk_root_out r2;
        mk_root_brent(callf, &k2, 2, 0, NULL, &r2);
        CHECK(fabs(r2.x - sqrt(2)) <= 2 * tol && r2.lo <= r2.hi, "x^2 - 2 on [2, 0]: either order, lo <= hi");
    }
    {   /* to adjacent doubles: the double a bisection run to the end reaches */
        mk_root_opts t = o;
        t.rtol = 1e-300;
        cnt k = mk(sq2);
        const int e = mk_root_brent(callf, &k, 0, 2, &t, &r);
        double lo = 0, hi = 2;
        for (;;) {
            const double m = 0.5 * (lo + hi);
            if (m == lo || m == hi) break;
            if (sq2(m) < 0) lo = m;
            else hi = m;
        }
        CHECK(e == 0 && nextafter(r.lo, INFINITY) == r.hi && r.lo == lo && r.hi == hi,
              "rtol 1e-300: the bracket two adjacent doubles, those of a bisection to the end (%.17g %.17g), in %d steps", r.lo, r.hi, r.iters);
        CHECK((r.x == lo || r.x == hi) && fabs(sq2(r.x)) <= fabs(sq2(r.x == lo ? hi : lo)) && r.iters <= 12,
              "rtol 1e-300: x the end of smaller |f| (%.17g; sqrt 2 rounds to %.17g)", r.x, sqrt(2));
    }
    {
        cnt k = mk(pow9);
        const int e = mk_root_brent(callf, &k, 0, 2, NULL, &r);
        CHECK(e == 0 && fabs(r.x - 0.1) <= 4 * DBL_EPSILON * 0.1 && k.calls <= 30, "x^9 - 1e-9 on [0, 2] (flat): %.17g in %ld calls (<= 30)", r.x, k.calls);
    }
    {
        cnt k = mk(step);
        const int e = mk_root_brent(callf, &k, 0, 1, NULL, &r);
        CHECK(e == 0 && r.lo < 1.0 / 3 && r.hi >= 1.0 / 3 && r.hi - r.lo <= 4 * DBL_EPSILON * r.hi && k.calls <= 60,
              "a jump at 1/3: the bracket round it, %.3g wide, in %ld calls (<= 60; bisection takes 54)", r.hi - r.lo, k.calls);
    }
    {
        cnt k = mk(steep);
        const int e = mk_root_brent(callf, &k, 0, 50, NULL, &r);
        CHECK(e == 0 && fabs(r.x - log(1e10)) <= 4 * DBL_EPSILON * r.x && k.calls <= 25, "e^x - 1e10 on [0, 50]: %.17g in %ld calls (<= 25)", r.x, k.calls);
    }
    {
        cnt k = mk(cube);
        const int e = mk_root_brent(callf, &k, 0, 3, NULL, &r);
        CHECK(e == 0 && fabs(r.x - 1) <= 4 * DBL_EPSILON && k.calls <= 200, "(x - 1)^3 on [0, 3] (a triple root): %.17g in %ld calls", r.x, k.calls);
        mk_root_opts t = o;
        t.xtol = 1e-6;
        cnt k2 = mk(cube);
        const int e2 = mk_root_brent(callf, &k2, 0, 3, &t, &r);
        CHECK(e2 == 0 && fabs(r.x - 1) <= 1e-6 && r.hi - r.lo <= 1e-6 + 4 * DBL_EPSILON && k2.calls < k.calls,
              "(x - 1)^3 with xtol 1e-6: within 1e-6 (%.3g), bracket %.3g, %ld calls", fabs(r.x - 1), r.hi - r.lo, k2.calls);
    }
    {
        cnt k = mk(lin);
        CHECK(mk_root_brent(callf, &k, 0, 1, NULL, &r) == 0 && fabs(r.x - 1.0 / 3) <= DBL_EPSILON && k.calls <= 4, "3x - 1: the secant in %ld calls", k.calls);
        k = mk(lin);
        CHECK(mk_root_brent(callf, &k, 1.0 / 3, 1, NULL, &r) == 0 && r.x == 1.0 / 3 && r.iters == 0 && k.calls == 2 && r.lo == r.hi,
              "f(a) = 0: a, no steps, the bracket [a, a]");
        k = mk(lin);
        CHECK(mk_root_brent(callf, &k, 0, 1.0 / 3, NULL, &r) == 0 && r.x == 1.0 / 3 && r.iters == 0, "f(b) = 0: b");
    }
    {   /* refusals */
        cnt k = mk(pos);
        CHECK(mk_root_brent(callf, &k, -1, 2, NULL, &r) == -1 && k.calls == 2 && r.x == -1 && r.fx == 2 && r.lo == -1 && r.hi == 2,
              "no sign change: -1, out the end of smaller |f| and the bracket given");
        k = mk(sq2);
        CHECK(mk_root_brent(callf, &k, 0, INFINITY, NULL, &r) == -1 && mk_root_brent(callf, &k, NAN, 2, NULL, &r) == -1 && k.calls == 0,
              "an end not finite: -1, f not called");
        mk_root_opts t = o;
        t.xtol = -1;
        CHECK(mk_root_brent(callf, &k, 0, 2, &t, &r) == -1, "xtol negative: -1");
        t = o, t.rtol = NAN;
        CHECK(mk_root_brent(callf, &k, 0, 2, &t, &r) == -1, "rtol NaN: -1");
        t = o, t.maxit = 0;
        CHECK(mk_root_brent(callf, &k, 0, 2, &t, &r) == -1 && k.calls == 0, "maxit 0: -1, f not called");
        k = mk(nanmid);
        CHECK(mk_root_brent(callf, &k, 0, 2, NULL, &r) == -1 && isnan(r.fx), "a NaN met inside the bracket: -1, out at that point");
        t = o, t.maxit = 3;
        k = mk(cube);
        CHECK(mk_root_brent(callf, &k, 0, 3, &t, &r) == 1 && r.iters == 3 && k.calls == 5 && cube(r.lo) * cube(r.hi) <= 0,
              "maxit 3: 1 after 3 steps, the bracket so far holding the sign change");
        CHECK(mk_root_brent(callf, &k, 0, 3, NULL, NULL) == 0, "out NULL: the call still runs");
    }
    /* minima */
    {
        cnt k = mk(par);
        const int e = mk_min_brent(callf, &k, -1, 2, NULL, &r);
        const double tol = 0x1p-26 * fabs(r.x);
        CHECK(e == 0 && r.lo <= 0.3 && 0.3 <= r.hi && r.x - r.lo <= 2 * tol && r.hi - r.x <= 2 * tol && k.calls == r.evals && r.evals == r.iters + 1,
              "(x - 0.3)^2 on [-1, 2]: %.17g, the interval holds 0.3, x within 2 tol of its ends, %ld calls", r.x, k.calls);
        CHECK(k.lo >= -1 && k.hi <= 2 && r.fx == par(r.x), "(x - 0.3)^2: every call inside [-1, 2]; fx f(x)");
    }
    {
        cnt k = mk(flat);
        const int e = mk_min_brent(callf, &k, -1, 2, NULL, &r);
        CHECK(e == 0 && fabs(r.x - 0.3) <= 4 * 0x1p-26 * 0.3 && r.fx == 1, "(x - 0.3)^2 + 1 (flat to rounding past 1e-8): %.17g, f 1", r.x);
    }
    {
        cnt k = mk(vee);
        const int e = mk_min_brent(callf, &k, -1, 2, NULL, &r);
        const double tol = 0x1p-26 * fabs(r.x);
        CHECK(e == 0 && r.lo <= 0.3 && 0.3 <= r.hi && r.x - r.lo <= 2 * tol && r.hi - r.x <= 2 * tol && k.calls <= 40,
              "|x - 0.3| (a kink): interval %.3g wide round 0.3 (4 tol %.3g), %ld calls", r.hi - r.lo, 4 * tol, k.calls);
    }
    {
        cnt k = mk(decay);
        const int e = mk_min_brent(callf, &k, 0, 1, NULL, &r);
        CHECK(e == 0 && 1 - r.x <= 4 * 0x1p-26 && k.lo >= 0 && k.hi <= 1 && k.calls <= 44,
              "e^-x on [0, 1] (the minimum at the end): %.17g, every call inside, %ld calls (<= 44)", r.x, k.calls);
    }
    {
        cnt k = mk(cosx);
        const int e = mk_min_brent(callf, &k, 2, 4, NULL, &r);
        CHECK(e == 0 && fabs(r.x - 3.14159265358979323846) <= 4 * 0x1p-26 * r.x && k.calls <= 12, "cos on [2, 4]: %.17g in %ld calls", r.x, k.calls);
        mk_root_opts t = o;
        t.xtol = 1e-3;
        k = mk(cosx);
        mk_min_brent(callf, &k, 2, 4, &t, &r);
        CHECK(r.hi - r.lo <= 4 * (1e-3 / 3 + 0x1p-26 * r.x) && fabs(r.x - 3.14159265358979323846) <= 1e-3, "cos with xtol 1e-3: interval %.3g", r.hi - r.lo);
    }
    {
        cnt k = mk(par);
        mk_root_opts t = o;
        t.maxit = 2;
        CHECK(mk_min_brent(callf, &k, -1, 2, &t, &r) == 1 && r.iters == 2 && k.calls == 3, "minimum, maxit 2: 1 after 2 steps");
        CHECK(mk_min_brent(callf, &k, 1, 1, NULL, &r) == -1 && mk_min_brent(callf, &k, 0, INFINITY, NULL, &r) == -1, "minimum: a == b, an end not finite: -1");
        k = mk(par);
        mk_min_brent(callf, &k, 2, -1, NULL, &r);
        CHECK(fabs(r.x - 0.3) <= 1e-8, "minimum on [2, -1]: either order");
    }
    /* the bracket search */
    {
        cnt k = mk(far);
        const int e = mk_root_expand(callf, &k, 0, 1, NULL, &r);
        CHECK(e == 0 && r.lo == 512 && r.hi == 1024 && r.iters == 10 && r.evals == 12 && k.calls == 12 && r.x == 1024,
              "x - 1000 from [0, 1]: b doubled to [512, 1024] in 10 steps, 12 calls");
        mk_root_brent(callf, &k, r.lo, r.hi, NULL, &r);
        CHECK(fabs(r.x - 1000) <= 4 * DBL_EPSILON * 1000, "then Brent in it: 1000");
        k = mk(far);
        CHECK(mk_root_expand(callf, &k, 2000, 1999, NULL, &r) == 0 && r.lo == 976 && r.hi == 1488 && r.x == 976,
              "x - 1000 from [2000, 1999], downward: [976, 1488], x the end of smaller |f|");
        k = mk(lin);
        CHECK(mk_root_expand(callf, &k, 0, 1, NULL, &r) == 0 && r.lo == 0 && r.hi == 1 && r.iters == 0, "a sign change at once: [a, b], no steps");
        k = mk(pos);
        mk_root_opts t = o;
        t.maxit = 20;
        CHECK(mk_root_expand(callf, &k, 0, 1, &t, &r) == 1 && r.iters == 20, "no sign change in 20 doublings: 1");
        CHECK(mk_root_expand(callf, &k, 0, 0, NULL, &r) == -1 && mk_root_expand(callf, &k, 0, 1e308, NULL, &r) == -1,
              "a == b: -1; b - a past the largest double: -1");
    }
    /* past the largest double */
    {
        volatile double big = 1e308;
        cnt k = mk(one);
        int e = mk_root_brent(callf, &k, -big, big, NULL, &r);
        CHECK(e == 0 && fabs(r.x - 1) <= 4 * DBL_EPSILON && k.lo >= -big && k.hi <= big, "x - 1 on [-1e308, 1e308] (b - a past the largest double): %d, %.17g, calls in [%g, %g]", e, r.x, k.lo, k.hi);
        k = mk(bowl1);
        e = mk_min_brent(callf, &k, -big, big, NULL, &r);
        CHECK(e == -1 && k.calls == 0, "minimum on [-1e308, 1e308]: refused before any call (%d, %ld calls)", e, k.calls);
        volatile double a = 1e308, b = 1.5e308;
        k = mk(bowlbig);
        e = mk_min_brent(callf, &k, a, b, NULL, &r);
        CHECK(e == 0 && fabs(r.x / (1.25 * 0x1p1023) - 1) <= 1e-7 && k.lo >= a && k.hi <= b, "minimum on [1e308, 1.5e308] (a + b past the largest double): %d, %.17g for %.17g", e, r.x, 1.25 * 0x1p1023);
        k = mk(negx);
        e = mk_min_brent(callf, &k, a, b, NULL, &r);
        CHECK(e == 0 && k.hi <= b && b - r.x <= 4 * 0x1p-26 * b, "-x on [1e308, 1.5e308]: the end b, every call inside (%d, %.17g)", e, r.x);
    }
    return wrong;
}
