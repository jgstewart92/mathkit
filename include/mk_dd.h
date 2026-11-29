/* mathkit: double-double arithmetic. A value is held as the unevaluated sum hi + lo of two doubles, normalized: hi is
   the value rounded to nearest and |lo| is at most half an ulp of hi, so about 106 significant bits. hi alone is the
   value as a double. (x, 0) is the pair of a double x.

   Error-free transforms, each returning (s, e) or (p, e) as an mk_dd:
     mk_two_sum(a, b)       s = fl(a + b) and s + e = a + b exactly, whatever the sizes of a and b (Knuth; 6
                            operations)
     mk_fast_two_sum(a, b)  the same in 3 operations, where a = 0 or |a| >= |b| (Dekker 1971); elsewhere e can be wrong
     mk_two_prod(a, b)      p = fl(a b) and p + e = a b exactly, e = fma(a, b, -p), where |a b| >= 2^-969 or a b = 0
   They are exact unless s or p overflows, or (mk_two_sum) a or b is within an ulp of the largest double, where an
   intermediate difference can overflow and e is NaN; under 2^-969 the product's e is a rounded subnormal.

   Arithmetic on normalized pairs; each result normalized. Relative error at most, u = 2^-53 (the bounds proved in the
   references, which leave out underflow and overflow):
     mk_dd_add(x, y), mk_dd_sub   3 u^2 / (1 - 4 u) < 3 u^2 + 13 u^3    AccurateDWPlusDW (Joldes, Muller and Popescu
                                                                         2017, Algorithm 6, Theorem 3.1; the bound is
                                                                         attained asymptotically: Muller and Rideau 2022)
     mk_dd_add_d(x, b)            2 u^2                                  DWPlusFP (2017, Algorithm 4, Theorem 2.2)
     mk_dd_mul(x, y)              (4 u^2 + u^3 / 2) / (1 + u)^2 < 4 u^2  DWTimesDW3 (2017, Algorithm 12; the bound of
                                                                         Muller and Rideau 2022, Theorem 2.8)
     mk_dd_mul_d(x, b)            2 u^2                                  DWTimesFP3 (2017, Algorithm 9, Theorem 4.3)
     mk_dd_div(x, y)              15 u^2 + 56 u^3                        DWDivDW2 (2017, Algorithm 17, Theorem 7.1)
     mk_dd_div_d(x, b)            3 u^2                                  DWDivFP3 (2017, Algorithm 15, Theorem 6.2)
     mk_dd_sqrt(x)                25/8 u^2, for x >= 2^-968              SQRTDWtoDW (Lefevre, Louvet, Muller, Picot and
                                                                         Rideau 2023, Algorithm 8, Theorem 3.6)
   MEASURED against MPFR at 2400 bits (gawk -M) on 140,008 cases, the papers' hard cases and 20,000 random pairs an
   operation over 2^-300 to 2^300 of both signs (a third of the sums near cancellation; test/data/dd_ref.txt holds 708
   of them): the largest errors 3.00, 2.00, 4.00 (3.998), 1.98, 8.47, 2.95 and 2.44 u^2 in the order above, each a
   hard case's but the root's. The products need an FMA that rounds once (C99's fma(); a software one is exact too).
   The bounds need no underflow: results over 2^-969, and over 2^-916 for mk_dd_mul, whose x.lo y.lo is subnormal
   below that (MEASURED 4.998 u^2 just over 2^-969); nor within an ulp of the largest double. A sum that underflows
   is exact, so mk_dd_add, mk_dd_sub and mk_dd_add_d keep their bounds at any size. The divisions first scale a
   dividend under 2^-969 (with a divisor under 2^900) and the divisor by 2^106, exactly: the quotient is the same and
   the remainder x - y q, about 2^-53 x, stays out of the subnormals (unscaled it lost 6.4e8 u^2 at x = 2^-1000).

   Zeros and non-finite values: when a result's head would be 0 or not finite (an infinite or NaN operand, an
   overflow, a division by zero), the result is (h, 0), h the plain double operation on the heads (x.hi + y.hi,
   x.hi * y.hi, x.hi / y.hi, sqrt(x.hi)): a zero signed, inf, -inf or NaN as IEEE arithmetic gives, and within an ulp
   of the largest double possibly the largest double itself. A negative argument of mk_dd_sqrt gives NaN.

   Accumulations, the values in index order:
     mk_dd_sum(x, n)     sum x[i], by mk_dd_add_d
     mk_dd_dot(x, y, n)  sum x[i] y[i], each product's mk_two_prod pair added by mk_dd_add
   The pair's error is at most c u^2 sum_k |S_k| to first order (S_k the exact partial sums, each step's bound; c = 2
   for the sum, 3 / (1 - 4 u) for the dot), and hi is that pair rounded to nearest: so where the bound is under half
   an ulp of the sum, hi is one of the two doubles next to it (faithful), and the nearest unless the exact sum lies
   within the bound of a midpoint between doubles (mk_dd_sum of 2^106, 2^53, 3 and -3 gives 2^106 + 2^54, the
   midpoint 2^106 + 2^53 rounded up). Against mk_rng.h's mk_sum (Neumaier), whose correction is a
   plain sum: on sums that cancel, mk_sum's double is correctly rounded to condition numbers sum |x_i| / |sum x_i| of
   about 1e15 and this one's to about 1e17 (MEASURED, n 1e4 and 1e6); past that both lose digits, this one 10 to 100
   times fewer. The dot product beats the same method on products (Ogita, Rump and Oishi's Dot2) alike. mk_red.h's
   pairwise tree does as well or better on long sums (its partials stay small) but returns a double; this pair keeps
   about 106 bits to go on with. mk_dd_sum costs about 3 times mk_sum a term, mk_dd_dot about 2.6 times Dot2.
   n <= 0 gives (0, 0); a NaN or infinite term gives what a plain sum gives.
   No state; no threads. Needs -ffp-contract=off (a fused a b + c in the transforms breaks their exactness). Header
   only, C23. */
#ifndef MK_DD_H
#define MK_DD_H
#include <math.h>

typedef struct { double hi, lo; } mk_dd;

/* s = fl(a + b), e = a + b - s exactly (Knuth's two-sum: any order of magnitude) */
static inline mk_dd mk_two_sum(double a, double b)
{
    const double s = a + b;
#if defined(MK_MUTATE) && MK_MUTATE == 780
    return (mk_dd){s, b - (s - a)}; /* planted fault: Dekker's form, wrong where |b| > |a| */
#else
    const double a1 = s - b, b1 = s - a1;
    return (mk_dd){s, (a - a1) + (b - b1)};
#endif
}
/* the same where a = 0 or |a| >= |b| (Dekker's fast two-sum) */
static inline mk_dd mk_fast_two_sum(double a, double b)
{
    const double s = a + b, z = s - a;
    return (mk_dd){s, b - z};
}
/* p = fl(a b), e = a b - p exactly where |a b| >= 2^-969 or a b = 0 */
static inline mk_dd mk_two_prod(double a, double b)
{
    const double p = a * b;
#if defined(MK_MUTATE) && MK_MUTATE == 781
    return (mk_dd){p, a * b - p}; /* planted fault: no fma (0 under -ffp-contract=off) */
#else
    return (mk_dd){p, fma(a, b, -p)};
#endif
}

/* the plain operation's (h, 0) where a result's head is 0 (its sign) or not finite */
static inline mk_dd mk_dd_fin_(mk_dd z, double h)
{
#if defined(MK_MUTATE) && MK_MUTATE == 787
    (void)h;
    return z; /* planted fault: no fallback (inf + 1 gives a NaN pair) */
#else
    return isfinite(z.hi) && z.hi != 0 ? z : (mk_dd){h, 0};
#endif
}

/* x + b, DWPlusFP: relative error 2 u^2 */
static inline mk_dd mk_dd_add_d(mk_dd x, double b)
{
    const mk_dd s = mk_two_sum(x.hi, b);
    const double v = x.lo + s.lo;
#if defined(MK_MUTATE) && MK_MUTATE == 786
    return mk_dd_fin_((mk_dd){s.hi, v}, x.hi + b); /* planted fault: not normalized */
#else
    return mk_dd_fin_(mk_fast_two_sum(s.hi, v), x.hi + b);
#endif
}
/* x + y, AccurateDWPlusDW: relative error 3 u^2 / (1 - 4 u) */
static inline mk_dd mk_dd_add(mk_dd x, mk_dd y)
{
    const mk_dd s = mk_two_sum(x.hi, y.hi);
#if defined(MK_MUTATE) && MK_MUTATE == 782
    const mk_dd z = mk_fast_two_sum(s.hi, s.lo + (x.lo + y.lo)); /* planted fault: the sloppy sum, no bound for x ~ -y */
#else
    const mk_dd t = mk_two_sum(x.lo, y.lo);
    const mk_dd v = mk_fast_two_sum(s.hi, s.lo + t.hi);
    const mk_dd z = mk_fast_two_sum(v.hi, t.lo + v.lo);
#endif
    return mk_dd_fin_(z, x.hi + y.hi);
}
static inline mk_dd mk_dd_neg(mk_dd x) { return (mk_dd){-x.hi, -x.lo}; }
/* x - y: the sum with y negated, exactly */
static inline mk_dd mk_dd_sub(mk_dd x, mk_dd y) { return mk_dd_add(x, mk_dd_neg(y)); }
/* x b, DWTimesFP3: relative error 2 u^2 */
static inline mk_dd mk_dd_mul_d(mk_dd x, double b)
{
    const mk_dd c = mk_two_prod(x.hi, b);
#if defined(MK_MUTATE) && MK_MUTATE == 788
    const double l = c.lo; /* planted fault: the low word's product left out */
#else
    const double l = fma(x.lo, b, c.lo);
#endif
    return mk_dd_fin_(mk_fast_two_sum(c.hi, l), x.hi * b);
}
/* x y, DWTimesDW3: relative error (4 u^2 + u^3 / 2) / (1 + u)^2 */
static inline mk_dd mk_dd_mul(mk_dd x, mk_dd y)
{
    const mk_dd c = mk_two_prod(x.hi, y.hi);
    const double t0 = x.lo * y.lo, t1 = fma(x.hi, y.lo, t0);
#if defined(MK_MUTATE) && MK_MUTATE == 783
    const double c2 = t1; /* planted fault: x.lo y.hi left out */
#else
    const double c2 = fma(x.lo, y.hi, t1);
#endif
    return mk_dd_fin_(mk_fast_two_sum(c.hi, c.lo + c2), x.hi * y.hi);
}
/* x b, DWTimesFP1: the product inside mk_dd_div, as its proof has it */
static inline mk_dd mk_dd_mul_d1_(mk_dd x, double b)
{
    const mk_dd c = mk_two_prod(x.hi, b);
    const double c2 = x.lo * b;
    const mk_dd t = mk_fast_two_sum(c.hi, c2);
    return mk_fast_two_sum(t.hi, t.lo + c.lo);
}
/* x / b, DWDivFP3: relative error 3 u^2 */
static inline mk_dd mk_dd_div_d(mk_dd x, double b)
{
#if !(defined(MK_MUTATE) && MK_MUTATE == 846) /* planted fault 846: a tiny dividend left unscaled */
    if (fabs(x.hi) < 0x1p-969 && fabs(b) < 0x1p900) x = (mk_dd){x.hi * 0x1p106, x.lo * 0x1p106}, b *= 0x1p106; /* remainder normal */
#endif
    const double th = x.hi / b;
    const mk_dd p = mk_two_prod(th, b);
    const double dh = x.hi - p.hi, dt = dh - p.lo; /* both exact */
#if defined(MK_MUTATE) && MK_MUTATE == 784
    const double d = dt; /* planted fault: the low word left out */
#else
    const double d = dt + x.lo;
#endif
    return mk_dd_fin_(mk_fast_two_sum(th, d / b), x.hi / b);
}
/* x / y, DWDivDW2: relative error 15 u^2 + 56 u^3 */
static inline mk_dd mk_dd_div(mk_dd x, mk_dd y)
{
#if !(defined(MK_MUTATE) && MK_MUTATE == 846) /* planted fault 846: a tiny dividend left unscaled */
    if (fabs(x.hi) < 0x1p-969 && fabs(y.hi) < 0x1p900) /* remainder normal: the same quotient of x and y times 2^106 */
        x = (mk_dd){x.hi * 0x1p106, x.lo * 0x1p106}, y = (mk_dd){y.hi * 0x1p106, y.lo * 0x1p106};
#endif
    const double th = x.hi / y.hi;
    const mk_dd r = mk_dd_mul_d1_(y, th);
    const double ph = x.hi - r.hi; /* exact */
#if defined(MK_MUTATE) && MK_MUTATE == 785
    const double dl = -r.lo; /* planted fault: x's low word left out */
#else
    const double dl = x.lo - r.lo;
#endif
    const double d = ph + dl;
    return mk_dd_fin_(mk_fast_two_sum(th, d / y.hi), x.hi / y.hi);
}
/* sqrt(x), SQRTDWtoDW: relative error 25/8 u^2 for x >= 2^-968 */
static inline mk_dd mk_dd_sqrt(mk_dd x)
{
    if (x.hi == 0) return (mk_dd){x.hi, 0};
    const double sh = sqrt(x.hi), r1 = fma(-sh, sh, x.hi);
#if defined(MK_MUTATE) && MK_MUTATE == 789
    const double r2 = r1; /* planted fault: the low word left out */
#else
    const double r2 = x.lo + r1;
#endif
    return mk_dd_fin_(mk_fast_two_sum(sh, r2 / (2 * sh)), sqrt(x.hi));
}

/* sum x[i] for i = 0 .. n - 1, in order */
static inline mk_dd mk_dd_sum(const double *x, long n)
{
    mk_dd s = {0, 0};
    for (long i = 0; i < n; i++) s = mk_dd_add_d(s, x[i]);
    return s;
}
/* sum x[i] y[i] for i = 0 .. n - 1, in order */
static inline mk_dd mk_dd_dot(const double *x, const double *y, long n)
{
    mk_dd s = {0, 0};
    for (long i = 0; i < n; i++) s = mk_dd_add(s, mk_two_prod(x[i], y[i]));
    return s;
}
#endif
