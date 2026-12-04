/* Per-axis grids for indexed LOD positions. See LOD_FORMAT.md for the wire layout.
   Use round-to-nearest binary64 arithmetic and compile with -ffp-contract=off. */
#ifndef MK_LOD_PRECISION_H
#define MK_LOD_PRECISION_H
#include "mk_dd.h"
#include <float.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

typedef struct { uint8_t bits[3], reserved[5]; double tolerance, measured; } mk_lod_precision;
_Static_assert(sizeof(mk_lod_precision) == 24 && offsetof(mk_lod_precision, tolerance) == 8 &&
               offsetof(mk_lod_precision, measured) == 16, "LOD precision wire layout");

static inline uint32_t mk_lod_precision_max_(unsigned bits)
{
    return UINT32_MAX >> (32-bits);
}

static inline size_t mk_lod_precision_stride_(const uint8_t bits[3])
{
    return (size_t)(bits[0] + bits[1] + bits[2] + 7)/8;
}

/* In exact arithmetic nearest rounding moves a point by at most half a cell on
   each axis. Split the longest remaining half-cell until the diagonal fits.
   The writer additionally measures the actual decoder on every input vertex. */
static inline int mk_lod_precision_bits_(mk_lod_precision *out, const double lo[3],
                                        const double hi[3], double tolerance)
{
    if (!out || !lo || !hi || !isfinite(tolerance) || tolerance <= 0) return -1;
    mk_lod_precision p = {.bits={16,16,16}, .tolerance=tolerance};
    double span[3], half[3], longest = 0;
    for (int k=0; k<3; ++k) {
        span[k] = hi[k]-lo[k];
        if (!(span[k] >= 0) || !isfinite(span[k])) return -1;
        longest = fmax(longest,span[k]);
    }
    int exponent;
    (void)frexp(longest,&exponent);
    double limit = scalbn(tolerance,-exponent);
    for (int k=0; k<3; ++k) {
        span[k] = scalbn(span[k],-exponent);
        half[k] = span[k]/(2.0*UINT16_MAX);
    }
    /* With the longest side in [1/2,1) its squared half-cell is normal at
       every width, including for a box with a subnormal extent. */
    while (sqrt(half[0]*half[0] + half[1]*half[1] + half[2]*half[2]) > limit) {
#if defined(MK_MUTATE) && MK_MUTATE == 3910
        break; /* keep the minimum widths regardless of the requested accuracy */
#endif
        int axis = -1;
        for (int k=0; k<3; ++k)
            if (p.bits[k] < 32 && half[k] > 0 && (axis < 0 || half[k] > half[axis])) axis = k;
        if (axis < 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 3911
            break; /* accept a grid even when all useful bits have been spent */
#else
            return -1;
#endif
        }
        ++p.bits[axis];
        half[axis] = span[axis]/(2.0*mk_lod_precision_max_(p.bits[axis]));
    }
    *out = p;
    return 0;
}

/* Codes occupy consecutive bits from the low bit of the first byte. Accumulate
   at most seven pending bits plus one 32-bit code. A refusal leaves wire alone. */
static inline int mk_lod_precision_encode_(const mk_lod_precision *p, const double lo[3],
                                          const double hi[3], const double xyz[3], unsigned char *wire)
{
    if (!p || !lo || !hi || !xyz || !wire) return -1;
    unsigned char bytes[12];
    uint64_t buffer = 0;
    unsigned live = 0, used = 0;
    for (int k=0; k<3; ++k) {
        unsigned bits = p->bits[k];
        if (bits < 16 || bits > 32 || !(lo[k] <= xyz[k] && xyz[k] <= hi[k]) ||
            !isfinite(hi[k]-lo[k])) return -1;
        uint32_t top = mk_lod_precision_max_(bits), code = 0;
        if (xyz[k] != lo[k]) {
            if (xyz[k] == hi[k]) code = top;
            else {
                double index = ((xyz[k]-lo[k])/(hi[k]-lo[k]))*(double)top;
#if defined(MK_MUTATE) && MK_MUTATE == 3913
                code = (uint32_t)floor(index);
#else
                code = (uint32_t)round(index);
#endif
            }
        }
#if defined(MK_MUTATE) && MK_MUTATE == 3912
        code &= UINT16_MAX; /* lose higher coordinate bits */
#endif
        buffer |= (uint64_t)code << live;
        live += bits;
        while (live >= 8) {
            bytes[used++] = (unsigned char)buffer;
            buffer >>= 8;
            live -= 8;
        }
    }
    if (live) bytes[used++] = (unsigned char)buffer;
    memcpy(wire,bytes,used);
    return 0;
}

/* p's widths have already been checked. Interpolate from the nearer endpoint;
   return endpoints directly even when one is tiny relative to the box width. */
static inline void mk_lod_precision_decode_(const mk_lod_precision *p, const double lo[3],
                                           const double hi[3], const unsigned char *wire, double xyz[3])
{
    uint64_t buffer = 0;
    unsigned live = 0;
    for (int k=0; k<3; ++k) {
        unsigned bits = p->bits[k];
        while (live < bits) {
            buffer |= (uint64_t)*wire++ << live;
            live += 8;
        }
        uint32_t top = mk_lod_precision_max_(bits), code = (uint32_t)buffer & top;
        buffer >>= bits;
        live -= bits;
        if (code == 0) xyz[k] = lo[k];
        else if (code == top) xyz[k] = hi[k];
        else if (code <= top/2) xyz[k] = lo[k] + ((double)code/(double)top)*(hi[k]-lo[k]);
        else xyz[k] = hi[k] - ((double)(top-code)/(double)top)*(hi[k]-lo[k]);
    }
}

/* An outward-rounded distance using binary64 throughout. A discarded positive
   residual advances the result by one binary64 step. Power-of-two scaling
   keeps the largest squared component in [1/4,1); a subnormal final result
   is rescaled back to check the one rounding that can occur there. */
static inline double mk_lod_precision_error_(const double a[3], const double b[3])
{
    double d[3], longest = 0;
    int nonzero = 0;
    for (int k=0; k<3; ++k) {
        double x = a[k], y = -b[k];
        mk_dd v = fabs(x) >= fabs(y) ? mk_fast_two_sum(x,y) : mk_fast_two_sum(y,x);
        d[k] = fabs(v.hi);
        if ((v.hi > 0 && v.lo > 0) || (v.hi < 0 && v.lo < 0)) d[k] = nextafter(d[k],HUGE_VAL);
        if (!isfinite(d[k])) return HUGE_VAL;
        longest = fmax(longest,d[k]);
        if (d[k] > 0) ++nonzero;
    }
    if (nonzero < 2) return longest;
#if defined(MK_MUTATE) && MK_MUTATE == 3914
    return longest; /* largest axis displacement in place of Euclidean distance */
#else
    int exponent;
    (void)frexp(longest,&exponent);
    double squares[3] = {0};
    for (int k=0; k<3; ++k) if (d[k] > 0) {
        double s = scalbn(d[k],-exponent);
        mk_dd v = mk_two_prod(s,s);
        /* Below 2^-969 the product's low word can itself underflow. One
           outward step also covers a component lost during scaling. */
        squares[k] = v.lo > 0 || v.hi < 0x1p-969 ? nextafter(v.hi,HUGE_VAL) : v.hi;
    }
    mk_dd xy = mk_two_sum(squares[0],squares[1]), xyz = mk_two_sum(xy.hi,squares[2]);
    /* The two residuals together have magnitude at most one ulp of xyz.hi:
       both additions sum nonnegative terms and the second head is >= the first. */
    double sum = xy.lo > -xyz.lo ? nextafter(xyz.hi,HUGE_VAL) : xyz.hi;
    double root = sqrt(sum);
    if (fma(root,root,-sum) < 0) root = nextafter(root,HUGE_VAL);
    double result = scalbn(root,exponent);
    if (result < DBL_MIN && scalbn(result,-exponent) < root) result = nextafter(result,HUGE_VAL);
    return result;
#endif
}
#endif
