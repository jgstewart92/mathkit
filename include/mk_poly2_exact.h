/* Integer rings use implicit closing edges and exclusive cumulative end indices.
   A constructed vertex (x,y,w) denotes (x/w,y/w), w > 0. Each signed integer
   has abs(n) little-endian base-2^32 digits. A grid crossing needs at most
   194 numerator and 129 denominator bits. The wider scratch also holds lifted
   determinants for the mesher. No coordinate is snapped by a predicate.
   mk_poly2_area2 returns the signed twice-area of one contour. Orientation is
   +1 for CCW, -1 for CW, 0 for zero signed area and -2 for bad arguments.
   mk_poly2_contains applies the fill to all rings, returning OUTSIDE, INSIDE,
   BOUNDARY (on a traced segment), or -1 for invalid input.
   mk_poly2_coord converts x (axis 0) or y (axis 1) to binary64 for display.
   mk_poly2_snap rounds to the nearest grid point, breaking ties toward +infinity.
   All units are the caller's. Initialize owned outputs with {0} and free them
   with their matching free function. */
#ifndef MK_POLY2_EXACT_H
#define MK_POLY2_EXACT_H

#include <stdint.h>
#include <stdlib.h>
#include <math.h>
/* The frozen hull header widens float NaN/infinity constants in its distance
   routines. With Clang's strict promotion warnings use the integer determinant
   below; when the caller already included the hull, its predicate is available. */
#if !defined(__clang__)
#include "mk_hull2.h"
#endif

enum { MK_P2_DIGITS = 48 };
typedef struct { int n; uint32_t d[MK_P2_DIGITS]; } mk_poly2_z;
typedef struct { int64_t x, y; } mk_poly2_i;
typedef struct { mk_poly2_z x, y, w; } mk_poly2_q;
typedef struct { const mk_poly2_i *p; size_t n; const size_t *end; size_t nr; } mk_poly2_set;
typedef struct { mk_poly2_q *p; size_t n; size_t *end; size_t nr; } mk_poly2_result;
typedef enum { MK_POLY2_EVEN_ODD, MK_POLY2_NONZERO } mk_poly2_fill;
typedef enum { MK_POLY2_UNION, MK_POLY2_INTERSECTION, MK_POLY2_DIFFERENCE, MK_POLY2_XOR } mk_poly2_op;
enum { MK_POLY2_OUTSIDE, MK_POLY2_INSIDE, MK_POLY2_BOUNDARY };

static inline mk_poly2_z mk_p2_bad(void) { return (mk_poly2_z){MK_P2_DIGITS + 1, {0}}; }
static inline int mk_p2_ok(mk_poly2_z a) { return a.n >= -MK_P2_DIGITS && a.n <= MK_P2_DIGITS; }
static inline int mk_p2_sgn(mk_poly2_z a) { return (a.n > 0) - (a.n < 0); }
static inline int mk_p2_len(mk_poly2_z a) { return a.n < 0 ? -a.n : a.n; }
static inline int mk_p2_valid_z(mk_poly2_z a)
{
    return mk_p2_ok(a) && (!a.n || a.d[mk_p2_len(a)-1] != 0);
}

static inline mk_poly2_z mk_p2_i(int64_t i)
{
    uint64_t u = i < 0 ? UINT64_C(0) - (uint64_t)i : (uint64_t)i;
    mk_poly2_z a = {0};
    a.d[0] = (uint32_t)u;
    a.d[1] = (uint32_t)(u >> 32);
    a.n = a.d[1] ? 2 : (u != 0);
    if (i < 0) a.n = -a.n;
    return a;
}

static inline mk_poly2_z mk_p2_neg(mk_poly2_z a)
{
    if (mk_p2_ok(a)) a.n = -a.n;
    return a;
}

static inline int mk_p2_magcmp(mk_poly2_z a, mk_poly2_z b)
{
    int na = mk_p2_len(a), nb = mk_p2_len(b);
    if (na != nb) return (na > nb) - (na < nb);
    for (int i = na; i-- > 0;)
        if (a.d[i] != b.d[i]) return (a.d[i] > b.d[i]) ? 1 : -1;
    return 0;
}

static inline int mk_p2_cmp(mk_poly2_z a, mk_poly2_z b)
{
    if (a.n != b.n) return (a.n > b.n) - (a.n < b.n);
    if (!mk_p2_ok(a)) return 0;
    return mk_p2_sgn(a) * mk_p2_magcmp(a, b);
}

static inline mk_poly2_z mk_p2_add(mk_poly2_z a, mk_poly2_z b)
{
    if (!mk_p2_ok(a) || !mk_p2_ok(b)) return mk_p2_bad();
    if (!a.n) return b;
    if (!b.n) return a;
    int sign = mk_p2_sgn(a), same = sign == mk_p2_sgn(b);
    if (mk_p2_magcmp(a, b) < 0) {
        mk_poly2_z t = a; a = b; b = t;
        sign = mk_p2_sgn(a);
    }
    int na = mk_p2_len(a), nb = mk_p2_len(b);
    uint64_t carry = 0;
    if (same) {
        for (int i = 0; i < nb || carry; i++) {
            if (i == na) {
                if (na == MK_P2_DIGITS) return mk_p2_bad();
                a.d[na++] = (uint32_t)carry;
                break;
            }
            uint64_t s = (uint64_t)a.d[i] + (i < nb ? b.d[i] : 0u) + carry;
            a.d[i] = (uint32_t)s;
            carry = s >> 32;
        }
    } else {
        for (int i = 0; i < nb || carry; i++) {
            uint64_t sub = (uint64_t)(i < nb ? b.d[i] : 0u) + carry;
            uint32_t old = a.d[i];
            a.d[i] = (uint32_t)((uint64_t)old - sub);
            carry = (uint64_t)old < sub;
        }
        while (na && !a.d[na-1]) na--;
    }
    a.n = sign * na;
    return a;
}

static inline mk_poly2_z mk_p2_sub(mk_poly2_z a, mk_poly2_z b) { return mk_p2_add(a, mk_p2_neg(b)); }

static inline mk_poly2_z mk_p2_mul(mk_poly2_z a, mk_poly2_z b)
{
    if (!mk_p2_ok(a) || !mk_p2_ok(b)) return mk_p2_bad();
    mk_poly2_z c = {0};
    if (!a.n || !b.n) return c;
    int na = mk_p2_len(a), nb = mk_p2_len(b);
    if (na + nb > MK_P2_DIGITS + 1) return mk_p2_bad();
    for (int i = 0; i < na; i++) {
        uint64_t carry = 0;
        for (int j = 0; j < nb; j++) {
            uint64_t p = (uint64_t)a.d[i] * b.d[j] + c.d[i+j] + carry;
            c.d[i+j] = (uint32_t)p;
            carry = p >> 32;
        }
        if (carry) {
            if (i + nb == MK_P2_DIGITS) return mk_p2_bad();
            c.d[i+nb] = (uint32_t)carry;
        }
    }
    int n = na + nb;
    if (n > MK_P2_DIGITS || !c.d[n-1]) n--;
    c.n = (a.n < 0) == (b.n < 0) ? n : -n;
    return c;
}

static inline int mk_p2_bits(mk_poly2_z a)
{
    if (!mk_p2_ok(a)) return MK_P2_DIGITS * 32 + 1;
    int n = mk_p2_len(a);
    if (!n) return 0;
    int bits = (n - 1) * 32;
    for (uint32_t u = a.d[n-1]; u; u >>= 1) bits++;
    return bits;
}

/* Nonnegative division. At each step a prefix equals q*b + r, 0 <= r < b. */
static inline mk_poly2_z mk_p2_divmod(mk_poly2_z a, mk_poly2_z b, mk_poly2_z *remainder)
{
    mk_poly2_z q = {0}, r = {0};
    if (!mk_p2_ok(a) || !mk_p2_ok(b) || a.n < 0 || b.n <= 0) {
        if (remainder) *remainder = mk_p2_bad();
        return mk_p2_bad();
    }
    if (b.n == 1) {
        uint64_t rem = 0;
        for (int i = a.n; i-- > 0;) {
            uint64_t u = (rem << 32) | a.d[i];
            q.d[i] = (uint32_t)(u / b.d[0]);
            rem = u % b.d[0];
        }
        q.n = a.n;
        r = mk_p2_i((int64_t)rem);
    } else if (mk_p2_magcmp(a, b) < 0) {
        r = a;
    } else {
        for (int k = mk_p2_bits(a); k-- > 0;) {
            uint32_t carry = (a.d[k/32] >> (k%32)) & 1u;
            for (int j = 0; j < r.n; j++) {
                uint32_t top = r.d[j] >> 31;
                r.d[j] = (r.d[j] << 1) | carry;
                carry = top;
            }
            if (carry) r.d[r.n++] = carry;
            if (mk_p2_magcmp(r, b) >= 0) {
                r = mk_p2_sub(r, b);
                q.d[k/32] |= UINT32_C(1) << (k%32);
            }
        }
        q.n = a.n;
    }
    while (q.n && !q.d[q.n-1]) q.n--;
    if (remainder) *remainder = r;
    return q;
}

static inline mk_poly2_z mk_p2_gcd(mk_poly2_z a, mk_poly2_z b)
{
    if (!mk_p2_ok(a) || !mk_p2_ok(b)) return mk_p2_bad();
    a.n = mk_p2_len(a); b.n = mk_p2_len(b);
    while (b.n) {
        mk_poly2_z r;
        (void)mk_p2_divmod(a, b, &r);
        a = b; b = r;
    }
    return a;
}

static inline mk_poly2_z mk_p2_divexact(mk_poly2_z a, mk_poly2_z b)
{
    int sign = mk_p2_sgn(a);
    if (!mk_p2_ok(a)) return mk_p2_bad();
    a.n = mk_p2_len(a);
    mk_poly2_z r, q = mk_p2_divmod(a, b, &r);
    if (r.n) return mk_p2_bad();
    q.n *= sign;
    return q;
}

static inline double mk_p2_double(mk_poly2_z a)
{
    if (!mk_p2_ok(a)) return (double)NAN;
    double x = 0;
    for (int i = mk_p2_len(a); i-- > 0;) x = x * 0x1p32 + a.d[i];
    return a.n < 0 ? -x : x;
}

static inline mk_poly2_z mk_p2_delta(int64_t a, int64_t b) { return mk_p2_sub(mk_p2_i(a), mk_p2_i(b)); }
static inline mk_poly2_z mk_p2_cross(mk_poly2_z ax, mk_poly2_z ay, mk_poly2_z bx, mk_poly2_z by)
{
    return mk_p2_sub(mk_p2_mul(ax, by), mk_p2_mul(ay, bx));
}

static inline mk_poly2_q mk_p2_qi(mk_poly2_i p)
{
    return (mk_poly2_q){mk_p2_i(p.x), mk_p2_i(p.y), mk_p2_i(1)};
}

static inline mk_poly2_q mk_p2_qreduce(mk_poly2_q a)
{
    if (a.w.n < 0) {
        a.x = mk_p2_neg(a.x); a.y = mk_p2_neg(a.y); a.w = mk_p2_neg(a.w);
    }
    if (a.w.n == 1 && a.w.d[0] == 1) return a;
    mk_poly2_z g = mk_p2_gcd(a.w, a.x);
    if (g.n != 1 || g.d[0] != 1) g = mk_p2_gcd(g, a.y);
    if (g.n > 1 || (g.n == 1 && g.d[0] > 1)) {
        a.x = mk_p2_divexact(a.x, g); a.y = mk_p2_divexact(a.y, g); a.w = mk_p2_divexact(a.w, g);
    }
    return a;
}

static inline int mk_p2_qcmp(mk_poly2_q a, mk_poly2_q b, int axis)
{
    mk_poly2_z x = axis ? a.y : a.x, y = axis ? b.y : b.x;
    if (!mk_p2_cmp(a.w, b.w)) return mk_p2_cmp(x, y);
    return mk_p2_cmp(mk_p2_mul(x, b.w), mk_p2_mul(y, a.w));
}

static inline double mk_p2_ratio(mk_poly2_z a, mk_poly2_z b)
{
    if (!mk_p2_valid_z(a) || !mk_p2_valid_z(b) || !b.n) return (double)NAN;
    int na = mk_p2_len(a), nb = mk_p2_len(b);
    int ka = na > 3 ? na-3 : 0, kb = nb > 3 ? nb-3 : 0;
    double x = 0, y = 0;
    for (int i = na; i-- > ka;) x = x * 0x1p32 + a.d[i];
    for (int i = nb; i-- > kb;) y = y * 0x1p32 + b.d[i];
    return ldexp((a.n < 0) == (b.n < 0) ? x/y : -x/y, 32*(ka-kb));
}

static inline double mk_poly2_coord(mk_poly2_q p, int axis)
{
    if (axis != 0 && axis != 1) return (double)NAN;
    return mk_p2_ratio(axis ? p.y : p.x, p.w);
}

static inline mk_poly2_z mk_p2_det3(mk_poly2_q a, mk_poly2_q b, mk_poly2_q c)
{
    mk_poly2_z dx = mk_p2_cross(b.x, b.w, c.x, c.w);
    mk_poly2_z dy = mk_p2_cross(b.y, b.w, c.y, c.w);
    mk_poly2_z xy = mk_p2_cross(b.x, b.y, c.x, c.y);
    return mk_p2_add(mk_p2_cross(a.x, a.y, dx, dy), mk_p2_mul(a.w, xy));
}

static inline int mk_p2_qort(mk_poly2_q a, mk_poly2_q b, mk_poly2_q c)
{
    return mk_p2_sgn(mk_p2_det3(a, b, c));
}

static inline int mk_p2_bounded(mk_poly2_i p, int64_t lim)
{
    return p.x >= -lim && p.x <= lim && p.y >= -lim && p.y <= lim;
}

static inline int mk_p2_iort(mk_poly2_i a, mk_poly2_i b, mk_poly2_i c)
{
    if (mk_p2_bounded(a, INT64_C(1)<<29) && mk_p2_bounded(b, INT64_C(1)<<29) &&
        mk_p2_bounded(c, INT64_C(1)<<29)) {
        int64_t d = (b.x-a.x)*(c.y-a.y) - (b.y-a.y)*(c.x-a.x);
        return (d > 0) - (d < 0);
    }
#ifdef MK_HULL2_H
    if (mk_p2_bounded(a, INT64_C(1)<<53) && mk_p2_bounded(b, INT64_C(1)<<53) &&
        mk_p2_bounded(c, INT64_C(1)<<53)) {
        double da[2] = {(double)a.x, (double)a.y}, db[2] = {(double)b.x, (double)b.y};
        double dc[2] = {(double)c.x, (double)c.y};
        return mk_orient2(da, db, dc);
    }
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2221
    double dx = (double)b.x - (double)a.x, dy = (double)b.y - (double)a.y;
    double d = dx * ((double)c.y-(double)a.y) - dy * ((double)c.x-(double)a.x);
    return (d>0) - (d<0);
#else
    return mk_p2_sgn(mk_p2_cross(mk_p2_delta(b.x,a.x), mk_p2_delta(b.y,a.y),
                                 mk_p2_delta(c.x,a.x), mk_p2_delta(c.y,a.y)));
#endif
}

static inline int mk_p2_valid(mk_poly2_set a)
{
    if ((a.n && !a.p) || (a.nr && !a.end) || a.n > SIZE_MAX/sizeof(*a.p) ||
        a.nr > SIZE_MAX/sizeof(*a.end)) return 0;
    size_t start = 0;
    for (size_t r = 0; r < a.nr; r++) {
        if (a.end[r] < start || a.end[r] > a.n) return 0;
        start = a.end[r];
    }
    return start == a.n;
}

static inline void mk_poly2_result_free(mk_poly2_result *out)
{
    if (out) {
        free(out->p); free(out->end);
        *out = (mk_poly2_result){0};
    }
}

static inline mk_poly2_z mk_poly2_area2(const mk_poly2_i *p, size_t n)
{
    mk_poly2_z a = {0};
    if (n > SIZE_MAX/sizeof(*p) || (n && !p)) return mk_p2_bad();
    for (size_t i = 1; i + 1 < n; i++)
        a = mk_p2_add(a, mk_p2_cross(mk_p2_delta(p[i].x, p[0].x), mk_p2_delta(p[i].y, p[0].y),
                                     mk_p2_delta(p[i+1].x, p[0].x), mk_p2_delta(p[i+1].y, p[0].y)));
#if defined(MK_MUTATE) && MK_MUTATE == 2200
    return mk_p2_neg(a);
#else
    return a;
#endif
}

static inline int mk_poly2_orientation(const mk_poly2_i *p, size_t n)
{
    mk_poly2_z a = mk_poly2_area2(p, n);
    return mk_p2_ok(a) ? mk_p2_sgn(a) : -2;
}

static inline int mk_poly2_contains(mk_poly2_set a, mk_poly2_fill fill, mk_poly2_i q)
{
    if (!mk_p2_valid(a) || (fill != MK_POLY2_EVEN_ODD && fill != MK_POLY2_NONZERO)) return -1;
    int64_t winding = 0;
    size_t start = 0;
    for (size_t r = 0; r < a.nr; start = a.end[r++]) {
        for (size_t i = start; i < a.end[r]; i++) {
            mk_poly2_i p = a.p[i], b = a.p[i+1==a.end[r] ? start : i+1];
            int side = mk_p2_iort(p,b,q);
            if (side == 0 && (q.x >= p.x || q.x >= b.x) && (q.x <= p.x || q.x <= b.x) &&
                (q.y >= p.y || q.y >= b.y) && (q.y <= p.y || q.y <= b.y)) {
#if defined(MK_MUTATE) && MK_MUTATE == 2201
                return MK_POLY2_INSIDE;
#else
                return MK_POLY2_BOUNDARY;
#endif
            }
            if (p.y <= q.y && q.y < b.y && side > 0) winding++;
            if (b.y <= q.y && q.y < p.y && side < 0) winding--;
        }
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2202
    (void)fill;
    return winding != 0;
#else
    return fill == MK_POLY2_EVEN_ODD ? winding % 2 != 0 : winding != 0;
#endif
}

static inline int mk_p2_round_axis(mk_poly2_z x, mk_poly2_z w, int64_t *out)
{
    if (!mk_p2_valid_z(x) || !mk_p2_valid_z(w) || w.n <= 0) return -1;
    int sign = mk_p2_sgn(x);
    x.n = mk_p2_len(x);
    mk_poly2_z r, q = mk_p2_divmod(x, w, &r);
    int half = mk_p2_cmp(r, mk_p2_sub(w, r));
#if defined(MK_MUTATE) && MK_MUTATE == 2203
    if (half >= 0) q = mk_p2_add(q, mk_p2_i(1));
#else
    if (half > 0 || (half == 0 && sign > 0)) q = mk_p2_add(q, mk_p2_i(1));
#endif
    if (q.n > 2) return -1;
    uint64_t u = (q.n ? q.d[0] : 0u) | (q.n == 2 ? (uint64_t)q.d[1] << 32 : 0u);
    uint64_t lim = (uint64_t)INT64_MAX + (sign < 0);
    if (u > lim) return -1;
    if (u == (UINT64_C(1)<<63)) *out = INT64_MIN;
    else *out = sign < 0 ? -(int64_t)u : (int64_t)u;
    return 0;
}

static inline int mk_poly2_snap(mk_poly2_q q, mk_poly2_i *out)
{
    mk_poly2_i i;
    if (!out || mk_p2_round_axis(q.x, q.w, &i.x) || mk_p2_round_axis(q.y, q.w, &i.y)) return -1;
    *out = i;
    return 0;
}

/* Signed twice-area of oriented rational rings as num/den, reduced. Returns
   -1 for invalid input or -2 when an intermediate exceeds the 1536-bit
   accumulator. Individual vertices of Boolean results fit exactly regardless
   of the denominators in the rest of the output. */
static inline int mk_poly2_result_area2(const mk_poly2_result *a, mk_poly2_z *num, mk_poly2_z *den)
{
    if (!a || !num || !den || num == den || (a->n && !a->p) || (a->nr && !a->end) ||
        a->n > SIZE_MAX/sizeof(*a->p) || a->nr > SIZE_MAX/sizeof(*a->end)) return -1;
    mk_poly2_z x = {0}, y = mk_p2_i(1);
    size_t start = 0;
    for (size_t r = 0; r < a->nr; start = a->end[r++]) {
        size_t stop = a->end[r];
        if (stop < start || stop > a->n) return -1;
        for (size_t i = start; i < stop; i++) {
            mk_poly2_q c = a->p[i];
            if (!mk_p2_valid_z(c.x) || !mk_p2_valid_z(c.y) || !mk_p2_valid_z(c.w) || c.w.n <= 0) return -1;
            if (i-start < 2) continue;
            mk_poly2_q b = a->p[i-1], v = a->p[start];
            mk_poly2_z n = mk_p2_det3(v,b,c), d = mk_p2_mul(v.w, mk_p2_mul(b.w,c.w));
            if (!mk_p2_ok(n) || !mk_p2_ok(d)) goto overflow;
            if (!n.n) continue;
            mk_poly2_z g = mk_p2_gcd(n,d);
            n = mk_p2_divexact(n,g); d = mk_p2_divexact(d,g);
            g = mk_p2_gcd(y,d);
            mk_poly2_z s = mk_p2_divexact(d,g), t = mk_p2_divexact(y,g);
            x = mk_p2_add(mk_p2_mul(x,s), mk_p2_mul(n,t));
            if (!mk_p2_ok(x)) goto overflow;
            /* Only the previous common denominator can still divide x. */
            g = mk_p2_gcd(x,g);
            x = mk_p2_divexact(x,g);
            y = mk_p2_mul(t, mk_p2_divexact(d,g));
            if (!mk_p2_ok(y)) goto overflow;
        }
    }
    if (start != a->n) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 2204
    y = mk_p2_i(1);
#endif
    *num = x; *den = y;
    return 0;
overflow:
#if defined(MK_MUTATE) && MK_MUTATE == 2220
    *num = mk_p2_i(0); *den = mk_p2_i(1);
    return 0;
#else
    return -2;
#endif
}
#endif
