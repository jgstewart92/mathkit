/* mathkit: the convex hull of points in the plane, and a point's signed distance from it. Header only, C23.
   - mk_orient2(a, b, c): the sign of (b - a) x (c - a), 1 when a, b, c turn counter-clockwise, -1 clockwise, 0 when
     they lie on one line. Exact: the sign of the determinant of the doubles as given, not of a rounded one, whenever
     every coordinate is 0 or of magnitude between 2^-480 and 2^500 (about 3e-145 to 3e150). It computes the
     determinant once in floating point and returns its sign when that is clear of a bound on its rounding error
     (Shewchuk 1997's first filter, with 4 eps for the 3 eps of Shewchuk's bound and a floor against underflow); only near
     a line does it form the determinant exactly, as twelve products of coordinates (each split exactly by fma)
     summed into a nonoverlapping expansion (Shewchuk's Grow-Expansion), whose largest part carries the sign.
     A coordinate difference that is exactly zero settles a product's sign without either.
   - mk_hull2: Andrew's monotone chain (Andrew 1979) on the points sorted by x, then y, then index, with mk_orient2
     as its only test, so the hull is exactly that of the points given: its corners in counter-clockwise order from
     the lowest of the leftmost points, every corner a strict turn (points on an edge are left out), each corner the
     smallest index among points at that place. *nlow, when asked, is how many corners the lower chain has: h[0] to
     h[*nlow - 1] run under the points from the lowest leftmost point to the highest rightmost one, and the rest
     back over them. Points all at one place give one corner, points on one line its two ends.
   - mk_hull2_perimeter: the sum of the hull's edge lengths in the order of h, the closing edge last (two corners:
     twice their distance). mk_hull2_dist: the signed distance from q to the hull's boundary, negative inside, 0 on
     the boundary, positive outside (the boundary is the whole hull for one or two corners); the side by mk_orient2,
     so exact, the magnitude the least distance to an edge, each measured from that edge's nearer end (to a few
     units in the last place of the largest coordinate; a point off the boundary whose distance rounds to 0 gets
     2^-1074, so its sign still tells its side).
   Points are flat arrays, point i at P[2 i] (x), P[2 i + 1] (y); a hull is an array of point indices. Units are the
   caller's. mk_hull2 takes O(n log n) time and 24 n + 4 (2 n + 1) bytes of scratch, freed before it returns. Serial;
   nothing is kept between calls. mk_hull2 returns the corner count, or -1 for a bad argument, a coordinate that is
   not finite or past 2^500 in magnitude (where mk_orient2 could overflow), more than INT_MAX / 2 points, or no memory;
   the two others NaN for a bad argument (for mk_hull2_dist, q past 2^500 too). */
#ifndef MK_HULL2_H
#define MK_HULL2_H
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <limits.h>

/* the exact sign of t[0] + ... + t[n - 1], n at most 12: each term grown into a nonoverlapping expansion by two-sums,
   zero parts dropped; the largest part's sign is the sum's */
static inline int mk_xsign_(const double *t, int n)
{
    double e[12];
    int m = 0;
    for (int i = 0; i < n; i++) {
        double q = t[i];
        int k = 0;
        for (int j = 0; j < m; j++) {
            const double s = q + e[j], bv = s - q, av = s - bv, r = (q - av) + (e[j] - bv);
            q = s;
            if (r != 0) e[k++] = r;
        }
        if (q != 0) e[k++] = q;
        m = k;
    }
    return m ? (e[m - 1] > 0) - (e[m - 1] < 0) : 0;
}
/* the determinant exactly from the coordinates: (b - a) x (c - a) = ax by - ay bx + bx cy - by cx + cx ay - cy ax,
   each product a double and its fma remainder */
static inline int mk_orient2_exact_(const double *a, const double *b, const double *c)
{
    const double u[6] = {a[0], -a[1], b[0], -b[1], c[0], -c[1]}, v[6] = {b[1], b[0], c[1], c[0], a[1], a[0]};
    double t[12];
    for (int i = 0; i < 6; i++) {
        t[2 * i] = u[i] * v[i];
#if defined(MK_MUTATE) && MK_MUTATE == 762
        t[2 * i + 1] = 0; /* planted fault: the products' remainders dropped */
#else
        t[2 * i + 1] = fma(u[i], v[i], -t[2 * i]);
#endif
    }
    return mk_xsign_(t, 12);
}
static inline int mk_sgn_(double x) { return (x > 0) - (x < 0); }
/* 1 counter-clockwise, -1 clockwise, 0 on one line; exact for coordinates 0 or of magnitude in [2^-480, 2^500] */
static inline int mk_orient2(const double *a, const double *b, const double *c)
{
    const double acx = a[0] - c[0], bcy = b[1] - c[1], acy = a[1] - c[1], bcx = b[0] - c[0];
#if defined(MK_MUTATE) && MK_MUTATE == 760
    return mk_sgn_(acx * bcy - acy * bcx); /* planted fault: the rounded determinant's sign */
#endif
    /* a difference is 0 only when its coordinates are equal, and has their difference's sign */
    if (acx == 0 || bcy == 0) return -mk_sgn_(acy) * mk_sgn_(bcx);
    if (acy == 0 || bcx == 0) return mk_sgn_(acx) * mk_sgn_(bcy);
    const double l = acx * bcy, r = acy * bcx, det = l - r, s = fabs(l) + fabs(r);
#if defined(MK_MUTATE) && MK_MUTATE == 761
    if (fabs(det) > 0x1p-54 * s && s >= 0x1p-900) return det > 0 ? 1 : -1; /* planted fault: a bound under the error */
#else
    if (fabs(det) > 0x1p-51 * s && s >= 0x1p-900) return det > 0 ? 1 : -1;
#endif
    return mk_orient2_exact_(a, b, c);
}

typedef struct { double p[2]; int i; } mk_hull2_pt_;
static inline int mk_hull2_cmp_(const void *u, const void *v)
{
    const mk_hull2_pt_ *a = u, *b = v;
    if (a->p[0] != b->p[0]) return (a->p[0] > b->p[0]) - (a->p[0] < b->p[0]);
    if (a->p[1] != b->p[1]) return (a->p[1] > b->p[1]) - (a->p[1] < b->p[1]);
    return (a->i > b->i) - (a->i < b->i);
}
/* the hull of the n points P into h (room for n indices), counter-clockwise from the lowest leftmost point; *nlow (may
   be NULL) the lower chain's corner count. Returns the corner count, or -1 */
static inline int mk_hull2(const double *P, int n, int *h, int *nlow)
{
    if (n < 0 || n > INT_MAX / 2 || (n > 0 && (!P || !h))) return -1;
    for (int i = 0; i < 2 * n; i++)
#if defined(MK_MUTATE) && MK_MUTATE == 769
        if (!isfinite(P[i])) return -1; /* planted fault: coordinates past 2^500 taken */
#else
        if (!(fabs(P[i]) <= 0x1p500)) return -1; /* (false for NaN) */
#endif
    if (nlow) *nlow = 0;
    if (n == 0) return 0;
    mk_hull2_pt_ *s = malloc(sizeof *s * (size_t)n);
    int *st = malloc(sizeof *st * (2 * (size_t)n + 1)); /* each pass pushes at most n */
    if (!s || !st) { free(s), free(st); return -1; }
    for (int i = 0; i < n; i++) s[i] = (mk_hull2_pt_){{P[2 * (size_t)i], P[2 * (size_t)i + 1]}, i};
    qsort(s, (size_t)n, sizeof *s, mk_hull2_cmp_);
    int m = 0; /* repeated points: the first, the smallest index, kept */
    for (int i = 0; i < n; i++)
#if defined(MK_MUTATE) && MK_MUTATE == 764
        s[m++] = s[i]; /* planted fault: repeated points kept */
#else
        if (!m || s[i].p[0] != s[m - 1].p[0] || s[i].p[1] != s[m - 1].p[1]) s[m++] = s[i];
#endif
    int k = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 763
#define MK_HULL2_POP_(o) ((o) < 0) /* planted fault: points on an edge kept */
#else
#define MK_HULL2_POP_(o) ((o) <= 0)
#endif
    for (int i = 0; i < m; i++) { /* the lower chain, left to right */
        while (k >= 2 && MK_HULL2_POP_(mk_orient2(s[st[k - 2]].p, s[st[k - 1]].p, s[i].p))) k--;
        st[k++] = i;
    }
    const int nl = k;
    for (int i = m - 2, t = k + 1; i >= 0; i--) { /* the upper chain, right to left, closing on the first point */
        while (k >= t && MK_HULL2_POP_(mk_orient2(s[st[k - 2]].p, s[st[k - 1]].p, s[i].p))) k--;
        if (i > 0) st[k++] = i;
    }
#undef MK_HULL2_POP_
    for (int j = 0; j < k; j++) h[j] = s[st[j]].i;
#if defined(MK_MUTATE) && MK_MUTATE == 765
    if (nlow) *nlow = nl > 1 ? nl - 1 : nl; /* planted fault: the lower chain one corner short */
#else
    if (nlow) *nlow = nl;
#endif
    free(s), free(st);
    return k;
}

/* the hull's perimeter: the edges in the order of h, the closing one last; NaN for nh < 0 */
static inline double mk_hull2_perimeter(const double *P, const int *h, int nh)
{
    if (nh < 0 || (nh > 0 && (!P || !h))) return (double)NAN;
    double s = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 768
    for (int i = 0; i + 1 < nh; i++) { /* planted fault: the closing edge left out */
#else
    for (int i = 0; i < nh; i++) {
#endif
        const double *a = P + 2 * (size_t)h[i], *b = P + 2 * (size_t)h[(i + 1) % nh];
        s += hypot(b[0] - a[0], b[1] - a[1]);
    }
    return s;
}

/* q's distance from segment ab, from the nearer end */
static inline double mk_hull2_seg_(const double *a, const double *b, const double *q)
{
    const double ex = b[0] - a[0], ey = b[1] - a[1];
    const double s = fmax(0, fmin(1, ((q[0] - a[0]) * ex + (q[1] - a[1]) * ey) / (ex * ex + ey * ey))); /* (0/0: 1) */
    return s <= 0.5 ? hypot(q[0] - a[0] - s * ex, q[1] - a[1] - s * ey) : hypot(q[0] - b[0] + (1 - s) * ex, q[1] - b[1] + (1 - s) * ey);
}
/* q's signed distance from the boundary of the hull h (nh corners of P, as mk_hull2 gives them): negative inside, 0 on
   the boundary, positive outside; NaN for nh < 1 or a coordinate of q not finite or past 2^500 */
static inline double mk_hull2_dist(const double *P, const int *h, int nh, const double *q)
{
    if (nh < 1 || !P || !h || !q || !(fabs(q[0]) <= 0x1p500) || !(fabs(q[1]) <= 0x1p500)) return (double)NAN;
    const double *p0 = P + 2 * (size_t)h[0];
    if (nh == 1) return hypot(q[0] - p0[0], q[1] - p0[1]);
    double d = (double)INFINITY;
    int out = 0, on = 0;
    for (int i = 0; i < nh; i++) {
        const double *a = P + 2 * (size_t)h[i], *b = P + 2 * (size_t)h[(i + 1) % nh];
        const int o = mk_orient2(a, b, q);
        out |= o < 0;
        on |= o == 0 && (nh > 2 || (fmin(a[0], b[0]) <= q[0] && q[0] <= fmax(a[0], b[0]) && fmin(a[1], b[1]) <= q[1] && q[1] <= fmax(a[1], b[1])));
#if defined(MK_MUTATE) && MK_MUTATE == 766
        { /* planted fault: the distance to the edge's line, not to the edge */
            const double ex = b[0] - a[0], ey = b[1] - a[1];
            d = fmin(d, fabs((q[0] - a[0]) * ey - (q[1] - a[1]) * ex) / hypot(ex, ey));
        }
#else
        d = fmin(d, mk_hull2_seg_(a, b, q));
#endif
    }
#if !(defined(MK_MUTATE) && MK_MUTATE == 845) /* planted fault 845: an off-boundary distance left to round to 0 */
    d = fmax(d, 0x1p-1074); /* off the boundary, never 0 */
#endif
    if (nh == 2) return on ? 0 : d;
#if defined(MK_MUTATE) && MK_MUTATE == 767
    return out ? d : on ? 0 : d; /* planted fault: no sign inside */
#else
    return out ? d : on ? 0 : -d;
#endif
}
#endif
