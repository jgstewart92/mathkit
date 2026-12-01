/* A signed distance in the integer grid's units. Positive distances grow the
   filled set, negative distances erode it. On each filled-left boundary a
   one-sided rectangle sweeps each edge. At an exposed turn, the shifted lines
   meet at a miter, a circular arc, or a square cut tangent to the arc at its
   bisector. The exact overlay adds or subtracts the union of those pieces.
   Disappearing holes, narrow bridges and complete erosion need no special case.
   A round join uses equal chords of sagitta <= arc_tolerance before its
   construction vertices are rounded to the input grid (<= sqrt(1/2) grid
   units in exact arithmetic). For a nonzero offset this also projects any
   fractional vertices introduced by simplification. The band and its base
   share these endpoints, so rounding a crossing cannot open a seam. Supply
   a finer caller scale when a subgrid feature must survive projection.
   Binary64 computes directions and displacements relative to the exact vertex;
   a large translation does not consume their precision. Miters are unbounded.
   Offset intersections can have rational coordinates. Zero distance returns
   the exact simplified input. Initialize out with {0}, and release it with
   mk_poly2_result_free. Returns 0 on success or -1 for invalid input, a
   construction point outside int64, an unrepresentable count or no memory. */
#ifndef MK_POLY2_OFFSET_H
#define MK_POLY2_OFFSET_H

#include "mk_poly2_bool.h"

typedef enum { MK_POLY2_MITER, MK_POLY2_ROUND, MK_POLY2_SQUARE } mk_poly2_join;

typedef struct {
    mk_poly2_i p;
    double fx, fy;                /* exact vertex minus its nearest grid point */
    double ux, uy, length;        /* outgoing unit tangent and homogeneous edge length */
    double angle, reach;          /* signed arc angle, or distance along a tangent */
    size_t cap;                   /* vertices in the corner polygon, including its center */
} mk_p2_off_vertex;

static inline int mk_p2_off_coord(int64_t base, double delta, int64_t *out)
{
    const uint64_t mid = UINT64_C(1) << 63;
    uint64_t pos = (uint64_t)base ^ mid;
    double step = floor(delta);
#if !defined(MK_MUTATE) || MK_MUTATE != 2229
    if (delta - step >= 0.5) step += 1.0;
#endif
    if (!(fabs(step) < 0x1p64)) return -1;
    uint64_t magnitude = (uint64_t)fabs(step);
    if (step < 0.0) {
        if (magnitude > pos) return -1;
        pos -= magnitude;
    } else {
#if defined(MK_MUTATE) && MK_MUTATE == 2231
        if (magnitude > UINT64_MAX - pos) { *out = INT64_MAX; return 0; }
#endif
        if (magnitude > UINT64_MAX - pos) return -1;
        pos += magnitude;
    }
    *out = pos < mid ? INT64_MIN + (int64_t)pos : (int64_t)(pos - mid);
    return 0;
}

static inline int mk_p2_off_point(const mk_p2_off_vertex *v, double dx, double dy, mk_poly2_i *out)
{
    return mk_p2_off_coord(v->p.x, v->fx + dx, &out->x) ||
           mk_p2_off_coord(v->p.y, v->fy + dy, &out->y);
}

static inline int mk_p2_off_frame(mk_poly2_q a, mk_poly2_q b, mk_p2_off_vertex *v)
{
    if (mk_poly2_snap(a, &v->p)) return -1;
    mk_poly2_z x = mk_p2_sub(a.x, mk_p2_mul(mk_p2_i(v->p.x), a.w));
    mk_poly2_z y = mk_p2_sub(a.y, mk_p2_mul(mk_p2_i(v->p.y), a.w));
    double den = mk_p2_double(a.w);
    v->fx = mk_p2_double(x) / den;
    v->fy = mk_p2_double(y) / den;
    double dx = mk_p2_double(mk_p2_cross(b.x, b.w, a.x, a.w));
    double dy = mk_p2_double(mk_p2_cross(b.y, b.w, a.y, a.w));
    v->length = hypot(dx, dy);
    if (!(v->length > 0.0)) return -1;
    v->ux = dx / v->length;
    v->uy = dy / v->length;
    v->cap = 0;
    return 0;
}

static inline int mk_p2_off_corner(const mk_poly2_q *p, size_t prev, size_t i, size_t next,
                                  mk_p2_off_vertex *v, double d, mk_poly2_join join, double tol)
{
    mk_poly2_z turn = mk_p2_det3(p[prev], p[i], p[next]);
    if (mk_p2_sgn(turn) != (d > 0.0 ? 1 : -1)) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 2227
    if (d < 0.0) return 0;
#endif
    double radius = fabs(d);
    double dot = v[prev].ux * v[i].ux + v[prev].uy * v[i].uy;
    /* The cross of the two homogeneous edge numerators is w_i times the
       homogeneous orientation. This retains very small angles near reversal. */
    double sine = fabs(mk_p2_double(turn)) * mk_p2_double(p[i].w) / (v[prev].length * v[i].length);
    double angle = atan2(sine, dot);
    v[i].angle = copysign(angle, d);
    if (join == MK_POLY2_MITER) {
        double half = dot >= 0.0 ? sine / (1.0 + dot) : (1.0 - dot) / sine;
#if defined(MK_MUTATE) && MK_MUTATE == 2232
        if (dot < 0.0) half = sine / fmax(0x1p-52, 1.0 + dot);
#endif
        v[i].reach = radius * half;
#if defined(MK_MUTATE) && MK_MUTATE == 2224
        v[i].reach = 0.0;
#endif
        v[i].cap = 4;
    } else if (join == MK_POLY2_SQUARE) {
        v[i].reach = radius * tan(0.25 * angle);
#if defined(MK_MUTATE) && MK_MUTATE == 2225
        v[i].reach = 0.0;
#endif
        v[i].cap = 5;
    } else {
        double count = 1.0;
        if (tol < radius) {
            double half_sine = sqrt(tol) / sqrt(radius) * 0.70710678118654752440;
            count = ceil(angle / (4.0 * asin(half_sine)));
        }
        if (!(count >= 1.0 && count < (double)(SIZE_MAX / sizeof(mk_poly2_i)))) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 2226
        count = 1.0;
#endif
        v[i].cap = (size_t)count + 2;
    }
    return 0;
}

static inline int mk_p2_off_cap(const mk_p2_off_vertex *v, const mk_p2_off_vertex *prev,
                               double d, mk_poly2_join join, mk_poly2_i *p)
{
    size_t last = v->cap - 1;
    double ax = d * prev->uy, ay = -d * prev->ux;
    double bx = d * v->uy, by = -d * v->ux;
    p[0] = v->p;
    if (mk_p2_off_point(v, ax, ay, p + 1) || mk_p2_off_point(v, bx, by, p + last)) return -1;
    if (join == MK_POLY2_ROUND) {
        for (size_t k = 2; k < last; ++k) {
            double a = v->angle * ((double)(k - 1) / (double)(last - 1));
            double c = cos(a), s = sin(a);
            if (mk_p2_off_point(v, ax*c - ay*s, ax*s + ay*c, p + k)) return -1;
        }
    } else {
        if (mk_p2_off_point(v, ax + v->reach*prev->ux, ay + v->reach*prev->uy, p + 2)) return -1;
        if (join == MK_POLY2_SQUARE &&
            mk_p2_off_point(v, bx - v->reach*v->ux, by - v->reach*v->uy, p + 3)) return -1;
    }
    return 0;
}

static inline void mk_p2_off_reverse(mk_poly2_i *p, size_t n)
{
    for (size_t i = 0; i < n/2; ++i) {
        mk_poly2_i t = p[i]; p[i] = p[n-1-i]; p[n-1-i] = t;
    }
}

static inline int mk_poly2_offset(mk_poly2_set a, mk_poly2_fill fill, double distance,
                                 mk_poly2_join join, double arc_tolerance, mk_poly2_result *out)
{
    if (!out || !isfinite(distance) || (join != MK_POLY2_MITER && join != MK_POLY2_SQUARE && join != MK_POLY2_ROUND))
        return -1;
    if (join == MK_POLY2_ROUND && distance != 0.0 &&
        (!(arc_tolerance > 0.0) || !isfinite(arc_tolerance))) return -1;
    if (distance == 0.0) {
#if defined(MK_MUTATE) && MK_MUTATE == 2230
        return -1;
#else
        return mk_poly2_simplify(a, fill, out);
#endif
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2228
    fill = MK_POLY2_NONZERO;
#endif
    int status = -1;
    mk_poly2_result boundary = {0};
    mk_p2_off_vertex *v = NULL;
    mk_poly2_i *points = NULL;
    size_t *ends = NULL;
    if (mk_poly2_simplify(a, fill, &boundary)) return -1;
    if (!boundary.n) { mk_poly2_result_free(out); *out = boundary; return 0; }
    if (boundary.n > SIZE_MAX/sizeof(*v) || boundary.n > SIZE_MAX/4) goto done;
    v = malloc(boundary.n * sizeof(*v));
    if (!v) goto done;
    size_t count = 4*boundary.n, rings = boundary.n;
    for (size_t r = 0, first = 0; r < boundary.nr; ++r) {
        size_t end = boundary.end[r];
        for (size_t i = first; i < end; ++i) {
            size_t next = i+1 == end ? first : i+1;
            if (mk_p2_off_frame(boundary.p[i], boundary.p[next], v + i)) goto done;
        }
        for (size_t i = first; i < end; ++i) {
            size_t prev = i == first ? end-1 : i-1, next = i+1 == end ? first : i+1;
            if (mk_p2_off_corner(boundary.p, prev, i, next, v, distance, join, arc_tolerance)) goto done;
            if (v[i].cap > SIZE_MAX-count) goto done;
            count += v[i].cap;
            if (v[i].cap) ++rings;
        }
        first = end;
    }
    if (boundary.n > SIZE_MAX-count || count+boundary.n > SIZE_MAX/sizeof(*points) ||
        rings > SIZE_MAX/sizeof(*ends)) goto done;
    points = malloc((count+boundary.n) * sizeof(*points));
    ends = malloc(rings * sizeof(*ends));
    if (!points || !ends) goto done;
    size_t n = 0, nr = 0;
    for (size_t r = 0, first = 0; r < boundary.nr; ++r) {
        size_t end = boundary.end[r];
        for (size_t i = first; i < end; ++i) {
            size_t prev = i == first ? end-1 : i-1, next = i+1 == end ? first : i+1;
            double dx = distance * v[i].uy, dy = -distance * v[i].ux;
            points[count+i] = v[i].p;
            points[n] = v[i].p;
            points[n+3] = v[next].p;
            if (mk_p2_off_point(v+i, dx, dy, points+n+1) ||
                mk_p2_off_point(v+next, dx, dy, points+n+2)) goto done;
            if (distance < 0.0) mk_p2_off_reverse(points+n, 4);
            n += 4; ends[nr++] = n;
            if (v[i].cap) {
                if (mk_p2_off_cap(v+i, v+prev, distance, join, points+n)) goto done;
                if (distance < 0.0) mk_p2_off_reverse(points+n, v[i].cap);
                n += v[i].cap; ends[nr++] = n;
            }
        }
        first = end;
    }
    mk_poly2_op op = distance > 0.0 ? MK_POLY2_UNION : MK_POLY2_DIFFERENCE;
#if defined(MK_MUTATE) && MK_MUTATE == 2222
    if (distance > 0.0) op = MK_POLY2_INTERSECTION;
#elif defined(MK_MUTATE) && MK_MUTATE == 2223
    if (distance < 0.0) op = MK_POLY2_UNION;
#endif
    mk_poly2_set band = {points,n,ends,nr};
#if defined(MK_MUTATE) && MK_MUTATE == 2219
    status = mk_p2_boolean_fills_(a, band, fill, MK_POLY2_NONZERO, op, out);
#else
    mk_poly2_set base = {points+count,boundary.n,boundary.end,boundary.nr};
    status = mk_poly2_boolean(base, band, MK_POLY2_NONZERO, op, out);
#endif
done:
    free(ends); free(points); free(v);
    mk_poly2_result_free(&boundary);
    return status;
}
#endif
