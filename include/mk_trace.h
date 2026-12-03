/* mathkit: lines and particles carried by a velocity given at the nodes of a regular grid, with a mask of the nodes that
   are not in the flow. mk_sdf_sample_fields interpolates the three components (trilinear), mk_rk4_step takes the steps.
   A point is in the flow when it lies in the grid's box (its faces included) and its nearest node is open. Both calls
   check that at the end of every step: a solid thinner than a step can be stepped over, so keep steps under h.
     mk_trace_line   one direction of a streamline from a seed, in steps of equal arc length along U/|U| (against it for a
                     negative step); it ends before a closed node or the box, where the speed falls below a limit, or at a
                     length or number of points
     mk_trace_carry  a point for a time T in the steady field dx/dt = U(x), each step at most one spacing of travel at the
                     speed where it begins, and shorter where the velocity changes faster than that: beside a point at rest
   Both are of order 4 in the step inside a cell. A trilinear field has kinks at cell faces, which cost an order there
   once the steps are much shorter than h. No state, no allocation, safe from any thread. Header only, C23. */
#ifndef MK_TRACE_H
#define MK_TRACE_H
#include "mk_ode.h"
#include "mk_sdf.h"

typedef struct {
    int n[3];                  /* nodes along each axis; node (i, j, k) at lo + h (i, j, k), index (k n1 + j) n0 + i */
    double lo[3], h;
    const float *u[3];         /* the velocity's components (the caller's) */
    const unsigned char *mask; /* a byte a node, 0 open, anything else closed (solid, or outside the flow); NULL: all open */
} mk_trace_grid;

enum {
    MK_TRACE_DONE,   /* carry: the whole time */
    MK_TRACE_CLOSED, /* the nearest node is closed */
    MK_TRACE_BOX,    /* out of the grid's box */
    MK_TRACE_LENGTH, /* line: max_length reached */
    MK_TRACE_SLOW,   /* line: under min_speed, or at rest */
    MK_TRACE_CAP,    /* line: cap points; carry: cap steps */
    MK_TRACE_BAD,    /* the velocity there, or within the next step, is not finite */
    MK_TRACE_INVALID = -1
};

static inline int mk_trace_ok_(const mk_trace_grid *g)
{
    return g && g->u[0] && g->u[1] && g->u[2] && g->n[0] > 0 && g->n[1] > 0 && g->n[2] > 0 && g->h > 0 && isfinite(g->h) &&
           isfinite(g->lo[0]) && isfinite(g->lo[1]) && isfinite(g->lo[2]);
}
static inline void mk_trace_velocity_(const mk_trace_grid *g, const double p[3], double u[3])
{
    const mk_sdf s = {.n = {g->n[0], g->n[1], g->n[2]}, .lo = {g->lo[0], g->lo[1], g->lo[2]}, .h = g->h};
    mk_sdf_sample_fields(&s, 3, g->u, p, u);
}
static inline int mk_trace_where_(const mk_trace_grid *g, const double p[3])
{
    size_t at[3];
    for (int a = 0; a < 3; a++) {
        if (!(p[a] >= g->lo[a] && p[a] <= g->lo[a] + (double)(g->n[a] - 1) * g->h)) return MK_TRACE_BOX;
#if defined(MK_MUTATE) && MK_MUTATE == 3201
        const double f = floor((p[a] - g->lo[a]) / g->h); /* planted fault: the cell's low corner for the nearest node */
#else
        const double f = round((p[a] - g->lo[a]) / g->h);
#endif
        at[a] = f > g->n[a] - 1 ? (size_t)g->n[a] - 1 : (size_t)f;
    }
    int closed = g->mask && g->mask[at[0] + (size_t)g->n[0] * (at[1] + (size_t)g->n[1] * at[2])];
#if defined(MK_MUTATE) && MK_MUTATE == 3202
    closed = 0; /* planted fault: the mask ignored */
#endif
    return closed ? MK_TRACE_CLOSED : MK_TRACE_DONE;
}
/* Where p stands: MK_TRACE_DONE in the flow, MK_TRACE_CLOSED, MK_TRACE_BOX (NaN too) or MK_TRACE_INVALID. */
static inline int mk_trace_where(const mk_trace_grid *g, const double p[3])
{
    return mk_trace_ok_(g) && p ? mk_trace_where_(g, p) : MK_TRACE_INVALID;
}
/* a step whose stages met a velocity that is not finite */
static inline int mk_trace_lost_(const double y[3])
{
#if defined(MK_MUTATE) && MK_MUTATE == 3208
    return 0 * (y[0] > 0); /* planted fault: the lost position passed on as one out of the box */
#else
    return !isfinite(y[0]) || !isfinite(y[1]) || !isfinite(y[2]);
#endif
}
static inline double mk_trace_speed_(const double u[3]) { return sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]); }

static inline void mk_trace_unit_(double t, const double *y, double *dy, void *ctx)
{
    (void)t;
    double u[3];
    mk_trace_velocity_((const mk_trace_grid *)ctx, y, u);
    const double s = mk_trace_speed_(u);
    for (int a = 0; a < 3; a++) dy[a] = s == 0 ? 0 : u[a] / s; /* NaN where the velocity is not finite */
}
static inline void mk_trace_rate_(double t, const double *y, double *dy, void *ctx)
{
    (void)t;
    mk_trace_velocity_((const mk_trace_grid *)ctx, y, dy);
}

/* One direction of the streamline from seed in steps of |step| of arc length, along the flow (step > 0) or against it.
   Writes the seed and each point after it, at most cap, to xyz[3 cap] and their speeds to speed[cap]; returns how many
   and sets *stop to why it ended. The first point past a closed node's nearest half cell, or past the box, is not written;
   a line that reaches max_length is up to one step longer. 0 points when the seed is not in the flow (*stop says which).
   -1 with nothing written: a missing array, a grid without nodes or spacing, step zero or not finite, max_length or
   min_speed negative or NaN, cap under 1. */
static inline int mk_trace_line(const mk_trace_grid *g, const double seed[3], double step, double max_length, double min_speed,
                                double *xyz, float *speed, int cap, int *stop)
{
    if (!mk_trace_ok_(g) || !seed || !xyz || !speed || !stop || cap < 1 || !isfinite(step) || step == 0 || !(max_length >= 0) ||
        !(min_speed >= 0)) return -1;
    double y[3] = {seed[0], seed[1], seed[2]}, u[3], work[MK_RK4_WORK(3)], length = 0;
    int n = 0;
    for (;;) {
        *stop = n && mk_trace_lost_(y) ? MK_TRACE_BAD : mk_trace_where_(g, y);
        if (*stop != MK_TRACE_DONE) break;
        mk_trace_velocity_(g, y, u);
        const double s = mk_trace_speed_(u);
        for (int a = 0; a < 3; a++) xyz[3 * (size_t)n + (size_t)a] = y[a];
        speed[n++] = (float)s;
#if defined(MK_MUTATE) && MK_MUTATE == 3203
        if (s < min_speed) { *stop = MK_TRACE_SLOW; break; } /* planted fault: no line ends at a point at rest */
#else
        if (!isfinite(s)) { *stop = MK_TRACE_BAD; break; }
        if (s < min_speed || s == 0) { *stop = MK_TRACE_SLOW; break; }
#endif
        if (length >= max_length) { *stop = MK_TRACE_LENGTH; break; }
        if (n == cap) { *stop = MK_TRACE_CAP; break; }
#if defined(MK_MUTATE) && MK_MUTATE == 3204
        (void)work;
        for (int a = 0; a < 3; a++) y[a] += step * u[a] / s; /* planted fault: a forward Euler step */
#else
        mk_rk4_step(mk_trace_unit_, (void *)(uintptr_t)g, 3, 0, y, step, work);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3205
        length += step; /* planted fault: an upstream line never reaches its length */
#else
        length += fabs(step);
#endif
    }
    return n;
}

/* what sets a particle's step at p, where its speed is s > 0: s, or the spread of the velocity over the eight nodes round p
   if that is larger (beside a point at rest the speed grows from next to nothing within one cell) */
static inline double mk_trace_pace_(const mk_trace_grid *g, const double p[3], double s)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3300
    return s; /* planted fault: the speed alone */
#endif
    const mk_sdf f = {.n = {g->n[0], g->n[1], g->n[2]}, .lo = {g->lo[0], g->lo[1], g->lo[2]}, .h = g->h};
    size_t at[8];
    double w[8], d[3];
    if (!mk_sdf_cell_(&f, p, at, w)) return s;
    for (int a = 0; a < 3; a++) {
        double lo = (double)INFINITY, hi = -(double)INFINITY;
        for (int q = 0; q < 8; q++) {
            const double v = (double)g->u[a][at[q]];
            if (isfinite(v)) lo = fmin(lo, v), hi = fmax(hi, v);
        }
        d[a] = hi > lo ? hi - lo : 0;
    }
    return fmax(s, mk_trace_speed_(d));
}
/* Carry x[3] for a time T >= 0 in steps of at most h / s, s the speed where a step begins or, if larger, the spread of the
   velocity over the eight nodes round it, at most cap of them. x holds where it got to: the point at T, or the first one out of the flow (MK_TRACE_CLOSED, MK_TRACE_BOX), or
   where the steps ran out (MK_TRACE_CAP) or the next step met a velocity that is not finite
   (MK_TRACE_BAD). *t (NULL: not wanted) gets the
   time that took. MK_TRACE_INVALID, nothing written, for a missing array, a bad grid, T negative or not finite, cap under
   1. A point that starts out of the flow stays there, *t 0. */
static inline int mk_trace_carry(const mk_trace_grid *g, double x[3], double T, int cap, double *t)
{
    if (!mk_trace_ok_(g) || !x || !(T >= 0) || !isfinite(T) || cap < 1) return MK_TRACE_INVALID;
    double y[3] = {x[0], x[1], x[2]}, u[3], work[MK_RK4_WORK(3)], left = T;
    int why = mk_trace_where_(g, y);
    for (int k = 0; why == MK_TRACE_DONE && left > 0; k++) {
        if (k == cap) { why = MK_TRACE_CAP; break; }
        mk_trace_velocity_(g, y, u);
        const double s = mk_trace_speed_(u);
        if (!isfinite(s)) { why = MK_TRACE_BAD; break; }
        /* equal steps over what is left, so the last one is not a sliver */
        double steps = s > 0 ? ceil(left * mk_trace_pace_(g, y, s) / g->h) : 1;
#if defined(MK_MUTATE) && MK_MUTATE == 3206
        steps = 1; /* planted fault: the whole time in one step */
#endif
        const double dt = steps > 1 ? left / steps : left;
        const double from[3] = {y[0], y[1], y[2]};
        mk_rk4_step(mk_trace_rate_, (void *)(uintptr_t)g, 3, 0, y, dt, work);
        if (mk_trace_lost_(y)) { memcpy(y, from, sizeof y); why = MK_TRACE_BAD; break; }
        left = steps > 1 ? left - dt : 0;
        why = mk_trace_where_(g, y);
    }
    for (int a = 0; a < 3; a++) x[a] = y[a];
#if defined(MK_MUTATE) && MK_MUTATE == 3207
    if (t) *t = T; /* planted fault: the time asked for, not the time taken */
#else
    if (t) *t = T - left;
#endif
    return why;
}
#endif
