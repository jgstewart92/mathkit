/* mk_raster2.h: 2-D path rasterizer: paths of lines and quadratic/cubic Beziers in, anti-aliased coverage out.
   
   Coverage is exact-area: every line adds its signed area and cover to the cells it crosses (one float per pixel,
   one accumulation buffer the size of the path's clipped box), a running sum along each row gives the winding
   number with fractional edge cells. Nonzero: min(1, |w|). Evenodd: |w| folded into a triangle wave of period 2.
   Both are exact where one edge crosses a pixel; where several edges meet in one pixel the area sum is used as is.
   No supersampling.
   
   Curves are flattened in device space to uniform-parameter chords, the count per curve from Wang's formula
   n = ceil(sqrt(d(d-1)/8 * M / tol)) (M the largest second difference of the control points), which bounds the
   distance from curve to polyline by tol (the test uses 0.1 px). At most 4096 chords a curve: past that count the
   distance can exceed tol.
   
   The stroker turns a path into closed polygons (one per segment, join and cap, all wound the same way) that are
   filled nonzero: miter / miter-clip / round / bevel joins, butt / round / square caps, miter limit, dashes with
   offset. It works in the path's own coordinates; a non-scaling stroke is made by transforming the path first. */
#ifndef MK_RASTER2_H
#define MK_RASTER2_H
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define MK_R2_PI 3.14159265358979323846

typedef struct { double a, b, c, d, e, f; } mk_r2_mat;     /* (x, y) -> (a x + c y + e, b x + d y + f) */

enum { MK_R2_MOVE, MK_R2_LINE, MK_R2_QUAD, MK_R2_CUBIC, MK_R2_CLOSE };
/* Build with mk_r2_move/line/quad/cubic/close on a {0} path; release with mk_r2_path_free. */
typedef struct {
    uint8_t *op; double *pt;      /* op[i]; points: MOVE/LINE 1, QUAD 2, CUBIC 3, CLOSE 0 (x, y pairs in pt) */
    size_t nop, npt, capop, cappt;
    int fail;                     /* set when an allocation failed */
} mk_r2_path;

enum { MK_R2_NONZERO, MK_R2_EVENODD };

/* Coverage over a pixel box of the canvas: a[(y - y0) * stride + (x - x0)] in 0..1. w == 0: nothing covered.
   mk_r2_fill(p, m, rule, cw, ch, tol, out): fill p mapped by m on a cw x ch canvas (pixel (x, y) covers
   [x, x+1) x [y, y+1)); tol is the flattening tolerance in device pixels. Returns 0, or -1 when out of memory.
   Release out with mk_r2_mask_free. mk_r2_mask_clip(m, clip) multiplies m by clip (same canvas). */
typedef struct { int x0, y0, w, h, stride; float *a; } mk_r2_mask;

enum { MK_R2_JOIN_MITER, MK_R2_JOIN_MITER_CLIP, MK_R2_JOIN_ROUND, MK_R2_JOIN_BEVEL };
enum { MK_R2_CAP_BUTT, MK_R2_CAP_ROUND, MK_R2_CAP_SQUARE };
/* mk_r2_stroke(p, st, tol, out): the outline of p's stroke appended to out as closed polygons in p's coordinates, to
   be filled MK_R2_NONZERO; tol in p's units. Returns 0, or -1 when out of memory. A subpath of one point (a drawing
   command of zero length) gets a dot for round caps and a square for square caps. */
typedef struct {
    double width, miter_limit;    /* miter_limit: miter length over stroke width (SVG stroke-miterlimit) */
    int join, cap;
    const double *dash; size_t ndash;   /* lengths in path units; odd counts are repeated (SVG); NULL or 0: solid */
    double dash_offset;
} mk_r2_stroke_style;
// ---- paths ----

static inline void mk_r2_path_free(mk_r2_path *p) { free(p->op); free(p->pt); *p = (mk_r2_path){0}; }
static inline void mk_r2_path_reset(mk_r2_path *p) { p->nop = p->npt = 0; p->fail = 0; }

static inline int mk_r2__grow(void **v, size_t *cap, size_t need, size_t el)
{
    if (need <= *cap) return 1;
    size_t c = *cap ? *cap : 16;
    while (c < need) c *= 2;
    void *n = realloc(*v, c * el);
    if (!n) return 0;
    *v = n; *cap = c;
    return 1;
}
static inline void mk_r2__add(mk_r2_path *p, int op, int k, const double *xy)
{
    if (p->fail) return;
    if (!mk_r2__grow((void **)&p->op, &p->capop, p->nop + 1, 1) || !mk_r2__grow((void **)&p->pt, &p->cappt, p->npt + 2 * k, sizeof(double))) {
        p->fail = 1;
        return;
    }
    p->op[p->nop++] = (uint8_t)op;
    for (int i = 0; i < 2 * k; i++) p->pt[p->npt++] = xy[i];
}
static inline void mk_r2_move(mk_r2_path *p, double x, double y) { mk_r2__add(p, MK_R2_MOVE, 1, (double[]){x, y}); }
static inline void mk_r2_line(mk_r2_path *p, double x, double y) { mk_r2__add(p, MK_R2_LINE, 1, (double[]){x, y}); }
static inline void mk_r2_quad(mk_r2_path *p, double x1, double y1, double x, double y) { mk_r2__add(p, MK_R2_QUAD, 2, (double[]){x1, y1, x, y}); }
static inline void mk_r2_cubic(mk_r2_path *p, double x1, double y1, double x2, double y2, double x, double y)
{
    mk_r2__add(p, MK_R2_CUBIC, 3, (double[]){x1, y1, x2, y2, x, y});
}
static inline void mk_r2_close(mk_r2_path *p) { mk_r2__add(p, MK_R2_CLOSE, 0, NULL); }

static inline void mk_r2__map(mk_r2_mat m, double x, double y, double *ox, double *oy)
{
    *ox = m.a * x + m.c * y + m.e;
    *oy = m.b * x + m.d * y + m.f;
}
static inline void mk_r2_transform(mk_r2_path *p, mk_r2_mat m)
{
    for (size_t i = 0; i + 1 < p->npt; i += 2) mk_r2__map(m, p->pt[i], p->pt[i + 1], &p->pt[i], &p->pt[i + 1]);
}
static inline int mk_r2__npts(int op) { return op == MK_R2_QUAD ? 2 : op == MK_R2_CUBIC ? 3 : op == MK_R2_CLOSE ? 0 : 1; }

static inline int mk_r2_bounds(const mk_r2_path *p, mk_r2_mat m, double b[4])
{
    if (!p->npt) return 0;
    b[0] = b[1] = (double)INFINITY; b[2] = b[3] = -(double)INFINITY;
    for (size_t i = 0; i + 1 < p->npt; i += 2) {
        double x, y;
        mk_r2__map(m, p->pt[i], p->pt[i + 1], &x, &y);
        b[0] = fmin(b[0], x); b[1] = fmin(b[1], y); b[2] = fmax(b[2], x); b[3] = fmax(b[3], y);
    }
    return isfinite(b[0]) && isfinite(b[1]) && isfinite(b[2]) && isfinite(b[3]);
}

static inline void mk_r2__ext(double b[4], double x, double y)
{
    b[0] = fmin(b[0], x); b[1] = fmin(b[1], y); b[2] = fmax(b[2], x); b[3] = fmax(b[3], y);
}
// extrema of one coordinate of a cubic p0..p3 (in device coordinates): roots of the derivative
static inline void mk_r2__cubic_roots(double p0, double p1, double p2, double p3, double t[2], int *nt)
{
    double a = -p0 + 3 * p1 - 3 * p2 + p3, bb = 2 * (p0 - 2 * p1 + p2), c = p1 - p0;
    *nt = 0;
    if (a == 0) {
        if (bb != 0) { double r = -c / bb; if (r > 0 && r < 1) t[(*nt)++] = r; }
        return;
    }
    double disc = bb * bb - 4 * a * c;
    if (disc < 0) return;
    // q has the sign of bb, so neither root cancels; a near 0 (a quadratic elevated to a cubic) leaves r2 = -c / bb
    double q = -0.5 * (bb + copysign(sqrt(disc), bb));
    double r1 = q / a, r2 = q != 0 ? c / q : r1;
    if (r1 > 0 && r1 < 1) t[(*nt)++] = r1;
    if (r2 > 0 && r2 < 1) t[(*nt)++] = r2;
}
static inline int mk_r2_tight_bounds(const mk_r2_path *p, mk_r2_mat m, double b[4])
{
    if (!p->nop) return 0;
    b[0] = b[1] = (double)INFINITY; b[2] = b[3] = -(double)INFINITY;
    double cx = 0, cy = 0, sx = 0, sy = 0;
    const double *q = p->pt;
    for (size_t i = 0; i < p->nop; i++) {
        int op = p->op[i];
        if (op == MK_R2_CLOSE) { cx = sx; cy = sy; continue; }
        double P[8] = {cx, cy};
        int k = mk_r2__npts(op);
        for (int j = 0; j < k; j++) mk_r2__map(m, q[2 * j], q[2 * j + 1], &P[2 + 2 * j], &P[3 + 2 * j]);
        q += 2 * k;
        if (op == MK_R2_MOVE) { sx = cx = P[2]; sy = cy = P[3]; mk_r2__ext(b, cx, cy); continue; }
        if (op == MK_R2_QUAD) {   // elevate to cubic
            double c1x = P[0] + 2. / 3 * (P[2] - P[0]), c1y = P[1] + 2. / 3 * (P[3] - P[1]);
            double c2x = P[4] + 2. / 3 * (P[2] - P[4]), c2y = P[5] + 2. / 3 * (P[3] - P[5]);
            P[6] = P[4]; P[7] = P[5]; P[2] = c1x; P[3] = c1y; P[4] = c2x; P[5] = c2y;
            k = 3;
        }
        if (k == 3) {
            for (int d = 0; d < 2; d++) {
                double t[2]; int nt;
#if defined(MK_MUTATE) && MK_MUTATE == 3999
                nt = 0; (void)t;
#else
                mk_r2__cubic_roots(P[d], P[2 + d], P[4 + d], P[6 + d], t, &nt);
#endif
                for (int j = 0; j < nt; j++) {
                    double u = t[j], v = 1 - u;
                    double x = v * v * v * P[0] + 3 * v * v * u * P[2] + 3 * v * u * u * P[4] + u * u * u * P[6];
                    double y = v * v * v * P[1] + 3 * v * v * u * P[3] + 3 * v * u * u * P[5] + u * u * u * P[7];
                    mk_r2__ext(b, x, y);
                }
            }
        }
        cx = P[2 * k]; cy = P[2 * k + 1];
        mk_r2__ext(b, cx, cy);
    }
    return isfinite(b[0]) && b[0] <= b[2];
}

// ---- flattening ----

typedef void (*mk_r2__line_fn)(void *u, double x, double y, int corner);   // corner: a vertex of the source path
static inline int mk_r2__wang(const double *P, int deg, double tol)
{
    double M = 0;
    for (int i = 0; i + 2 <= deg; i++) {
        double dx = P[2 * i] - 2 * P[2 * i + 2] + P[2 * i + 4], dy = P[2 * i + 1] - 2 * P[2 * i + 3] + P[2 * i + 5];
        M = fmax(M, hypot(dx, dy));
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3992
    double n = ceil(sqrt(deg * (deg - 1) / 32.0 * M / tol));
#else
    double n = ceil(sqrt(deg * (deg - 1) / 8.0 * M / tol));
#endif
    if (!(n >= 1)) n = 1;
    if (n > 4096) n = 4096;
    return (int)n;
}
// Calls begin(u, x, y) per subpath, lineto per vertex, end(u, closed) per subpath.
typedef struct {
    void (*begin)(void *u, double x, double y);
    mk_r2__line_fn to;
    void (*end)(void *u, int closed);
    void *u;
} mk_r2__flat_sink;
static inline void mk_r2__flatten(const mk_r2_path *p, mk_r2_mat m, double tol, const mk_r2__flat_sink *k)
{
    double cx = 0, cy = 0, sx = 0, sy = 0;
    int open = 0;
    const double *q = p->pt;
    for (size_t i = 0; i < p->nop; i++) {
        int op = p->op[i];
        int n = mk_r2__npts(op);
        double P[8] = {cx, cy};
        for (int j = 0; j < n; j++) mk_r2__map(m, q[2 * j], q[2 * j + 1], &P[2 + 2 * j], &P[3 + 2 * j]);
        q += 2 * n;
        if (op == MK_R2_MOVE) {
            if (open) k->end(k->u, 0);
            sx = cx = P[2]; sy = cy = P[3];
            k->begin(k->u, cx, cy);
            open = 1;
            continue;
        }
        if (!open) { k->begin(k->u, cx, cy); open = 1; sx = cx; sy = cy; }
        if (op == MK_R2_CLOSE) {
            k->end(k->u, 1);
            open = 0;
            cx = sx; cy = sy;
            continue;
        }
        if (op == MK_R2_LINE) k->to(k->u, P[2], P[3], 1);
        else {
            int deg = op == MK_R2_QUAD ? 2 : 3;
            int N = mk_r2__wang(P, deg, tol);
            for (int s = 1; s <= N; s++) {
                double t = (double)s / N, v = 1 - t, x, y;
                if (s == N) { x = P[2 * deg]; y = P[2 * deg + 1]; }
                else if (deg == 2) {
                    x = v * v * P[0] + 2 * v * t * P[2] + t * t * P[4];
                    y = v * v * P[1] + 2 * v * t * P[3] + t * t * P[5];
                } else {
                    x = v * v * v * P[0] + 3 * v * v * t * P[2] + 3 * v * t * t * P[4] + t * t * t * P[6];
                    y = v * v * v * P[1] + 3 * v * v * t * P[3] + 3 * v * t * t * P[5] + t * t * t * P[7];
                }
                k->to(k->u, x, y, s == N);
            }
        }
        cx = P[2 * n]; cy = P[2 * n + 1];
    }
    if (open) k->end(k->u, 0);
}

// ---- coverage accumulation ----

typedef struct { float *A; int stride, w, h; double x0, y0, cx, cy, sx, sy; } mk_r2__acc_t;

static inline void mk_r2__acc_line_in(mk_r2__acc_t *c, double x0, double y0, double x1, double y1)
{
    if (y0 == y1) return;
    double dir = 1;
    if (y0 > y1) { double t = x0; x0 = x1; x1 = t; t = y0; y0 = y1; y1 = t; dir = -1; }
    if (y1 <= 0 || y0 >= c->h) return;
    double dxdy = (x1 - x0) / (y1 - y0);
    double ys = fmax(y0, 0), ye = fmin(y1, c->h);
    double x = fmin(fmax(x0 + (ys - y0) * dxdy, 0), c->w);   // rounding can put it a hair outside [0, w]
    int iy0 = (int)floor(ys), iy1 = (int)ceil(ye);
    for (int y = iy0; y < iy1; y++) {
        double ya = fmax(y, ys), yb = fmin(y + 1.0, ye);
        double dy = yb - ya;
        double xn = x + dxdy * dy;
        if (y == iy1 - 1) xn = fmin(fmax(x0 + (ye - y0) * dxdy, 0), c->w);
        xn = fmin(fmax(xn, 0), c->w);
        double d = dy * dir;
        float *row = c->A + (size_t)y * c->stride;
        double xa = fmin(x, xn), xb = fmax(x, xn);
        int ia = (int)floor(xa), ib = (int)ceil(xb);
        if (ib <= ia + 1) {
            double xm = 0.5 * (x + xn) - ia;
#if defined(MK_MUTATE) && MK_MUTATE == 3991
            row[ia] += (float)d; (void)xm;
#else
            row[ia] += (float)(d - d * xm);
            row[ia + 1] += (float)(d * xm);
#endif
        } else {
            double s = 1 / (xb - xa);
            double xaf = xa - ia;
            double a0 = 0.5 * s * (1 - xaf) * (1 - xaf);
            double xbf = xb - ib + 1;
            double am = 0.5 * s * xbf * xbf;
            row[ia] += (float)(d * a0);
            if (ib == ia + 2) row[ia + 1] += (float)(d * (1 - a0 - am));
            else {
                double a1 = s * (1.5 - xaf);
                row[ia + 1] += (float)(d * (a1 - a0));
                float ds = (float)(d * s);
                for (int xi = ia + 2; xi < ib - 1; xi++) row[xi] += ds;
                double a2 = a1 + (ib - ia - 3) * s;
                row[ib - 1] += (float)(d * (1 - a2 - am));
            }
            row[ib] += (float)(d * am);
        }
        x = xn;
    }
}
// split at x = 0 and x = w so each piece is inside or folded onto a border
static inline void mk_r2__acc_line(mk_r2__acc_t *c, double x0, double y0, double x1, double y1)
{
    x0 -= c->x0; x1 -= c->x0; y0 -= c->y0; y1 -= c->y0;
    if (!(isfinite(x0) && isfinite(x1) && isfinite(y0) && isfinite(y1))) return;
    double xs[4] = {x0, 0, 0, x1}, ysp[4] = {y0, 0, 0, y1};
    double ts[2]; int nt = 0;
    double W = c->w;
    if (x0 != x1) {
        double t0 = (0 - x0) / (x1 - x0), t1 = (W - x0) / (x1 - x0);
#if defined(MK_MUTATE) && MK_MUTATE == 3997
        (void)t0;
#else
        if (t0 > 0 && t0 < 1) ts[nt++] = t0;
#endif
        if (t1 > 0 && t1 < 1) ts[nt++] = t1;
        if (nt == 2 && ts[0] > ts[1]) { double t = ts[0]; ts[0] = ts[1]; ts[1] = t; }
    }
    int k = 1;
    for (int i = 0; i < nt; i++, k++) { xs[k] = x0 + ts[i] * (x1 - x0); ysp[k] = y0 + ts[i] * (y1 - y0); }
    xs[k] = x1; ysp[k] = y1;
    for (int i = 0; i < k; i++)
        mk_r2__acc_line_in(c, fmin(fmax(xs[i], 0), W), ysp[i], fmin(fmax(xs[i + 1], 0), W), ysp[i + 1]);
}
static inline void mk_r2__acc_begin(void *u, double x, double y) { mk_r2__acc_t *c = u; c->cx = c->sx = x; c->cy = c->sy = y; }
static inline void mk_r2__acc_to(void *u, double x, double y, int corner)
{
    (void)corner;
    mk_r2__acc_t *c = u;
    mk_r2__acc_line(c, c->cx, c->cy, x, y);
    c->cx = x; c->cy = y;
}
static inline void mk_r2__acc_end(void *u, int closed)
{
    (void)closed;   // fills always close
    mk_r2__acc_t *c = u;
    mk_r2__acc_line(c, c->cx, c->cy, c->sx, c->sy);
}

static inline void mk_r2_mask_free(mk_r2_mask *m) { free(m->a); *m = (mk_r2_mask){0}; }

static inline int mk_r2_fill(const mk_r2_path *p, mk_r2_mat m, int rule, int cw, int ch, double tol, mk_r2_mask *out)
{
    *out = (mk_r2_mask){0};
    double b[4];
    if (!mk_r2_bounds(p, m, b)) return 0;
    int x0 = (int)fmax(floor(b[0]), 0), y0 = (int)fmax(floor(b[1]), 0);
    int x1 = (int)fmin(ceil(b[2]), cw), y1 = (int)fmin(ceil(b[3]), ch);
    if (b[0] > cw || b[1] > ch || b[2] < 0 || b[3] < 0) return 0;
    if (x1 <= x0 || y1 <= y0) {
        if (b[2] <= 0) return 0;   // wholly left: covers nothing inside
        if (x1 <= x0 && b[0] < 0 && x0 == 0 && y1 > y0) x1 = 1; else return 0;
    }
    int w = x1 - x0, h = y1 - y0, stride = w + 2;
    float *A = calloc((size_t)stride * h, sizeof *A);
    if (!A) return -1;
    mk_r2__acc_t c = {.A = A, .stride = stride, .w = w, .h = h, .x0 = x0, .y0 = y0};
    mk_r2__flat_sink k = {mk_r2__acc_begin, mk_r2__acc_to, mk_r2__acc_end, &c};
    mk_r2__flatten(p, m, tol, &k);
    for (int y = 0; y < h; y++) {
        float *row = A + (size_t)y * stride;
        double s = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3990
        if (rule == MK_R2_EVENODD && 0)
#else
        if (rule == MK_R2_EVENODD)
#endif
            for (int x = 0; x < w; x++) {
                s += (double)row[x];
                double v = fmod(fabs(s), 2.0);
                row[x] = (float)(v > 1 ? 2 - v : v);
            }
        else
            for (int x = 0; x < w; x++) {
                s += (double)row[x];
                double v = fabs(s);
                row[x] = (float)(v > 1 ? 1 : v);
            }
        row[w] = row[w + 1] = 0;
    }
    *out = (mk_r2_mask){x0, y0, w, h, stride, A};
    return 0;
}

static inline void mk_r2_mask_clip(mk_r2_mask *m, const mk_r2_mask *clip)
{
    if (!m->w) return;
    for (int y = 0; y < m->h; y++) {
        float *row = m->a + (size_t)y * m->stride;
        int cy = y + m->y0 - clip->y0;
        if (!clip->w || cy < 0 || cy >= clip->h) { memset(row, 0, sizeof *row * m->w); continue; }
        const float *cr = clip->a + (size_t)cy * clip->stride;
        for (int x = 0; x < m->w; x++) {
            int cx = x + m->x0 - clip->x0;
            row[x] *= (cx >= 0 && cx < clip->w) ? cr[cx] : 0.0f;
        }
    }
}

// ---- stroker ----

typedef struct { double x, y; int corner; } mk_r2__vtx;
typedef struct { mk_r2__vtx *v; size_t n, cap; int closed; } mk_r2__poly;
typedef struct { mk_r2__poly *p; size_t n, cap; int fail; } mk_r2__polys;

static inline void mk_r2__poly_push(mk_r2__polys *ps, double x, double y, int corner)
{
    if (ps->fail || !ps->n) return;
    mk_r2__poly *q = &ps->p[ps->n - 1];
    if (q->n && q->v[q->n - 1].x == x && q->v[q->n - 1].y == y) { q->v[q->n - 1].corner |= corner; return; }
    if (!mk_r2__grow((void **)&q->v, &q->cap, q->n + 1, sizeof *q->v)) { ps->fail = 1; return; }
    q->v[q->n++] = (mk_r2__vtx){x, y, corner};
}
static inline void mk_r2__pl_begin(void *u, double x, double y)
{
    mk_r2__polys *ps = u;
    if (ps->fail) return;
    if (!mk_r2__grow((void **)&ps->p, &ps->cap, ps->n + 1, sizeof *ps->p)) { ps->fail = 1; return; }
    ps->p[ps->n++] = (mk_r2__poly){0};
    mk_r2__poly_push(ps, x, y, 1);
}
static inline void mk_r2__pl_to(void *u, double x, double y, int corner) { mk_r2__poly_push(u, x, y, corner); }
static inline void mk_r2__pl_end(void *u, int closed)
{
    mk_r2__polys *ps = u;
    if (ps->fail || !ps->n) return;
    mk_r2__poly *q = &ps->p[ps->n - 1];
    q->closed = closed;
    if (closed && q->n > 1 && q->v[q->n - 1].x == q->v[0].x && q->v[q->n - 1].y == q->v[0].y) {
        q->v[0].corner |= q->v[q->n - 1].corner;
        q->n--;
    }
}
static inline void mk_r2__polys_free(mk_r2__polys *ps)
{
    for (size_t i = 0; i < ps->n; i++) free(ps->p[i].v);
    free(ps->p);
}

typedef struct { mk_r2_path *out; double hw, tol; const mk_r2_stroke_style *st; } mk_r2__stk;

// one closed polygon, wound positive (shoelace > 0 in path coordinates)
static inline void mk_r2__emit_poly(mk_r2__stk *s, const double *xy, int n)
{
    double a = 0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        a += xy[2 * i] * xy[2 * j + 1] - xy[2 * j] * xy[2 * i + 1];
    }
    if (a == 0 || !isfinite(a)) return;
    if (a > 0) {
        mk_r2_move(s->out, xy[0], xy[1]);
        for (int i = 1; i < n; i++) mk_r2_line(s->out, xy[2 * i], xy[2 * i + 1]);
    } else {
        mk_r2_move(s->out, xy[2 * n - 2], xy[2 * n - 1]);
        for (int i = n - 2; i >= 0; i--) mk_r2_line(s->out, xy[2 * i], xy[2 * i + 1]);
    }
    mk_r2_close(s->out);
}
static inline int mk_r2__arc_steps(mk_r2__stk *s, double ang)
{
    // chord sagitta r (1 - cos(da/2)) <= tol
    double r = s->hw, t = fmin(s->tol, r);
    double da = 2 * acos(fmax(-1.0, 1 - t / r));
    if (!(da > 1e-3)) da = 1e-3;
    int n = (int)ceil(fabs(ang) / da);
    return n < 1 ? 1 : n > 1024 ? 1024 : n;
}
// pie from angle a0 sweeping by da around (cx, cy), radius hw, with the centre as a vertex
static inline void mk_r2__emit_pie(mk_r2__stk *s, double cx, double cy, double a0, double da)
{
    int n = mk_r2__arc_steps(s, da);
    double *xy = malloc(sizeof *xy * 2 * (n + 2));
    if (!xy) { s->out->fail = 1; return; }
    xy[0] = cx; xy[1] = cy;
    for (int i = 0; i <= n; i++) {
        double a = a0 + da * i / n;
        xy[2 + 2 * i] = cx + s->hw * cos(a);
        xy[3 + 2 * i] = cy + s->hw * sin(a);
    }
    mk_r2__emit_poly(s, xy, n + 2);
    free(xy);
}
static inline void mk_r2__emit_circle(mk_r2__stk *s, double cx, double cy)
{
    int n = mk_r2__arc_steps(s, 2 * MK_R2_PI);
    if (n < 8) n = 8;
    double *xy = malloc(sizeof *xy * 2 * n);
    if (!xy) { s->out->fail = 1; return; }
    for (int i = 0; i < n; i++) {
        xy[2 * i] = cx + s->hw * cos(2 * MK_R2_PI * i / n);
        xy[2 * i + 1] = cy + s->hw * sin(2 * MK_R2_PI * i / n);
    }
    mk_r2__emit_poly(s, xy, n);
    free(xy);
}
static inline void mk_r2__emit_join(mk_r2__stk *s, mk_r2__vtx P, double d0x, double d0y, double d1x, double d1y, int join)
{
    double cr = d0x * d1y - d0y * d1x, dt = d0x * d1x + d0y * d1y;
    if (fabs(cr) < 1e-12 && dt > 0) return;   // straight on
    double hw = s->hw;
    double sg = cr > 0 ? -1 : 1;               // outer side along +n (n = (-dy, dx)) when sg = 1
    double ax = P.x + sg * -d0y * hw, ay = P.y + sg * d0x * hw;
    double bx = P.x + sg * -d1y * hw, by = P.y + sg * d1x * hw;
    if (join == MK_R2_JOIN_ROUND) {
        double a0 = atan2(ay - P.y, ax - P.x), a1 = atan2(by - P.y, bx - P.x);
        double da = a1 - a0;
        while (da > MK_R2_PI) da -= 2 * MK_R2_PI;
        while (da < -MK_R2_PI) da += 2 * MK_R2_PI;
        mk_r2__emit_pie(s, P.x, P.y, a0, da);
        return;
    }
    double turn = atan2(fabs(cr), dt);        // 0..pi
    double cosh2 = cos(turn / 2);
    if (join == MK_R2_JOIN_BEVEL || cosh2 < 1e-9) {
        mk_r2__emit_poly(s, (double[]){P.x, P.y, ax, ay, bx, by}, 3);
        return;
    }
    double ratio = 1 / cosh2;                  // miter length / half width
    double nx = (ax - P.x) + (bx - P.x), ny = (ay - P.y) + (by - P.y);
    double nl = hypot(nx, ny);
    if (nl == 0) { mk_r2__emit_poly(s, (double[]){P.x, P.y, ax, ay, bx, by}, 3); return; }
    nx /= nl; ny /= nl;
    double mx = P.x + nx * hw * ratio, my = P.y + ny * hw * ratio;
    double lim = s->st->miter_limit;
#if defined(MK_MUTATE) && MK_MUTATE == 3994
    if (ratio <= lim * 2) {
#else
    if (ratio <= lim) {
#endif
        mk_r2__emit_poly(s, (double[]){P.x, P.y, ax, ay, mx, my, bx, by}, 4);
        return;
    }
    if (join == MK_R2_JOIN_MITER_CLIP) {
        double pa = hw * cosh2, c = lim * hw;  // SVG 2: clipped at miterlimit * stroke-width / 2 from the vertex
        if (c > pa) {
            double u = (c - pa) / (hw * ratio - pa);
            double a2x = ax + u * (mx - ax), a2y = ay + u * (my - ay), b2x = bx + u * (mx - bx), b2y = by + u * (my - by);
            mk_r2__emit_poly(s, (double[]){P.x, P.y, ax, ay, a2x, a2y, b2x, b2y, bx, by}, 5);
            return;
        }
    }
    mk_r2__emit_poly(s, (double[]){P.x, P.y, ax, ay, bx, by}, 3);
}
static inline void mk_r2__emit_cap(mk_r2__stk *s, mk_r2__vtx E, double dx, double dy)   // d points outward from the end
{
    double hw = s->hw, nx = -dy * hw, ny = dx * hw;
#if defined(MK_MUTATE) && MK_MUTATE == 3995
    if (0)
#else
    if (s->st->cap == MK_R2_CAP_SQUARE)
#endif
        mk_r2__emit_poly(s, (double[]){E.x + nx, E.y + ny, E.x + nx + dx * hw, E.y + ny + dy * hw, E.x - nx + dx * hw,
                                E.y - ny + dy * hw, E.x - nx, E.y - ny}, 4);
#if defined(MK_MUTATE) && MK_MUTATE == 3998
    else if (s->st->cap == MK_R2_CAP_ROUND) mk_r2__emit_pie(s, E.x, E.y, atan2(ny, nx), MK_R2_PI);
#else
    else if (s->st->cap == MK_R2_CAP_ROUND) mk_r2__emit_pie(s, E.x, E.y, atan2(ny, nx), -MK_R2_PI);
#endif
}
static inline void mk_r2__stroke_poly(mk_r2__stk *s, const mk_r2__vtx *v, size_t n, int closed)
{
    if (n == 1 || (n == 2 && closed && 0)) {
        if (closed) return;
        if (s->st->cap == MK_R2_CAP_ROUND) mk_r2__emit_circle(s, v[0].x, v[0].y);
        else if (s->st->cap == MK_R2_CAP_SQUARE) mk_r2__emit_cap(s, v[0], 1, 0), mk_r2__emit_cap(s, v[0], -1, 0);
        return;
    }
    size_t m = closed ? n : n - 1;   // segments
    double hw = s->hw;
    for (size_t i = 0; i < m; i++) {
        mk_r2__vtx a = v[i], b = v[(i + 1) % n];
        double dx = b.x - a.x, dy = b.y - a.y, l = hypot(dx, dy);
        if (l == 0) continue;
        dx /= l; dy /= l;
        double nx = -dy * hw, ny = dx * hw;
        mk_r2__emit_poly(s, (double[]){a.x + nx, a.y + ny, b.x + nx, b.y + ny, b.x - nx, b.y - ny, a.x - nx, a.y - ny}, 4);
    }
    for (size_t i = closed ? 0 : 1; i < (closed ? n : n - 1); i++) {
        mk_r2__vtx p = v[(i + n - 1) % n], c = v[i], q = v[(i + 1) % n];
        double d0x = c.x - p.x, d0y = c.y - p.y, d1x = q.x - c.x, d1y = q.y - c.y;
        double l0 = hypot(d0x, d0y), l1 = hypot(d1x, d1y);
        if (l0 == 0 || l1 == 0) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 3993
        (void)c;
#else
        mk_r2__emit_join(s, c, d0x / l0, d0y / l0, d1x / l1, d1y / l1, c.corner ? s->st->join : MK_R2_JOIN_ROUND);
#endif
    }
    if (!closed) {
        double dx = v[0].x - v[1].x, dy = v[0].y - v[1].y, l = hypot(dx, dy);
        mk_r2__emit_cap(s, v[0], dx / l, dy / l);
        dx = v[n - 1].x - v[n - 2].x; dy = v[n - 1].y - v[n - 2].y; l = hypot(dx, dy);
        mk_r2__emit_cap(s, v[n - 1], dx / l, dy / l);
    }
}

// dashes: cut each polyline by arc length
typedef struct { mk_r2__vtx *v; size_t n, cap; int fail; } mk_r2__vbuf;
static inline void mk_r2__vb_push(mk_r2__vbuf *b, double x, double y, int corner)
{
    if (b->fail) return;
    if (b->n && b->v[b->n - 1].x == x && b->v[b->n - 1].y == y) return;
    if (!mk_r2__grow((void **)&b->v, &b->cap, b->n + 1, sizeof *b->v)) { b->fail = 1; return; }
    b->v[b->n++] = (mk_r2__vtx){x, y, corner};
}
static inline void mk_r2__dash_poly(mk_r2__stk *s, const mk_r2__vtx *v, size_t n, int closed, const double *pat, size_t np, double total)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3996
    double off = fmod(-s->st->dash_offset, total);
#else
    double off = fmod(s->st->dash_offset, total);
#endif
    if (off < 0) off += total;
    size_t di = 0;
    while (off >= pat[di]) { off -= pat[di]; di = (di + 1) % np; }
    double left = pat[di] - off;   // remaining length of the current dash or gap
    int on = !(di & 1);
    int start_on = on;
    mk_r2__vbuf cur = {0}, first = {0};
    int have_first = 0, first_done = 0;
    size_t m = closed ? n : n - 1;
    if (on) mk_r2__vb_push(&cur, v[0].x, v[0].y, 1);
    for (size_t i = 0; i < m; i++) {
        mk_r2__vtx a = v[i], b = v[(i + 1) % n];
        double dx = b.x - a.x, dy = b.y - a.y, l = hypot(dx, dy), t = 0;
        if (l == 0) continue;
        while (l - t > left) {
            t += left;
            double x = a.x + dx * t / l, y = a.y + dy * t / l;
            if (on) {
                mk_r2__vb_push(&cur, x, y, 1);
                if (!first_done && start_on && closed) { first = cur; cur = (mk_r2__vbuf){0}; have_first = 1; }
                else { if (cur.n) mk_r2__stroke_poly(s, cur.v, cur.n, 0); cur.n = 0; }
                first_done = 1;
            } else {
                cur.n = 0;
                mk_r2__vb_push(&cur, x, y, 1);
                first_done = 1;
            }
            on = !on;
            di = (di + 1) % np;
            left = pat[di];
        }
        left -= l - t;
        if (on) mk_r2__vb_push(&cur, b.x, b.y, b.corner);
    }
    if (on && cur.n) {
        if (have_first && closed) {   // the last dash runs on into the first
            for (size_t i = 0; i < first.n; i++) mk_r2__vb_push(&cur, first.v[i].x, first.v[i].y, first.v[i].corner);
            have_first = 0;
        }
        mk_r2__stroke_poly(s, cur.v, cur.n, 0);
    }
    if (have_first && first.n) mk_r2__stroke_poly(s, first.v, first.n, 0);
    if (cur.fail || first.fail) s->out->fail = 1;
    free(cur.v); free(first.v);
}

static inline int mk_r2_stroke(const mk_r2_path *p, const mk_r2_stroke_style *st, double tol, mk_r2_path *out)
{
    if (!(st->width > 0) || !isfinite(st->width)) return 0;
    mk_r2__polys ps = {0};
    mk_r2__flat_sink k = {mk_r2__pl_begin, mk_r2__pl_to, mk_r2__pl_end, &ps};
    mk_r2__flatten(p, (mk_r2_mat){1, 0, 0, 1, 0, 0}, tol, &k);
    if (ps.fail) { mk_r2__polys_free(&ps); return -1; }
    mk_r2__stk s = {out, st->width / 2, tol, st};
    double pat[64], total = 0;
    size_t np = 0;
    if (st->dash && st->ndash) {
        size_t reps = (st->ndash & 1) ? 2 : 1;
        for (size_t r = 0; r < reps; r++)
            for (size_t i = 0; i < st->ndash && np < 64; i++) {
                double d = st->dash[i];
                if (d < 0 || !isfinite(d)) { np = 0; total = 0; goto solid; }
                pat[np++] = d; total += d;
            }
    }
solid:
    for (size_t i = 0; i < ps.n; i++) {
        mk_r2__poly *q = &ps.p[i];
        if (!q->n) continue;
        if (np && total > 0) {
            if (q->n > 1) mk_r2__dash_poly(&s, q->v, q->n, q->closed, pat, np, total);
            else if (!(pat[0] == 0 && 0)) mk_r2__stroke_poly(&s, q->v, 1, 0);
        } else mk_r2__stroke_poly(&s, q->v, q->n, q->closed && q->n > 1);
    }
    mk_r2__polys_free(&ps);
    return out->fail ? -1 : 0;
}

#endif
