/* mk_raster2: coverage against exact area, fill rules, flattening tolerance, tight boxes, stroke areas.
   Exact area: random star-shaped (simple) polygons, many crossing the canvas edges, each pixel's coverage against the
   polygon's area inside that pixel (Sutherland-Hodgman clip to the unit square, shoelace). For a simple polygon the
   winding number is 0 or 1, so the accumulated area is exact up to float storage. Stroke areas use pixel-aligned
   geometry, where the nonzero union is exact. Planted faults 3990-3999 live in the header (MK_MUTATE). */
#include "../include/mk_raster2.h"
#include "t.h"

static double clip_area(const double *xy, int n, double x0, double y0)
{
    double a[256], b[256];
    int na = n;
    for (int i = 0; i < 2 * n; i++) a[i] = xy[i];
    for (int side = 0; side < 4; side++) {
        int nb = 0;
        for (int i = 0; i < na; i++) {
            int j = (i + 1) % na;
            double px = a[2 * i], py = a[2 * i + 1], qx = a[2 * j], qy = a[2 * j + 1];
            double dp, dq;   /* inside when >= 0 */
            switch (side) {
            case 0: dp = px - x0; dq = qx - x0; break;
            case 1: dp = x0 + 1 - px; dq = x0 + 1 - qx; break;
            case 2: dp = py - y0; dq = qy - y0; break;
            default: dp = y0 + 1 - py; dq = y0 + 1 - qy; break;
            }
            if (dp >= 0) { b[2 * nb] = px; b[2 * nb + 1] = py; nb++; }
            if ((dp >= 0) != (dq >= 0)) {
                double t = dp / (dp - dq);
                b[2 * nb] = px + t * (qx - px); b[2 * nb + 1] = py + t * (qy - py); nb++;
            }
        }
        na = nb;
        for (int i = 0; i < 2 * nb; i++) a[i] = b[i];
        if (!na) return 0;
    }
    double s = 0;
    for (int i = 0; i < na; i++) {
        int j = (i + 1) % na;
        s += a[2 * i] * a[2 * j + 1] - a[2 * j] * a[2 * i + 1];
    }
    return fabs(s) / 2;
}

static double cov_at(const mk_r2_mask *m, int x, int y)
{
    if (!m->w || x < m->x0 || y < m->y0 || x >= m->x0 + m->w || y >= m->y0 + m->h) return 0;
    return m->a[(size_t)(y - m->y0) * m->stride + (x - m->x0)];
}
static double mask_sum(const mk_r2_mask *m)
{
    double s = 0;
    for (int y = 0; y < m->h; y++) for (int x = 0; x < m->w; x++) s += (double)m->a[(size_t)y * m->stride + x];
    return s;
}
static const mk_r2_mat I = {1, 0, 0, 1, 0, 0};

static double stroke_area(const mk_r2_path *p, mk_r2_stroke_style st)
{
    mk_r2_path o = {0};
    mk_r2_mask m = {0};
    double a = -1;
    if (!mk_r2_stroke(p, &st, 0.01, &o) && !mk_r2_fill(&o, I, MK_R2_NONZERO, 200, 200, 0.01, &m)) a = mask_sum(&m);
    mk_r2_mask_free(&m);
    mk_r2_path_free(&o);
    return a;
}

typedef struct { double x[8192]; int n; } pts;
static void pt_begin(void *u, double x, double y) { pts *p = u; p->n = 0; p->x[p->n++] = x; p->x[p->n++] = y; }
static void pt_to(void *u, double x, double y, int c) { (void)c; pts *p = u; if (p->n < 8190) { p->x[p->n++] = x; p->x[p->n++] = y; } }
static void pt_end(void *u, int c) { (void)u; (void)c; }

int main(void)
{
    /* 1. exact area on random simple polygons */
    double worst = 0, total = 0;
    long cells = 0;
    for (int k = 0; k < 300; k++) {
        double cx = 32 + 42 * t_rand(), cy = 32 + 42 * t_rand();
        int n = 3 + (int)((t_rand() + 1) * 9);
        double ang[40], xy[80];
        for (int i = 0; i < n; i++) ang[i] = (t_rand() + 1) * T_PI;
        for (int i = 1; i < n; i++) for (int j = i; j > 0 && ang[j] < ang[j - 1]; j--) { double t = ang[j]; ang[j] = ang[j - 1]; ang[j - 1] = t; }
        mk_r2_path p = {0};
        for (int i = 0; i < n; i++) {
            double r = 16 + 14 * t_rand();
            xy[2 * i] = cx + r * cos(ang[i]); xy[2 * i + 1] = cy + r * sin(ang[i]);
            if (!i) mk_r2_move(&p, xy[0], xy[1]); else mk_r2_line(&p, xy[2 * i], xy[2 * i + 1]);
        }
        mk_r2_close(&p);
        mk_r2_mask m;
        int rule = k & 1 ? MK_R2_EVENODD : MK_R2_NONZERO;
        if (mk_r2_fill(&p, I, rule, 64, 64, 0.1, &m)) { CHECK(0, "fill failed"); return 1; }
        for (int y = 0; y < 64; y++)
            for (int x = 0; x < 64; x++) {
                double e = fabs(cov_at(&m, x, y) - clip_area(xy, n, x, y));
                if (e > worst) worst = e;
                total += e;
                cells++;
            }
        mk_r2_mask_free(&m);
        mk_r2_path_free(&p);
    }
    printf("MEASURED coverage error, 300 random simple polygons on 64 x 64 (%ld cells): max %.3g, mean %.3g\n", cells, worst, total / cells);
    CHECK(worst < 2e-5, "coverage equals the exact area in every pixel (max error %.3g)", worst);

    /* 2. fill rules: two overlapping squares wound the same way in one path */
    {
        mk_r2_path p = {0};
        mk_r2_move(&p, 10, 10); mk_r2_line(&p, 30, 10); mk_r2_line(&p, 30, 30); mk_r2_line(&p, 10, 30); mk_r2_close(&p);
        mk_r2_move(&p, 20, 20); mk_r2_line(&p, 40, 20); mk_r2_line(&p, 40, 40); mk_r2_line(&p, 20, 40); mk_r2_close(&p);
        mk_r2_mask a, b;
        mk_r2_fill(&p, I, MK_R2_NONZERO, 64, 64, 0.1, &a);
        mk_r2_fill(&p, I, MK_R2_EVENODD, 64, 64, 0.1, &b);
        CHECK(fabs(mask_sum(&a) - 700) < 1e-3 && fabs(cov_at(&a, 25, 25) - 1) < 1e-6, "nonzero: union area 700 (%.4f)", mask_sum(&a));
        CHECK(fabs(mask_sum(&b) - 600) < 1e-3 && cov_at(&b, 25, 25) < 1e-6, "evenodd: overlap empty, area 600 (%.4f)", mask_sum(&b));
        mk_r2_mask_free(&a); mk_r2_mask_free(&b); mk_r2_path_free(&p);
    }

    /* 3. flattening: distance from 200 random cubics and quadratics to their polylines <= tol */
    {
        double tol = 0.1, dmax = 0;
        static pts P;
        for (int k = 0; k < 200; k++) {
            double c[8];
            for (int i = 0; i < 8; i++) c[i] = 100 * t_rand();
            mk_r2_path p = {0};
            mk_r2_move(&p, c[0], c[1]);
            if (k & 1) mk_r2_quad(&p, c[2], c[3], c[4], c[5]);
            else mk_r2_cubic(&p, c[2], c[3], c[4], c[5], c[6], c[7]);
            mk_r2__flat_sink fs = {pt_begin, pt_to, pt_end, &P};
            mk_r2__flatten(&p, I, tol, &fs);
            for (int s = 0; s <= 2000; s++) {
                double t = s / 2000.0, v = 1 - t, x, y;
                if (k & 1) { x = v * v * c[0] + 2 * v * t * c[2] + t * t * c[4]; y = v * v * c[1] + 2 * v * t * c[3] + t * t * c[5]; }
                else {
                    x = v * v * v * c[0] + 3 * v * v * t * c[2] + 3 * v * t * t * c[4] + t * t * t * c[6];
                    y = v * v * v * c[1] + 3 * v * v * t * c[3] + 3 * v * t * t * c[5] + t * t * t * c[7];
                }
                double best = 1e30;
                for (int i = 0; i + 3 < P.n; i += 2) {
                    double ax = P.x[i], ay = P.x[i + 1], bx = P.x[i + 2], by = P.x[i + 3];
                    double dx = bx - ax, dy = by - ay, l2 = dx * dx + dy * dy;
                    double u = l2 > 0 ? ((x - ax) * dx + (y - ay) * dy) / l2 : 0;
                    u = u < 0 ? 0 : u > 1 ? 1 : u;
                    double ex = ax + u * dx - x, ey = ay + u * dy - y, d = sqrt(ex * ex + ey * ey);
                    if (d < best) best = d;
                }
                if (best > dmax) dmax = best;
            }
            mk_r2_path_free(&p);
        }
        printf("MEASURED flattening: largest curve-to-polyline distance %.4f at tol %.2f\n", dmax, tol);
        CHECK(dmax <= tol * (1 + 1e-9), "Wang's formula keeps every curve within tol (%.4f <= %.2f)", dmax, tol);
    }

    /* 4. tight bounds of a circle (4 cubics, rotated 45 degrees: extrema inside the segments) */
    {
        double r = 20, k = 0.5522847498 * r, b[4] = {0};
        mk_r2_path p = {0};
        mk_r2_move(&p, r, 0); mk_r2_cubic(&p, r, k, k, r, 0, r); mk_r2_cubic(&p, -k, r, -r, k, -r, 0);
        mk_r2_cubic(&p, -r, -k, -k, -r, 0, -r); mk_r2_cubic(&p, k, -r, r, -k, r, 0); mk_r2_close(&p);
        double cs = sqrt(0.5);
        mk_r2_mat R = {cs, cs, -cs, cs, 50, 50};
        mk_r2_tight_bounds(&p, R, b);
        CHECK(fabs(b[0] - 30) < 0.01 && fabs(b[2] - 70) < 0.01 && fabs(b[1] - 30) < 0.01 && fabs(b[3] - 70) < 0.01,
              "tight box of a rotated circle: %.4f %.4f %.4f %.4f (30 30 70 70)", b[0], b[1], b[2], b[3]);
        mk_r2_path_free(&p);
    }

    /* 5. stroke areas, pixel-aligned */
    {
        mk_r2_path l = {0};
        mk_r2_move(&l, 20, 50); mk_r2_line(&l, 60, 50);
        mk_r2_stroke_style st = {.width = 6, .miter_limit = 4, .join = MK_R2_JOIN_MITER, .cap = MK_R2_CAP_BUTT};
        double a = stroke_area(&l, st);
        CHECK(fabs(a - 240) < 1e-3, "butt line 40 x 6: area %.4f (240)", a);
        st.cap = MK_R2_CAP_SQUARE; a = stroke_area(&l, st);
        CHECK(fabs(a - 276) < 1e-3, "square caps: area %.4f (276)", a);
        st.cap = MK_R2_CAP_ROUND; a = stroke_area(&l, st);
        { double ex = 240 + T_PI * 9, lim = 2 * T_PI * 3 * 0.01;   /* chords of sagitta <= tol lose <= arc length x tol */
          CHECK(a <= ex + 1e-9 && ex - a <= lim, "round caps: area %.4f, exact %.4f, chord loss bound %.3f", a, ex, lim); }
        mk_r2_path_free(&l);
        mk_r2_path c = {0};
        mk_r2_move(&c, 10, 50); mk_r2_line(&c, 50, 50); mk_r2_line(&c, 50, 10);
        mk_r2_stroke_style j = {.width = 10, .miter_limit = 4, .join = MK_R2_JOIN_MITER, .cap = MK_R2_CAP_BUTT};
        a = stroke_area(&c, j);
        CHECK(fabs(a - 800) < 1e-3, "miter join: area %.4f (800)", a);
        j.join = MK_R2_JOIN_BEVEL; a = stroke_area(&c, j);
        CHECK(fabs(a - 787.5) < 1e-3, "bevel join: area %.4f (787.5)", a);
        j.join = MK_R2_JOIN_ROUND; a = stroke_area(&c, j);
        { double ex = 775 + T_PI * 25 / 4, lim = T_PI * 5 / 2 * 0.01;
          CHECK(a <= ex + 1e-9 && ex - a <= lim, "round join: area %.4f, exact %.4f, chord loss bound %.3f", a, ex, lim); }
        j.join = MK_R2_JOIN_MITER; j.miter_limit = 1.2; a = stroke_area(&c, j);
        CHECK(fabs(a - 787.5) < 1e-3, "miter over its limit (sqrt 2 > 1.2) falls back to bevel: area %.4f (787.5)", a);
        mk_r2_path_free(&c);
        mk_r2_path d = {0};
        mk_r2_move(&d, 0, 50); mk_r2_line(&d, 100, 50);
        double pat[2] = {10, 30};
        mk_r2_stroke_style ds = {.width = 2, .miter_limit = 4, .join = MK_R2_JOIN_MITER, .cap = MK_R2_CAP_BUTT, .dash = pat, .ndash = 2, .dash_offset = 5};
        a = stroke_area(&d, ds);
        CHECK(fabs(a - 50) < 1e-3, "dashes 10,30 offset 5 on 100: on length 25, area %.4f (50)", a);
        ds.dash_offset = -5; a = stroke_area(&d, ds);
        CHECK(fabs(a - 60) < 1e-3, "dashes 10,30 offset -5: on length 30, area %.4f (60)", a);
        mk_r2_path_free(&d);
    }
    /* 6. tight box of one quadratic at coordinates near 1e3: its x maximum 160.264 lies inside the segment (t = 0.489) */
    {
        mk_r2_path p = {0};
        double b[4] = {0};
        mk_r2_move(&p, -1538.1884320887427, -532.66235201272343);
        mk_r2_quad(&p, 1935.3665360700272, -1475.4938738916965, -1694.9473178452718, 250.43888328402363);
        mk_r2_tight_bounds(&p, I, b);
        CHECK(fabs(b[2] - 160.264118) < 1e-5, "tight box of a quadratic at 1e3: x max %.6f (160.264118)", b[2]);
        mk_r2_path_free(&p);
    }
    /* 7. an edge entering from above the canvas that ends on the box's left border just below the top: its first row
       starts at x = 7.47 + 1.56 (0 - 7.47) / 1.56, which rounds below 0; the accumulator must stay inside its buffer
       (outside it, a plain build corrupts the allocator's header and aborts in mk_r2_mask_free) */
    {
        mk_r2_path p = {0};
        mk_r2_move(&p, 7.474130251366597, -1.5608480677337762); mk_r2_line(&p, 0, 1e-17); mk_r2_line(&p, 5, 5); mk_r2_close(&p);
        mk_r2_mask m;
        int r = mk_r2_fill(&p, I, MK_R2_NONZERO, 10, 10, 0.1, &m);
        double c = cov_at(&m, 4, 1);
        mk_r2_mask_free(&m);
        mk_r2_path_free(&p);
        CHECK(r == 0 && c > 0.99, "an edge ending a hair below the canvas top on the box's left border: coverage %.4f, buffer intact", c);
    }
    printf("wrong: %d\n", wrong);
    return wrong;
}
