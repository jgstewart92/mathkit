/* Offset areas from rectangular strips, tangent cuts and circular sectors.
   The round trip is measured on a convex rectangle; the hole and two-component
   cases separately exercise changes of topology. */
#include "../include/mk_poly2_offset.h"
#include "t.h"

static mk_poly2_set one(const mk_poly2_i *p, const size_t *n)
{
    return (mk_poly2_set){p, *n, n, 1};
}

static double relative(mk_poly2_z x, mk_poly2_z w, int64_t base)
{
    return mk_p2_double(mk_p2_sub(x, mk_p2_mul(mk_p2_i(base), w))) / mk_p2_double(w);
}

static double area(const mk_poly2_result *p, mk_poly2_i origin)
{
    double twice = 0.0;
    for (size_t r = 0, first = 0; r < p->nr; ++r) {
        size_t end = p->end[r];
        for (size_t i = first; i < end; ++i) {
            size_t j = i+1 == end ? first : i+1;
            double x = relative(p->p[i].x, p->p[i].w, origin.x);
            double y = relative(p->p[i].y, p->p[i].w, origin.y);
            double xx = relative(p->p[j].x, p->p[j].w, origin.x);
            double yy = relative(p->p[j].y, p->p[j].w, origin.y);
            twice += x*yy - y*xx;
        }
        first = end;
    }
    return 0.5 * twice;
}

static double offset_area(mk_poly2_set a, mk_poly2_fill fill, double d, mk_poly2_join join, double tol,
                          mk_poly2_i origin)
{
    mk_poly2_result q = {0};
    int rc = mk_poly2_offset(a, fill, d, join, tol, &q);
    double result = rc ? (double)NAN : area(&q, origin);
    mk_poly2_result_free(&q);
    return result;
}

static void rectangle(mk_poly2_set s)
{
    const double width = 800.0, height = 600.0, r = 100.0, p = 2.0*(width+height);
    const double a0 = width*height, box = (width+2.0*r)*(height+2.0*r);
    mk_poly2_i origin = {0,0};
    double a = offset_area(s, MK_POLY2_NONZERO, r, MK_POLY2_MITER, 0.0, origin);
    CHECK(a == box, "miter outer area %.12g = %.12g", a, box);
    a = offset_area(s, MK_POLY2_NONZERO, -r, MK_POLY2_MITER, 0.0, origin);
    double inner = (width-2.0*r)*(height-2.0*r);
    CHECK(a == inner, "miter inner area %.12g = %.12g", a, inner);
    a = offset_area(s, MK_POLY2_NONZERO, r, MK_POLY2_SQUARE, 0.0, origin);
    double leg = r-floor(r*(sqrt(2.0)-1.0)+0.5), square = box-2.0*leg*leg;
    CHECK(a == square, "square tangent-cut area %.12g = %.12g", a, square);

    const double coarse_tol = 31.0, fine_tol = 1.0;
    double coarse = offset_area(s, MK_POLY2_NONZERO, r, MK_POLY2_ROUND, coarse_tol, origin);
    double fine = offset_area(s, MK_POLY2_NONZERO, r, MK_POLY2_ROUND, fine_tol, origin);
    double circle = a0 + p*r + T_PI*r*r, exact_coarse = a0+p*r+2.0*r*r;
    CHECK(coarse == exact_coarse, "one chord per quarter, area %.12g = %.12g", coarse, exact_coarse);
    /* Six chords per quarter: r(1-cos(pi/24)) <= 1 < r(1-cos(pi/20)). */
    double chord_loss = r*r*(T_PI-12.0*sin(T_PI/12.0));
    double grid = sqrt(0.5), bound = chord_loss + grid*(2.0*T_PI*r) + 24.0*grid*grid/2.0;
    double coarse_error = fabs(coarse-circle), fine_error = fabs(fine-circle);
    CHECK(fine_error <= bound && fine_error < coarse_error,
          "round area error %.12g <= %.12g, coarse %.12g", fine_error, bound, coarse_error);
}

static void round_trip(mk_poly2_set s, mk_poly2_join join, const char *name)
{
    const double r = 100.0, tol = 1.0, width = 800.0, height = 600.0;
    mk_poly2_result outer = {0}, back = {0};
    int ok = !mk_poly2_offset(s, MK_POLY2_NONZERO, r, join, tol, &outer) && outer.nr == 1;
    mk_poly2_i *p = NULL;
    if (ok) { p = malloc(outer.n*sizeof(*p)); ok = p != NULL; }
    for (size_t i = 0; ok && i < outer.n; ++i) {
        ok = !mk_poly2_snap(outer.p[i], p+i) &&
             !mk_p2_qcmp(outer.p[i], mk_p2_qi(p[i]), 0) && !mk_p2_qcmp(outer.p[i], mk_p2_qi(p[i]), 1);
    }
    double grid = sqrt(0.5);
    double support_loss = grid + (join == MK_POLY2_ROUND ? tol : 0.0);
    double depth = support_loss + grid, bound = 0.0;
    for (size_t i = 0; ok && i < outer.n; ++i) {
        size_t j = (i+1)%outer.n, k = (j+1)%outer.n;
        double dx = (double)(p[j].x-p[i].x), dy = (double)(p[j].y-p[i].y);
        double len = hypot(dx,dy), nx = dy/len, ny = -dx/len;
        double cx = nx > 0.0 ? width : 0.0, cy = ny > 0.0 ? height : 0.0;
        double support = nx*((double)p[i].x-cx) + ny*((double)p[i].y-cy);
        if (dx*(double)(p[k].y-p[j].y) - dy*(double)(p[k].x-p[j].x) < 0.0) ok = 0;
        if (dx == 0.0 || dy == 0.0) {
            if (support != r) ok = 0;
        } else {
            if (support < r-support_loss) ok = 0;
            bound += depth*depth/(2.0*fabs(nx*ny));
        }
    }
    if (ok) ok = !mk_poly2_offset((mk_poly2_set){p,outer.n,outer.end,outer.nr}, MK_POLY2_NONZERO,
                                   -r, join, tol, &back);
    mk_poly2_q lo = mk_p2_qi((mk_poly2_i){0,0}), hi = mk_p2_qi((mk_poly2_i){800,600});
    for (size_t i = 0; ok && i < back.n; ++i)
        ok = mk_p2_qcmp(back.p[i],lo,0) >= 0 && mk_p2_qcmp(back.p[i],lo,1) >= 0 &&
             mk_p2_qcmp(back.p[i],hi,0) <= 0 && mk_p2_qcmp(back.p[i],hi,1) <= 0;
    double error = ok ? fabs(area(&back,(mk_poly2_i){0,0})-width*height) : HUGE_VAL;
    CHECK(error <= bound, "%s out-and-back area error %.12g <= %.12g", name, error, bound);
    free(p); mk_poly2_result_free(&outer); mk_poly2_result_free(&back);
}

static void crossing_offsets(void)
{
    const size_t n = 4;
    int grown = 0, eroded = 0;
    for (int i = 0; i < 50; ++i) {
        /* Two convex lobes share the crossing. Their dilations overlap there;
           each eroded lobe survives separately (inradii exceed five). */
        mk_poly2_i bow[] = {{0,0},{237,101+i},{0,241},{167+i,0}};
        mk_poly2_result q = {0};
        if (!mk_poly2_offset(one(bow,&n), MK_POLY2_EVEN_ODD, 5.0, MK_POLY2_MITER, 0.0, &q) && q.nr == 1)
            ++grown;
        if (!mk_poly2_offset(one(bow,&n), MK_POLY2_EVEN_ODD, -5.0, MK_POLY2_MITER, 0.0, &q) && q.nr == 2)
            ++eroded;
        mk_poly2_result_free(&q);
    }
    CHECK(grown == 50 && eroded == 50,
          "fractional crossings, single grown contour %d = 50, two eroded contours %d = 50", grown,eroded);
}

int main(void)
{
    const size_t four = 4, ends[] = {4,8};
    const mk_poly2_i rect[] = {{0,0},{800,0},{800,600},{0,600}}, origin = {0,0};
    mk_poly2_set s = one(rect, &four);
    rectangle(s);
    round_trip(s, MK_POLY2_MITER, "miter");
    round_trip(s, MK_POLY2_SQUARE, "square");
    round_trip(s, MK_POLY2_ROUND, "round");
    crossing_offsets();

    /* Co-directed nested rings: parity gives a hole, nonzero fills it. */
    const mk_poly2_i nested[] = {{0,0},{80,0},{80,80},{0,80},{20,20},{60,20},{60,60},{20,60}};
    mk_poly2_set rings = {nested,8,ends,2};
    double a = offset_area(rings, MK_POLY2_EVEN_ODD, 5.0, MK_POLY2_MITER, 0.0, origin);
    double b = offset_area(rings, MK_POLY2_NONZERO, 5.0, MK_POLY2_MITER, 0.0, origin);
    CHECK(a == 7200.0 && b == 8100.0, "nested outward areas %.12g = 7200 and %.12g = 8100", a,b);
    a = offset_area(rings, MK_POLY2_EVEN_ODD, -5.0, MK_POLY2_MITER, 0.0, origin);
    CHECK(a == 2400.0, "erosion expands a square hole, area %.12g = 2400", a);
    mk_poly2_result q = {0};
    int rc = mk_poly2_offset(rings, MK_POLY2_EVEN_ODD, -11.0, MK_POLY2_MITER, 0.0, &q);
    CHECK(rc == 0 && q.nr == 0, "annulus past collapse, contours %zu = 0, status %d = 0", q.nr, rc);
    mk_poly2_result_free(&q);
    const mk_poly2_i across[] = {{0,0},{10,0},{10,10},{0,10},{14,0},{24,0},{24,10},{14,10}};
    rc = mk_poly2_offset((mk_poly2_set){across,8,ends,2}, MK_POLY2_EVEN_ODD, 3.0, MK_POLY2_MITER, 0.0, &q);
    a = area(&q,origin);
    CHECK(!rc && q.nr == 1 && a == 480.0, "two components merge, contours %zu = 1, area %.12g = 480",q.nr,a);
    mk_poly2_result_free(&q);
    const mk_poly2_i bow[] = {{0,0},{10,7},{0,7},{10,0}};
    a = offset_area(one(bow,&four), MK_POLY2_EVEN_ODD, 0.0, MK_POLY2_ROUND, 0.0, origin);
    CHECK(a == 35.0, "zero offset preserves a half-grid crossing, area %.12g = 35",a);

    const mk_poly2_i far[] = {{INT64_MAX-900,INT64_MIN+100},{INT64_MAX-100,INT64_MIN+100},
                              {INT64_MAX-100,INT64_MIN+700},{INT64_MAX-900,INT64_MIN+700}};
    a = offset_area(one(far,&four), MK_POLY2_NONZERO, 50.0, MK_POLY2_MITER, 0.0, far[0]);
    CHECK(a == 630000.0, "translated near int64 limits, area %.12g = 630000", a);
    const mk_poly2_i acute[] = {{0,0},{100000000,0},{0,1}};
    const size_t three = 3;
    rc = mk_poly2_offset(one(acute,&three), MK_POLY2_EVEN_ODD, 1.0, MK_POLY2_MITER, 0.0, &q);
    double tip = -HUGE_VAL;
    for (size_t i = 0; i < q.n; ++i) tip = fmax(tip,mk_poly2_coord(q.p[i],0));
    CHECK(!rc && tip == 300000000.0, "nearly reversed edges, miter tip %.12g = 300000000",tip);
    mk_poly2_result_free(&q);

    const mk_poly2_i edge[] = {{INT64_MAX-30,0},{INT64_MAX-5,0},{INT64_MAX-5,20},{INT64_MAX-30,20}};
    int refused = mk_poly2_offset(one(edge,&four),MK_POLY2_NONZERO,10.0,MK_POLY2_MITER,0.0,&q) == -1;
    refused += mk_poly2_offset(s,MK_POLY2_NONZERO,10.0,MK_POLY2_ROUND,0.0,&q) == -1;
    refused += mk_poly2_offset(s,MK_POLY2_NONZERO,10.0,MK_POLY2_ROUND,0x1p-1074,&q) == -1;
    refused += mk_poly2_offset(s,MK_POLY2_NONZERO,(double)NAN,MK_POLY2_MITER,0.0,&q) == -1;
    CHECK(refused == 4 && q.nr == 0, "invalid range, tolerance, arc count and distance refused %d = 4",refused);
    mk_poly2_result_free(&q);
    return wrong;
}
