/* Exact boolean area identities and independent membership checks. Triangles
   cross at rationals; a common unimodular map preserves integer crossings in
   the concave and multiply connected family. All test fractions use signed
   64-bit integers and checked products. */
#include "../include/mk_poly2_bool.h"
#include "t.h"
#include <inttypes.h>

enum { pairs = 10000 };
typedef struct { int64_t n, d; } fraction;
typedef struct { int64_t x, y, w; } point;
typedef struct { mk_poly2_i p[10]; size_t end[2], n, nr; } shape;
static const fraction no_value = {0,0}, zero = {0,1};

static int64_t gcd64(int64_t a, int64_t b)
{
    if (a < 0) a = -a;
    while (b) { int64_t r = a % b; a = b; b = r; }
    return a;
}

static fraction plus(fraction a, fraction b)
{
    if (!a.d || !b.d) return no_value;
    int64_t g = gcd64(a.d,b.d), x = a.d/g, y = b.d/g, u, v, n, d;
    if (__builtin_mul_overflow(a.n,y,&u) || __builtin_mul_overflow(b.n,x,&v) ||
        __builtin_add_overflow(u,v,&n) || __builtin_mul_overflow(x,b.d,&d) ||
        n == INT64_MIN) return no_value;
    g = gcd64(n,d);
    return (fraction){n/g,d/g};
}

static int same(fraction a, fraction b) { return a.d && a.d == b.d && a.n == b.n; }

static int unpack(mk_poly2_z a, int64_t *v)
{
    if (a.n < -2 || a.n > 2) return 0;
    uint64_t n = a.n ? a.d[0] : 0;
    if (a.n == -2 || a.n == 2) n |= (uint64_t)a.d[1] << 32;
    if (n > INT64_MAX) return 0;
    *v = a.n < 0 ? -(int64_t)n : (int64_t)n;
    return 1;
}

static int small(mk_poly2_q q, point *p)
{
    return unpack(q.x,&p->x) && unpack(q.y,&p->y) && unpack(q.w,&p->w) &&
        p->x >= -8192 && p->x <= 8192 && p->y >= -8192 && p->y <= 8192 && p->w > 0 && p->w <= 256;
}

static int side(point a, point b, point c)
{
    int64_t det = a.x*(b.y*c.w-b.w*c.y) + a.y*(b.w*c.x-b.x*c.w) + a.w*(b.x*c.y-b.y*c.x);
    return (det > 0) - (det < 0);
}

static int cmp(int64_t a, int64_t b) { return (a > b) - (a < b); }

static int order(point a, point b, int axis)
{
    return cmp((axis ? a.y : a.x)*b.w,(axis ? b.y : b.x)*a.w);
}

static int on(point a, point b, point p)
{
    return !side(a,b,p) && order(a,p,0)*order(b,p,0) <= 0 && order(a,p,1)*order(b,p,1) <= 0;
}

static int meet(point a, point b, point c, point d)
{
    return (side(a,b,c)*side(a,b,d) < 0 && side(c,d,a)*side(c,d,b) < 0) ||
        on(a,b,c) || on(a,b,d) || on(c,d,a) || on(c,d,b);
}

static int crossing(point a, point b, point p)
{
    int lo = order(a,p,1), hi = order(b,p,1);
    if (lo <= 0 && hi > 0) return side(a,b,p) > 0;
    if (hi <= 0 && lo > 0) return -(side(a,b,p) < 0);
    return 0;
}

/* These fixtures contain at most 32 output vertices per ring. Test incidence,
   signed area and the winding at a query independently of production predicates. */
static fraction inspect(const mk_poly2_result *res, point query, int *wind, int *fractional)
{
    size_t start = 0;
    fraction sum = zero;
    *wind = 0;
    *fractional = 0;
    for (size_t r = 0; r < res->nr; r++) {
        point v[32];
        size_t end = res->end[r];
        if (end > res->n || end < start || end-start < 3 || end-start > 32) return no_value;
        size_t n = end-start;
        for (size_t j = 0; j < n; j++) {
            if (!small(res->p[start+j],&v[j])) return no_value;
            *fractional |= v[j].x%v[j].w != 0 || v[j].y%v[j].w != 0;
        }
        for (size_t j = 0; j < n; j++) {
            point a = v[j], b = v[(j+1)%n];
            if (!order(a,b,0) && !order(a,b,1)) return no_value;
            for (size_t k = j+2; k < n; k++)
                if ((j || k+1 < n) && meet(a,b,v[k],v[(k+1)%n])) return no_value;
            fraction term = {a.x*b.y-a.y*b.x,a.w*b.w};
            sum = plus(sum,term);
            *wind += crossing(a,b,query);
        }
        start = end;
    }
    return start == res->n ? sum : no_value;
}

static fraction input_area(mk_poly2_set set, point q, int *wind)
{
    int64_t area = 0;
    size_t start = 0;
    *wind = 0;
    for (size_t ring = 0; ring < set.nr; ring++) {
        size_t end = set.end[ring];
        for (size_t i = start; i < end; i++) {
            mk_poly2_i a = set.p[i], b = set.p[i+1 == end ? start : i+1];
            area += a.x*b.y-a.y*b.x;
            *wind += crossing((point){a.x,a.y,1},(point){b.x,b.y,1},q);
        }
        start = end;
    }
    return (fraction){area < 0 ? -area : area,1};
}

static uint32_t state = UINT32_C(0xfc938ae7);
static int draw(int n)
{
    state ^= state << 13; state ^= state >> 17; state ^= state << 5;
    return (int)(state % (uint32_t)n);
}

static shape triangle(void)
{
    shape a = {.end={3,0},.n=3,.nr=1};
    int64_t area;
    do {
        for (size_t i = 0; i < 3; i++) {
            a.p[i].x = draw(9)-4;
            a.p[i].y = draw(9)-4;
        }
        area = (a.p[1].x-a.p[0].x)*(a.p[2].y-a.p[0].y) - (a.p[1].y-a.p[0].y)*(a.p[2].x-a.p[0].x);
    } while (!area);
    return a;
}

static shape orthogonal(int shear, int tilt)
{
    int x = draw(12)-6, y = draw(12)-6;
    int w = 4+draw(6), h = 4+draw(6);
    int kind = draw(3);
    shape a = {.p={{0,0},{w,0},{w,h},{0,h}},.end={4,0},.n=4,.nr=1};
    if (kind == 1) {
        int u = 1+draw(w-1), v = 1+draw(h-1);
        a.p[2] = (mk_poly2_i){w,v}; a.p[3] = (mk_poly2_i){u,v};
        a.p[4] = (mk_poly2_i){u,h}; a.p[5] = (mk_poly2_i){0,h};
        a.n = a.end[0] = 6;
    } else if (kind == 2) {
        a.p[4] = (mk_poly2_i){1,1}; a.p[5] = (mk_poly2_i){1,h-1};
        a.p[6] = (mk_poly2_i){w-1,h-1}; a.p[7] = (mk_poly2_i){w-1,1};
        a.nr = 2; a.n = a.end[1] = 8;
    }
    for (size_t i = 0; i < a.n; i++) {
        int64_t yy = a.p[i].y+y, xx = a.p[i].x+x+shear*yy;
        a.p[i] = (mk_poly2_i){xx,yy+tilt*xx};
    }
    if (draw(2)) {
        size_t start = 0;
        for (size_t i = 0; i < a.nr; i++) {
            size_t end = a.end[i];
            for (size_t j = 0; j < (end-start)/2; j++) {
                mk_poly2_i v = a.p[start+j];
                a.p[start+j] = a.p[end-1-j]; a.p[end-1-j] = v;
            }
            start = end;
        }
    }
    return a;
}

static mk_poly2_set view(const shape *s) { return (mk_poly2_set){s->p,s->n,s->end,s->nr}; }

static void random_pairs(void)
{
    int ui = 0, xu = 0, di = 0, membership = 0, rational = 0, invalid = 0;
    for (int k = 0; k < pairs; k++) {
        int shear = draw(5)-2, tilt = draw(3)-1;
        shape sa = k%3 ? orthogonal(shear,tilt) : triangle();
        shape sb = k%3 ? orthogonal(shear,tilt) : triangle();
        mk_poly2_set a = view(&sa), b = view(&sb);
        mk_poly2_fill rule = k%2 ? MK_POLY2_EVEN_ODD : MK_POLY2_NONZERO;
        int x = draw(13)-6, y = draw(13)-6, wa, wb;
        point q = {1021*x+1,1021*y+37,1021};
        fraction aa = input_area(a,q,&wa), ab = input_area(b,q,&wb);
        int u = wa != 0, v = wb != 0;
        int truth[4] = {u||v,u&&v,u&&!v,u!=v};
        fraction area[4]; int fractional = 0;
        for (int op = 0; op < 4; op++) {
            mk_poly2_result res = {0};
            int wind = 0, f = 0;
            area[op] = mk_poly2_boolean(a,b,rule,(mk_poly2_op)op,&res) == 0 ?
                inspect(&res,q,&wind,&f) : no_value;
            fractional |= f;
            invalid += !area[op].d;
            membership += !area[op].d || wind != truth[op];
            mk_poly2_result_free(&res);
        }
        rational += fractional;
        ui += !same(plus(area[0],area[1]),plus(aa,ab));
        xu += !same(plus(area[3],area[1]),area[0]);
        di += !same(plus(area[2],area[1]),aa);
    }
    CHECK(ui == 0,"union + intersection = A + B: %d of %d exact identities differ, bound 0",ui,pairs);
    CHECK(xu == 0,"xor + intersection = union: %d of %d exact identities differ, bound 0",xu,pairs);
    CHECK(di == 0,"difference + intersection = A: %d of %d exact identities differ, bound 0",di,pairs);
    CHECK(invalid == 0 && membership == 0 && rational > 0,
          "output rings and independent winding: %d invalid, %d mismatches in %d operations, bound 0; %d pairs have nonlattice output, bound >0",
          invalid,membership,4*pairs,rational);
}

static mk_poly2_set ring(const mk_poly2_i *p, const size_t *n)
{
    return (mk_poly2_set){p,*n,n,1};
}

static int fixture(mk_poly2_set a, mk_poly2_set b, mk_poly2_fill f, mk_poly2_op op,
                   size_t nr, int64_t area2, int simplify)
{
    mk_poly2_result r = {0};
    int status = simplify ? mk_poly2_simplify(a,f,&r) : mk_poly2_boolean(a,b,f,op,&r);
    int w, frac;
    fraction area = inspect(&r,(point){-500,600,1},&w,&frac);
    int ok = !status && r.nr == nr && same(area,(fraction){area2,1});
    mk_poly2_result_free(&r);
    return ok;
}

static void degeneracies(void)
{
    const size_t n3=3, n4=4, n5=5, n9=9, ends[]={4,8}, pinchends[]={4,7};
    const mk_poly2_set e = {0};
    const mk_poly2_i square[]={{0,0},{4,0},{4,3},{0,3}}, right[]={{4,0},{8,0},{8,3},{4,3}};
    const mk_poly2_i touch[]={{4,3},{8,3},{8,6},{4,6}};
    const mk_poly2_i collinear[]={{0,0},{2,0},{4,0},{4,3},{0,3}};
    const mk_poly2_i upper[]={{1,3},{3,3},{3,4},{1,4}};
    const mk_poly2_i spikes[]={{0,0},{4,0},{4,3},{2,3},{2,6},{2,3},{0,3},{0,3},{0,0}};
    const mk_poly2_i line[]={{-2,-2},{0,0},{2,2}};
    const mk_poly2_i nested[]={{0,0},{8,0},{8,8},{0,8},{2,2},{6,2},{6,6},{2,6}};
    const mk_poly2_i doubled[]={{0,0},{4,0},{4,3},{0,3},{0,0},{4,0},{4,3},{0,3}};
    const mk_poly2_i cancel[]={{0,0},{4,0},{4,3},{0,3},{0,3},{4,3},{4,0},{0,0}};
    const mk_poly2_i cw[]={{0,3},{4,3},{4,0},{0,0}};
    const mk_poly2_i pinch[]={{0,0},{8,0},{8,8},{0,8},{0,4},{3,6},{3,2}};
    const mk_poly2_i bow[]={{0,0},{5,4},{0,4},{5,0}};
    mk_poly2_set a = ring(square,&n4), b = ring(right,&n4);
    mk_poly2_fill nz = MK_POLY2_NONZERO, eo = MK_POLY2_EVEN_ODD;
    mk_poly2_op un = MK_POLY2_UNION;
    int hits = fixture(a,b,nz,un,1,48,0) +
        fixture(a,b,nz,MK_POLY2_INTERSECTION,0,0,0) + fixture(a,b,nz,MK_POLY2_XOR,1,48,0);
    CHECK(hits == 3,"shared edges: correct simple rings and exact areas %d, expected 3",hits);
    hits = fixture(a,ring(touch,&n4),nz,un,2,48,0);
    CHECK(hits == 1,"touching vertices: two vertex-simple contours, area2 48; matches %d, expected 1",hits);
    hits = fixture(ring(collinear,&n5),ring(upper,&n4),nz,un,1,28,0);
    CHECK(hits == 1,"collinear runs and partial edge contacts: one contour, area2 28; matches %d, expected 1",hits);
    hits = fixture(ring(spikes,&n9),e,nz,un,1,24,1) + fixture(ring(line,&n3),e,nz,un,0,0,1);
    CHECK(hits == 2,"repeated vertices, out-and-back spikes and a collinear ring: matches %d, expected 2",hits);
    hits = 0;
    for (int f = 0; f < 2; f++) {
        for (int op = 0; op < 4; op++) {
            int full = op == MK_POLY2_UNION || op == MK_POLY2_INTERSECTION;
            hits += fixture(a,a,(mk_poly2_fill)f,(mk_poly2_op)op,(size_t)full,full*24,0);
        }
    }
    CHECK(hits == 8,"polygon against itself, four operations and both fills: matches %d, expected 8",hits);
    mk_poly2_set n = {nested,8,ends,2}, d = {doubled,8,ends,2}, c = {cancel,8,ends,2};
    hits = fixture(n,e,eo,un,2,96,1) + fixture(n,e,nz,un,1,128,1) +
        fixture(d,e,eo,un,0,0,1) + fixture(d,e,nz,un,1,24,1) + fixture(c,e,nz,un,0,0,1) +
        fixture(ring(cw,&n4),e,nz,un,1,24,1);
    CHECK(hits == 6,"nested, coincident and reversed contours under the winding rules: matches %d, expected 6",hits);
    hits = fixture((mk_poly2_set){pinch,7,pinchends,2},e,nz,un,2,116,1);
    CHECK(hits == 1,"hole touching its shell: two vertex-simple contours, area2 116; matches %d, expected 1",hits);
    hits = fixture(ring(bow,&n4),e,nz,un,2,20,1) + fixture(ring(bow,&n4),e,eo,un,2,20,1);
    CHECK(hits == 2,"self-crossed ring of signed area zero: two filled lobes, area2 20; matches %d, expected 2",hits);
}

static void rational_intersections(void)
{
    const size_t three=3, four=4;
    const mk_poly2_i a[]={{0,0},{3,0},{0,2}}, b[]={{1,-1},{4,-1},{4,3},{1,3}};
    mk_poly2_result r = {0};
    int status = mk_poly2_boolean(ring(a,&three),ring(b,&four),MK_POLY2_NONZERO,MK_POLY2_INTERSECTION,&r);
    int w, f, found = 0;
    fraction area = inspect(&r,(point){-1,-1,1},&w,&f);
    for (size_t i = 0; i < r.n; i++) {
        point v;
        if (small(r.p[i],&v) && v.x == 3 && v.y == 4 && v.w == 3) found++;
    }
    CHECK(!status && found == 1 && same(area,(fraction){8,3}),
          "rational triangle cut: area2 %" PRId64 "/%" PRId64 ", expected 8/3; (1,4/3) vertices %d, expected 1",
          area.n,area.d,found);
    mk_poly2_result_free(&r);
    const mk_poly2_i wide[]={{INT64_MIN,0},{INT64_MAX,0},{INT64_MIN,3}};
    const mk_poly2_i clip[]={{0,-1},{INT64_MAX,-1},{INT64_MAX,4},{0,4}};
    status = mk_poly2_boolean(ring(wide,&three),ring(clip,&four),MK_POLY2_NONZERO,MK_POLY2_INTERSECTION,&r);
    found = 0;
    for (size_t i = 0; i < r.n; i++) {
        int64_t x,y,d;
        if (unpack(r.p[i].x,&x) && unpack(r.p[i].y,&y) && unpack(r.p[i].w,&d) &&
            x == 0 && y == INT64_MAX && d == INT64_C(6148914691236517205)) found++;
    }
    CHECK(!status && r.nr == 1 && r.n == 3 && found == 1,
          "full-width crossing: %zu contours, %zu vertices, %d exact 63-bit ordinate ratios; expected 1, 3, 1",r.nr,r.n,found);
    mk_poly2_result_free(&r);
}

static void ownership(void)
{
    size_t n = 4, bad_end = 5;
    const mk_poly2_i p[]={{0,0},{4,0},{4,3},{0,3}};
    mk_poly2_set a = ring(p,&n), e = {0};
    mk_poly2_result r = {0};
    int count = mk_poly2_boolean(a,e,MK_POLY2_EVEN_ODD,MK_POLY2_UNION,&r) == 0 && r.nr == 1;
    mk_poly2_q *start = r.p;
    count += mk_poly2_boolean(a,e,MK_POLY2_NONZERO,(mk_poly2_op)99,&r) == -1 && r.p == start;
    count += mk_poly2_boolean(a,e,(mk_poly2_fill)99,MK_POLY2_UNION,&r) == -1 && r.p == start;
    count += mk_poly2_boolean((mk_poly2_set){p,n,&bad_end,1},e,MK_POLY2_NONZERO,MK_POLY2_UNION,&r) == -1 && r.p == start;
    count += mk_poly2_boolean(e,e,MK_POLY2_NONZERO,MK_POLY2_INTERSECTION,&r) == 0 && !r.p && !r.end && r.n == 0 && r.nr == 0;
    CHECK(count == 5,"invalid calls preserve a live result and an empty success replaces it: matches %d, expected 5",count);
    mk_poly2_result_free(&r);
}

int main(void)
{
    degeneracies();
    rational_intersections();
    ownership();
    random_pairs();
    return wrong;
}
