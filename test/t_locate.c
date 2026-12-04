/* MADE UP distance ranges for testing. The expected witnesses below come from circle
   equations or from integer squared distances, independently of the locator. */
#include "../include/mk_locate.h"
#include "t.h"
#include <float.h>
#include <stdint.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct {
    size_t a, b;
    int side;
    double x, y;
    unsigned omitted;
} witness;

/* These test cases have at most 11 readings. Ignore unused bits in the last byte. */
static unsigned mask_at(const mk_locate_result *out, size_t j, size_t k)
{
    unsigned mask = 0;
    for (size_t i = 0; i < k; i++)
        if (out->excluded[j * out->stride + i / 8] & (1u << (i % 8))) mask |= 1u << i;
    return mask;
}

static size_t depth_of(unsigned omitted, size_t k)
{
    for (; omitted; omitted &= omitted - 1) k--;
    return k;
}

/* Expected and actual orders may differ. Every expected point occurs once,
   and each deepest exclusion mask has exactly one representative in best. */
static int matches(const mk_locate_result *out, size_t k, const witness *want,
                   size_t n, double tol)
{
    if (out->k != k || out->npoint != n || out->nbest > n || out->stride != (k + 7) / 8) return 0;
    if (!n) return out->depth == 0 && out->nbest == 0;
    if (!out->point || !out->best || !out->excluded) return 0;
    size_t deepest = 0;
    for (size_t i = 0; i < n; i++) {
        size_t depth = depth_of(want[i].omitted, k), hits = 0;
        if (depth > deepest) deepest = depth;
        for (size_t j = 0; j < n; j++) {
            const mk_locate_candidate *p = out->point + j;
            hits += p->a == want[i].a && p->b == want[i].b && p->side == want[i].side &&
                    fabs(p->x - want[i].x) <= tol && fabs(p->y - want[i].y) <= tol &&
                    p->depth == depth && mask_at(out, j, k) == want[i].omitted;
        }
        if (hits != 1) return 0;
    }
    if (out->depth != deepest) return 0;
    size_t distinct = 0;
    for (size_t i = 0; i < n; i++) {
        if (depth_of(want[i].omitted, k) != deepest) continue;
        size_t prev = 0;
        while (prev < i && want[prev].omitted != want[i].omitted) prev++;
        if (prev != i) continue;
        distinct++;
        size_t hits = 0;
        for (size_t j = 0; j < out->nbest; j++) {
            if (out->best[j] >= n) return 0;
            hits += mask_at(out, out->best[j], k) == want[i].omitted;
        }
        if (hits != 1) return 0;
    }
    return out->nbest == distinct;
}

static int solve(const mk_locate_range *r, size_t k, size_t f,
                 const witness *want, size_t n, double tol)
{
    mk_locate_result out = {0};
    int ok = !mk_locate2(r, k, f, &out) && out.f == f && matches(&out, k, want, n, tol);
    mk_locate2_free(&out);
    return ok;
}

static int count_is(const mk_locate_range *r, size_t k, double x, double y, size_t want)
{
    size_t actual = SIZE_MAX;
    return !mk_locate2_count(r, k, x, y, &actual) && actual == want;
}

static void boundary_rows(void)
{
    const mk_locate_range ring = {1,-2,2,4}, disk = {1,-2,0,4};
    const witness e[] = {{0,0,-1,-1,-2,0},{0,0,1,3,-2,0},
                         {1,1,-1,-3,-2,0},{1,1,1,5,-2,0}};
    CHECK(solve(&ring,1,0,e,4,0) && solve(&disk,1,0,e+2,2,0),
          "one annulus has four horizontal extrema, its filled disk has two");

    const mk_locate_range point = {-9,5,0,0};
    const witness p = {1,1,0,-9,5,0};
    CHECK(solve(&point,1,0,&p,1,0) && count_is(&point,1,-9,5,1) &&
          count_is(&point,1,-9,nextafter(5.0,6.0),0),
          "a zero-radius reading has one witness and accepts only its center");

    const mk_locate_range nested[] = {{0,0,1,4},{0,0,2,3},{0,0,1,4},{0,0,4,5}};
    const witness v[] = {{2,2,-1,-2,0,8},{2,2,1,2,0,8},
                         {3,3,-1,-3,0,8},{3,3,1,3,0,8},
                         {1,1,-1,-4,0,2},{1,1,1,4,0,2}};
    CHECK(solve(nested,4,0,NULL,0,0) && solve(nested,4,1,v,6,0),
          "nested ranges give two minimum exclusions and reuse the first shared circle");

    const mk_locate_range coa[] = {{0,0,7,7},{0,0,7,7},{4,0,7,7},{8,0,9,9}};
    const double h = sqrt(45.0);   /* (2, +/-sqrt(45)) meets all four. */
    const witness c[] = {{1,5,-1,2,-h,0},{1,5,1,2,h,0}};
    CHECK(solve(coa,4,0,c,2,8*DBL_EPSILON),
          "three distinct coaxial circles and a duplicate give two crossings of depth four");
}

static void intersection_rows(void)
{
    const mk_locate_range external[] = {{0,0,5,5},{6,8,5,5}};
    const mk_locate_range internal[] = {{0,0,10,10},{3,4,5,5}};
    const mk_locate_range axial[] = {{0,0,1,1},{2,0,1,1}};
    const witness a = {1,3,0,3,4,0}, b = {1,3,0,6,8,0}, c = {1,3,0,1,0,0};
    CHECK(solve(external,2,0,&a,1,0) && solve(internal,2,0,&b,1,0) &&
          solve(axial,2,0,&c,1,0),
          "external, internal and horizontal tangencies have one two-circle witness each");

    /* (6+4h)^2+(8-3h)^2 = 100+25h^2. Shifting the first center by 3h^2
       in x changes that excess to -11h^2-24h^3+9h^4. Evaluate the small
       discriminant from this expansion, without subtracting two near 100s. */
    const double h = 0x1p-40, x = 6+4*h, y = 8-3*h, shift = 3*h*h;
    mk_locate_range near[] = {{0,0,5,5},{x,y,5,5}};
    int outer = solve(near,2,0,NULL,0,0);
    near[0].x = shift;
    double dx = x-shift, mx = (x+shift)/2, my = y/2;
    double g = h*sqrt(11+24*h-9*h*h)/(2*hypot(dx,y));
    const witness split[] = {{1,3,-1,mx+y*g,my-dx*g,0},{1,3,1,mx-y*g,my+dx*g,0}};
    const mk_locate_range just_out[] = {{0,0,1,1},{2,h,1,1}};
    CHECK(outer && solve(near,2,0,split,2,8*DBL_EPSILON) && solve(just_out,2,0,NULL,0,0),
          "squared distances that round to tangency give zero crossings outside and two inside");

    /* The two annuli have no feasible point on y=0; their four pairs of
       boundaries cross once above it and once below it. */
    const mk_locate_range ann[] = {{-3,0,4,5},{3,0,4,5}};
    double y0 = sqrt(7.0), y1 = 1.25*y0;
    const witness edge[] = {{0,2,-1,0,-y0,0},{0,2,1,0,y0,0},
                            {0,3,-1,-0.75,-y1,0},{0,3,1,-0.75,y1,0},
                            {1,2,-1,0.75,-y1,0},{1,2,1,0.75,y1,0},
                            {1,3,-1,0,-4,0},{1,3,1,0,4,0}};
    CHECK(solve(ann,2,0,edge,8,8*DBL_EPSILON),
          "two disconnected annular overlaps have all eight inner and outer crossings");

    /* The distances squared from the third center are 12 -/+ 6 sqrt(7/2).
       The first range on that center accepts only the counterclockwise root,
       the second only the clockwise root. */
    mk_locate_range three[] = {{0,0,3,3},{2,2,3,3},{0,3,0.5,1}};
    double q = sqrt(3.5);
    const witness roots[] = {{1,3,1,1-q,1+q,0},{1,3,-1,1+q,1-q,0}};
    int ccw = solve(three,3,0,roots,1,8*DBL_EPSILON);
    three[2] = (mk_locate_range){0,3,1,5};
    CHECK(ccw && solve(three,3,0,roots+1,1,8*DBL_EPSILON),
          "a third annulus distinguishes the two irrational intersections on a diagonal");
}

static void outlier_rows(void)
{
    const mk_locate_range r[] = {{0,0,5,5},{6,0,5,5},{0,8,5,5},{30,20,0,1},{-30,-20,1,2}};
    witness want = {1,3,1,3,4,0};
    int good = 1;
    for (size_t f = 0; f <= 2; f++) {
        want.omitted = f == 0 ? 0u : f == 1 ? 8u : 24u;
        good &= solve(r,3+f,f,&want,1,0);
    }
    CHECK(good, "three independent ranges meet at (3,4) with zero, one or two isolated bad readings");

    const mk_locate_range ties[] = {{-4,0,0,1},{4,0,0,1},{0,0,0,8}};
    const witness six[] = {{1,1,-1,-5,0,2},{1,1,1,-3,0,2},
                           {3,3,-1,3,0,1},{3,3,1,5,0,1},
                           {5,5,-1,-8,0,3},{5,5,1,8,0,3}};
    mk_locate_result base = {0}, repeat = {0};
#ifdef _OPENMP
    int saved = omp_get_max_threads();
    omp_set_num_threads(1);
#endif
    good = !mk_locate2(ties,3,2,&base) && matches(&base,3,six,6,0);
#ifdef _OPENMP
    omp_set_num_threads(4);
#endif
    good &= !mk_locate2(ties,3,2,&repeat) && matches(&repeat,3,six,6,0);
#ifdef _OPENMP
    omp_set_num_threads(saved);
#endif
    if (good) {
        good = !memcmp(base.point,repeat.point,6*sizeof(*base.point)) &&
               !memcmp(base.excluded,repeat.excluded,6*base.stride) &&
               !memcmp(base.best,repeat.best,2*sizeof(*base.best));
    }
    CHECK(good, "six feasible extrema give exactly two tied best exclusions, byte-identical on repeat");
    mk_locate2_free(&base);
    mk_locate2_free(&repeat);
}

/* On fixtures of at most five readings each subset fits in an unsigned and
   the family of all subsets fits in one 64-bit word. */
typedef struct { size_t k, f; uint64_t seen; int bad; } family;

static int collect(const size_t *omitted, size_t n, void *arg)
{
    family *p = arg;
    if (n != p->f || (n && !omitted)) return p->bad = 1;
    unsigned mask = 0;
    for (size_t i = 0; i < n; i++) {
        if (omitted[i] >= p->k || (i && omitted[i-1] >= omitted[i])) return p->bad = 1;
        mask |= 1u << omitted[i];
    }
    uint64_t member = UINT64_C(1) << mask;
    if (p->seen & member) return p->bad = 1;
    p->seen |= member;
    return 0;
}

static int family_is(const mk_locate_range *r, size_t k, size_t f, uint64_t want)
{
    mk_locate_result out = {0};
    family found = {k,f,0,0};
    int ok = !mk_locate2(r,k,f,&out) && !mk_locate2_quorums(&out,collect,&found) &&
             !found.bad && found.seen == want;
    mk_locate2_free(&out);
    return ok;
}

static void quorum_row(void)
{
    const mk_locate_range ties[] = {{-4,0,0,1},{4,0,0,1},{0,0,0,8}};
    const mk_locate_range clusters[] = {{-7,1,0,0},{-7,1,0,0},{-7,1,0,0},
                                        {7,1,0,0},{7,1,0,0}};
    /* In the tie, masks 1 and 2 both generate mask 3. At the separate
       clusters, only their shallower witness generates mask 7. */
    uint64_t all_pairs = (UINT64_C(1)<<3) | (UINT64_C(1)<<5) | (UINT64_C(1)<<6);
    uint64_t four = (UINT64_C(1)<<7) | (UINT64_C(1)<<25) |
                    (UINT64_C(1)<<26) | (UINT64_C(1)<<28);
    CHECK(family_is(ties,3,2,all_pairs) && family_is(clusters,5,3,four) &&
          family_is(clusters,3,0,1) && family_is(clusters,5,0,0),
          "each feasible exact-size exclusion set occurs once, including those unique to a shallower witness");
}

static void count_rows(void)
{
    const mk_locate_range r[] = {{-3,0,4,5},{3,0,4,5}};
    int ok = 1;
    for (int i = -12; i <= 12; i++) {
        for (int j = -12; j <= 12; j++) {
            int left = (i+6)*(i+6) + j*j, right = (i-6)*(i-6) + j*j;
            size_t depth = (size_t)(64 <= left && left <= 100) + (64 <= right && right <= 100);
            ok &= count_is(r,2,0.5*i,0.5*j,depth);
        }
    }
    const double h = 0x1p-40;
    const mk_locate_range closed[] = {{0,0,1,1},{h*h,0,1,1}};
    /* At (1,h) the squared distances are 1+h^2 and 1-h^2+h^4. */
    CHECK(ok && count_is(closed,2,1,h,0) && count_is(closed,2,1,0,1),
          "625 continuous membership queries agree with integer squared distances, including the holes and boundaries");

    /* Exact witnesses remain distinct even when their displayed ordinates
       coincide. The midpoint lies inside both equality circles' holes. */
    const double high = 0x1p100;
    const mk_locate_range shifted[] = {{0,high,2,2},{2,high,2,2}};
    const witness same[] = {{1,3,-1,1,high,0},{1,3,1,1,high,0}};
    CHECK(solve(shifted,2,0,same,2,0) && count_is(shifted,2,1,high,0),
          "two distinct intersections round to the same coordinates and their rounded midpoint satisfies neither circle");
}

/* Fix the target by three equal ranges whose centers form a right triangle.
   Further ranges contain it strictly. A remote reading is disjoint from
   every other reading, so deleting exactly the planted readings is unique. */
static unsigned draw(unsigned bound)
{
    return (unsigned)((1+t_rand())*0.5*bound);
}

static void place(unsigned *perm, unsigned k, unsigned role, unsigned pos)
{
    for (unsigned i = 0; i < k; i++) {
        if (perm[i] == pos) {
            perm[i] = perm[role];
            perm[role] = pos;
            return;
        }
    }
}

static int trial(unsigned rep)
{
    enum { k = 11 };
    unsigned f = rep%3, perm[k];
    int tx = (int)draw(41)-20, ty = (int)draw(41)-20;
    int sx = draw(2) ? 1 : -1, sy = draw(2) ? 1 : -1;
    int binade[] = {0,-700,700,0};
    double unit = ldexp(1.0,binade[rep%4]);
    mk_locate_range r[k];
    for (unsigned i = 0; i < k; i++) perm[i] = i;
    for (unsigned n = k; n > 1; n--) {
        unsigned p = draw(n), t = perm[n-1];
        perm[n-1] = perm[p];
        perm[p] = t;
    }
    if (rep == 1) place(perm,k,k-1,8);
    if (rep == 2) {
        place(perm,k,k-2,7);
        place(perm,k,k-1,10);
    }
    if (rep == 5) {
        place(perm,k,k-2,7);
        place(perm,k,k-1,8);
    }
    unsigned missed = 0, first = k, second = k;
    int center_x[k], center_y[k];
    for (unsigned i = 0; i < k; i++) {
        unsigned j = perm[i];
        int dx, dy, lo, hi;
        if (i < 3) {
            dx = i == 1 ? 3*sx : -3*sx;
            dy = i == 2 ? 4*sy : -4*sy;
            lo = hi = 5;
            if (j < first) { second = first; first = j; }
            else if (j < second) second = j;
        } else if (i < k-f) {
            /* A rotated (3,4,5) or (5,12,13) triple, with open margin. */
            int large = (int)draw(2), swap = (int)draw(2);
            int a = large ? 5 : 3, b = large ? 12 : 4, d = large ? 13 : 5;
            dx = (draw(2) ? 1 : -1)*(swap ? b : a);
            dy = (draw(2) ? 1 : -1)*(swap ? a : b);
            lo = d-1-(int)draw(3);
            hi = d+1+(int)draw(3);
        } else {
            dx = (i == k-1 ? 1 : -1)*(80+(int)draw(20));
            dy = (int)draw(21)-10;
            lo = 0; hi = 2;
            missed |= 1u << j;
        }
        center_x[j] = tx+dx;
        center_y[j] = ty+dy;
        r[j] = (mk_locate_range){unit*center_x[j],unit*center_y[j],unit*lo,unit*hi};
    }
    int cross = (center_x[second]-center_x[first])*(ty-center_y[first]) -
                (center_y[second]-center_y[first])*(tx-center_x[first]);
    witness w = {2*first+1,2*second+1,(cross>0)-(cross<0),unit*tx,unit*ty,missed};
    /* These Pythagorean fixtures have representable coordinates at every scale. */
    return solve(r,k,f,&w,1,0) && count_is(r,k,unit*tx,unit*ty,k-f);
}

static void random_row(void)
{
    int ok = 1;
    t_state = 0xb84d754a1d2036e7ULL;
    for (unsigned i = 0; i < 24; i++) ok &= trial(i);
    CHECK(ok, "24 seeded sets recover every planted reading among 11 shuffled indices at three binary scales");
}

/* Keep an owned result with nonzero depth so a refused replacement can be
   checked, including the bytes of the candidate, mask and best arrays. */
static int refuses(const mk_locate_range *r, size_t k, size_t f)
{
    mk_locate_result out = {0};
    const mk_locate_range seed = {1,-2,0,4};
    const witness pair[] = {{1,1,-1,-3,-2,0},{1,1,1,5,-2,0}};
    int ok = !mk_locate2(&seed,1,0,&out) && matches(&out,1,pair,2,0);
    if (ok) {
        unsigned char object[sizeof out], points[2*sizeof(*out.point)], masks[2];
        size_t best;
        memcpy(object,&out,sizeof out);
        memcpy(points,out.point,sizeof points);
        memcpy(masks,out.excluded,sizeof masks);
        memcpy(&best,out.best,sizeof best);
        ok = mk_locate2(r,k,f,&out) == -1 && !memcmp(object,&out,sizeof out) &&
             !memcmp(points,out.point,sizeof points) && !memcmp(masks,out.excluded,sizeof masks) &&
             best == out.best[0];
    }
    mk_locate2_free(&out);
    return ok;
}

static int count_refuses(const mk_locate_range *r, size_t k, double x, double y)
{
    size_t count = 37;
    return mk_locate2_count(r,k,x,y,&count) == -1 && count == 37;
}

static void refusal_rows(void)
{
    const mk_locate_range disk = {0,0,0,2};
    const mk_locate_range wrong_ranges[] = {{0,0,2,1},{1,3,-1,2},{NAN,0,0,1},
                                             {0,INFINITY,0,1},{0,0,NAN,1},{0,0,0,INFINITY}};
    int ok = 1;
    for (size_t i = 0; i < sizeof wrong_ranges / sizeof *wrong_ranges; i++)
        ok &= refuses(wrong_ranges+i,1,0) && count_refuses(wrong_ranges+i,1,0,0);
    CHECK(ok, "reversed, negative and nonfinite ranges refuse and preserve populated outputs");

    CHECK(refuses(&disk,1,1) && refuses(&disk,1,2) && refuses(&disk,0,0) &&
          refuses(NULL,1,0) && refuses(&disk,SIZE_MAX,0) && mk_locate2(&disk,1,0,NULL) == -1 &&
          count_refuses(NULL,1,0,0) && count_refuses(&disk,0,0,0) &&
          count_refuses(&disk,1,NAN,0) && count_refuses(&disk,1,0,INFINITY) &&
          mk_locate2_count(&disk,1,0,0,NULL) == -1,
          "zero quorum, missing arguments, oversized arrays and nonfinite queries refuse atomically");

    const mk_locate_range tiny = {0,0,DBL_TRUE_MIN,DBL_TRUE_MIN};
    const witness endpoints[] = {{1,1,-1,-DBL_TRUE_MIN,0,0},{1,1,1,DBL_TRUE_MIN,0,0}};
    const mk_locate_range edge = {0x1p188,0,1,1}, wide = {0x1p189,0,1,1};
    const witness rounded[] = {{1,1,-1,0x1p188,0,0},{1,1,1,0x1p188,0,0}};
    const mk_locate_range clipped[] = {{DBL_MAX,0,DBL_MAX,DBL_MAX},{0,0,0,0}};
    const witness origin = {1,3,0,0,0,0};
    CHECK(solve(&tiny,1,0,endpoints,2,0) && solve(&edge,1,0,rounded,2,0) &&
          refuses(&wide,1,0) && count_refuses(&disk,1,0x1p200,0) &&
          refuses(clipped,1,0) && solve(clipped,2,0,&origin,1,0),
          "subnormal radii and 189-bit grids work, wider grids and feasible display overflow refuse");

    mk_locate_result out = {0};
    const mk_locate_range isolated = {3,7,0,0};
    const witness one = {1,1,0,3,7,0};
    ok = !mk_locate2(&tiny,1,0,&out) && matches(&out,1,endpoints,2,0) &&
         !mk_locate2(&isolated,1,0,&out) && matches(&out,1,&one,1,0);
    mk_locate2_free(&out);
    ok &= !out.point && !out.best && !out.excluded && !out.npoint && !out.nbest &&
          !out.depth && !out.stride && !out.k && !out.f;
    if (ok) mk_locate2_free(&out);
    mk_locate2_free(NULL);
    CHECK(ok, "a successful replacement owns the new witnesses and release clears the result for reuse");
}

int main(void)
{
    boundary_rows();
    intersection_rows();
    outlier_rows();
    quorum_row();
    count_rows();
    random_row();
    refusal_rows();
    return wrong;
}
