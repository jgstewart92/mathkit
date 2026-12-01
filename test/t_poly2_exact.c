#include "../include/mk_poly2_exact.h"
#include "t.h"

static int prime(int x)
{
    for (int i = 2; i*i <= x; i++) if (x%i == 0) return 0;
    return 1;
}

int main(void)
{
    mk_poly2_i box[] = {{INT64_MIN,INT64_MIN},{INT64_MAX,INT64_MIN},
                        {INT64_MAX,INT64_MAX},{INT64_MIN,INT64_MAX}};
    mk_poly2_z expected = {5,{2,0,UINT32_MAX-3,UINT32_MAX,1}};
    mk_poly2_z a = mk_poly2_area2(box,4);
    int bad = mk_p2_cmp(a,expected) != 0 || mk_poly2_orientation(box,4) != 1;
    mk_poly2_i tmp = box[1]; box[1] = box[3]; box[3] = tmp;
    bad += mk_poly2_orientation(box,4) != -1 || mk_poly2_orientation(box,2) != 0 ||
           mk_poly2_orientation(NULL,1) != -2;
    CHECK(!bad, "integer signed twice-area and orientation, full int64 square: %d mismatches, bound 0", bad);

    mk_poly2_i p = {INT64_MAX-9,INT64_MAX-9}, b = {p.x+1,p.y}, c = {p.x,p.y+1};
    int side = mk_p2_iort(p,b,c);
    mk_poly2_i u = {0,0}, v = {INT64_C(1)<<52,(INT64_C(1)<<52)-1};
    mk_poly2_i z = {v.x+1,v.y+1}, small = {1,0}, above = {0,1};
    bad = side != 1 || mk_p2_iort(u,v,z) != 1 || mk_p2_iort(u,small,above) != 1;
    CHECK(!bad, "unit positive determinant on small, exactly representable and full-int64 translations: %d mismatches, bound 0", bad);

    mk_poly2_i rings[] = {{0,0},{8,0},{8,8},{0,8},{2,2},{6,2},{6,6},{2,6}};
    size_t stops[] = {4,8};
    mk_poly2_set s = {rings,8,stops,2};
    int boundary = mk_poly2_contains(s,MK_POLY2_NONZERO,(mk_poly2_i){4,0});
    bad = boundary != MK_POLY2_BOUNDARY ||
          mk_poly2_contains(s,MK_POLY2_EVEN_ODD,(mk_poly2_i){6,6}) != MK_POLY2_BOUNDARY ||
          mk_poly2_contains(s,MK_POLY2_NONZERO,(mk_poly2_i){9,0}) != MK_POLY2_OUTSIDE;
    CHECK(!bad, "point classification on edge, at a shared ray height, and beyond edge: %d mismatches, bound 0", bad);
    bad = mk_poly2_contains(s,MK_POLY2_NONZERO,(mk_poly2_i){3,3}) != MK_POLY2_INSIDE ||
          mk_poly2_contains(s,MK_POLY2_EVEN_ODD,(mk_poly2_i){3,3}) != MK_POLY2_OUTSIDE ||
          mk_poly2_contains(s,MK_POLY2_EVEN_ODD,(mk_poly2_i){1,5}) != MK_POLY2_INSIDE;
    CHECK(!bad, "winding two and winding one under both fill rules: %d mismatches, bound 0", bad);

    mk_poly2_i got = {0,0};
    mk_poly2_q q = {mk_p2_i(-3),mk_p2_i(3),mk_p2_i(2)};
    bad = mk_poly2_snap(q,&got) || got.x != -1 || got.y != 2;
    q = mk_p2_qi((mk_poly2_i){INT64_MAX,INT64_MIN});
    bad += mk_poly2_snap(q,&got) || got.x != INT64_MAX || got.y != INT64_MIN;
    q.y = mk_p2_sub(q.y,mk_p2_i(1));
    bad += mk_poly2_snap(q,&got) != -1 || got.x != INT64_MAX || got.y != INT64_MIN;
    q.w = mk_p2_i(0);
    bad += mk_poly2_snap(q,&got) != -1;
    CHECK(!bad, "nearest grid at signed half ties and int64 range endpoints: %d mismatches, bound 0", bad);

    mk_poly2_q qq[4] = {mk_p2_qi((mk_poly2_i){0,0}),mk_p2_qi((mk_poly2_i){1,0}),
                          {mk_p2_i(10),mk_p2_i(42),mk_p2_i(70)},
                          {mk_p2_i(0),mk_p2_i(1),mk_p2_i(11)}};
    /* det(1,0; 1/7,3/5) + det(1/7,3/5; 0,1/11) = 3/5 + 1/77. */
    size_t end = 4;
    mk_poly2_result rr = {qq,4,&end,1};
    mk_poly2_z n = {0}, d = {0};
    bad = mk_poly2_result_area2(&rr,&n,&d) || mk_p2_cmp(n,mk_p2_i(236)) || mk_p2_cmp(d,mk_p2_i(385));
    CHECK(!bad, "rational signed twice-area = %.0f/%.0f, expected 236/385", mk_p2_double(n),mk_p2_double(d));

    /* 160 disjoint triangles with double areas 1/p. Modulo each distinct
       prime p, just its own summand survives in the common numerator. */
    mk_poly2_q pts[3*160];
    size_t ends[160];
    int divisor = 1024;
    for (int k = 0; k < 160; k++) {
        do { divisor++; } while (!prime(divisor));
        pts[3*k] = mk_p2_qi((mk_poly2_i){2*k,0});
        pts[3*k+1] = mk_p2_qi((mk_poly2_i){2*k+1,0});
        pts[3*k+2] = (mk_poly2_q){mk_p2_i(2*k*divisor),mk_p2_i(1),mk_p2_i(divisor)};
        ends[k] = (size_t)(3*k+3);
    }
    rr = (mk_poly2_result){pts,480,ends,160};
    int status = mk_poly2_result_area2(&rr,&n,&d);
    bad = status != -2 || mk_p2_cmp(n,mk_p2_i(236)) || mk_p2_cmp(d,mk_p2_i(385));
    CHECK(!bad, "exact area needs >1600 denominator bits: status %d, expected -2; retained fraction %.0f/%.0f, expected 236/385",
          status, mk_p2_double(n),mk_p2_double(d));

    return wrong;
}
