/* Analytic distances on faceted surfaces. Shape dimensions, tolerances and
   visit budgets below are MADE UP test inputs. No random draws. */
#include "../include/mk_mmeas.h"
#include "t.h"
#ifdef _OPENMP
#include <omp.h>
#endif

static int bracket(mk_mmeas_distance s, double exact, double tol)
{
    return s.hausdorff_lower >= 0 && s.hausdorff_lower <= exact && exact <= s.hausdorff_upper &&
           (long double)s.hausdorff_upper-(long double)s.hausdorff_lower <= (long double)tol;
}

static void vertex_checks(void)
{
    const double xyz[] = {0,0,0, 1,0,0, 0,1,0, 0,0,1};
    const int tet[] = {0,2,1, 0,1,3, 1,2,3, 2,0,3};
    int reverse[12], bad[12];
    for (int i = 0; i < 4; ++i) {
        reverse[3*i] = tet[3*i]; reverse[3*i+1] = tet[3*i+2]; reverse[3*i+2] = tet[3*i+1];
    }
    memcpy(bad,tet,sizeof bad); bad[1] = 1; bad[2] = 2;
    const double p[] = {0.25,0.25,0.125, -0.25,0.25,0.25, 0.25,0.25,0};
    const int one[] = {0,1,2};
    mk_mmeas_mesh b = {4,4,xyz,tet}, a = {3,1,p,one};
    mk_mmeas_hit x[3] = {0}, y[3] = {0}, saved[3];
    int sign = -1, other = -1;
    mk_mmeas_status rc = mk_mmeas_vertices(&a,&b,x,&sign);
    b.T = reverse;
    mk_mmeas_status rr = mk_mmeas_vertices(&a,&b,y,&other);
    CHECK(rc == MK_MMEAS_OK && rr == MK_MMEAS_OK && sign && other &&
          x[0].distance == -0.125 && y[0].distance == -0.125 &&
          x[1].distance == 0.25 && y[1].distance == 0.25 &&
          x[2].distance == 0 && !signbit(x[2].distance),
          "closed target gives signed distances for both windings and positive zero on the face");
    CHECK(rc == MK_MMEAS_OK && x[0].triangle == 0 && x[1].triangle == 3 && x[2].triangle == 0,
          "vertex map retains each nearest target face's original index");
    const double want[3][3] = {{0.25,0.25,0},{0,0.25,0.25},{0.25,0.25,0}};
    int projected = rc == MK_MMEAS_OK;
    for (int j = 0; j < 3; ++j) for (int k = 0; k < 3; ++k) projected &= x[j].point[k] == want[j][k];
    /* Every contribution to the far displacement and this foot is exactly
       representable. The tangential part survives cancellation in the dots. */
    const double oblique[] = {0,0,0, 3,2,3, 5,-1,2};
    const double normal[] = {7,9,-13}, foot[] = {2.875,-0.25,1.375};
    double queries[12];
    memcpy(queries,oblique,sizeof oblique);
    for (int k = 0; k < 3; ++k) queries[9+k] = scalbn(normal[k],45)+foot[k];
    mk_mmeas_mesh sheet = {3,1,oblique,one}, probe = {4,1,queries,one};
    mk_mmeas_hit far[4] = {0};
    int far_sign;
    projected &= mk_mmeas_vertices(&probe,&sheet,far,&far_sign) == MK_MMEAS_OK;
    for (int k = 0; k < 3; ++k) projected &= far[3].point[k] == foot[k];
    CHECK(projected,"closest points retain the analytic face coordinates at ordinary and distant oblique queries");
    b.nt = 1; b.T = tet;
    rc = mk_mmeas_vertices(&a,&b,y,&other);
    CHECK(rc == MK_MMEAS_OK && other == 0 && y[0].distance == 0.125 &&
          fabs(y[1].distance-sqrt(0.125)) < 1e-15 && y[2].distance == 0,
          "open target gives unsigned distances on its face and beyond its edge");
    b.nt = 4; b.T = bad;
    memset(y,0x5a,sizeof y); memcpy(saved,y,sizeof y); other = 29;
    rc = mk_mmeas_vertices(&a,&b,y,&other);
    CHECK(rc == MK_MMEAS_ORIENTATION && other == 29 && !memcmp(y,saved,sizeof y),
          "signed vertex map refuses a flipped face and preserves both output objects");
}

static void batch_check(void)
{
    enum { n = 133 };
    const int one[] = {0,1,2};
    const double plane[] = {0,0,0, 2,0,0, 0,2,0};
    double p[3*n];
    for (int i = 0; i < n; ++i) {
        p[3*i] = (double)(1+(7*i)%13)/32;
        p[3*i+1] = (double)(1+(i*i)%17)/32;
        p[3*i+2] = -(double)(1+i%7)/8;
    }
    mk_mmeas_mesh a = {n,1,p,one}, b = {3,1,plane,one};
    mk_mmeas_hit x[n], y[n];
    int sx = -1, sy = -1;
#ifdef _OPENMP
    int threads = omp_get_max_threads();
    omp_set_num_threads(1);
#endif
    mk_mmeas_status rc = mk_mmeas_vertices(&a,&b,x,&sx);
#ifdef _OPENMP
    omp_set_num_threads(4);
#endif
    mk_mmeas_status rr = mk_mmeas_vertices(&a,&b,y,&sy);
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    int ok = rc == MK_MMEAS_OK && rr == MK_MMEAS_OK && sx == 0 && sy == 0 && !memcmp(x,y,sizeof x);
    if (ok) for (int i = 0; i < n; ++i) ok &= x[i].distance == -p[3*i+2] && x[i].triangle == 0 &&
        x[i].point[0] == p[3*i] && x[i].point[1] == p[3*i+1] && x[i].point[2] == 0;
    CHECK(ok,"all 133 vertex records, including padding and isolated source vertices, agree across thread counts");
}

/* A 3-4-5 right triangle, its vertical side walls extending from z=0 to
   z=1/4. On the floor d is distance to its boundary. The set d >= t is a
   similar triangle of area fraction (1-t)^2; E[d]=1/3 and E[d^2]=1/6.
   On any wall d=z. Floor area 6, total wall area 3. */
static void wall_checks(void)
{
    const double v[] = {0,0,0, 4,0,0, 0,3,0, 0,0,0.25, 4,0,0.25, 0,3,0.25};
    const int floor[] = {0,1,2}, walls[] = {0,1,4, 0,4,3, 1,2,5, 1,5,4, 2,0,3, 2,3,5};
    const mk_mmeas_mesh a = {3,1,v,floor}, b = {6,6,v,walls};
    const double tol = 0.025;
    const size_t budget = 30000;
    mk_mmeas_distance x = {0}, y = {0}, z = {0};
    mk_mmeas_status rx = mk_mmeas_directed(&a,&b,tol,budget,&x);
    mk_mmeas_status ry = mk_mmeas_directed(&b,&a,tol,budget,&y);
    mk_mmeas_status rz = mk_mmeas_symmetric(&b,&a,tol,budget,&z);
    CHECK(rx == MK_MMEAS_OK && bracket(x,1,tol) && x.hausdorff_lower > 0.95,
          "distance peaks at the floor's interior incenter while all three corner distances are zero");
    CHECK(ry == MK_MMEAS_OK && rz == MK_MMEAS_OK && bracket(y,0.25,tol) && bracket(z,1,tol),
          "the reverse wall distance is one quarter and the symmetric maximum encloses one");
    CHECK(rx == MK_MMEAS_OK && ry == MK_MMEAS_OK && fabs(x.mean-1.0/3) <= tol && fabs(x.rms-sqrt(1.0/6)) <= tol &&
          fabs(y.mean-0.125) <= tol && fabs(y.rms-0.25/sqrt(3)) <= tol,
          "area integrals of distance and squared distance agree with the floor and wall laws");
    CHECK(rz == MK_MMEAS_OK && fabs(z.mean-19.0/72) < 0.012 && fabs(z.rms-sqrt(17.0)/12) < 0.012,
          "symmetric mean and RMS weight the floor and walls by their unequal areas");
    mk_mmeas_distance sentinel = {11,12,13,14};
    x = sentinel;
    rx = mk_mmeas_directed(&a,&b,tol,1,&x);
    CHECK(rx == MK_MMEAS_LIMIT,"one visited cell cannot certify the interior peak and reports exhaustion");
    CHECK(rx == MK_MMEAS_LIMIT && !memcmp(&x,&sentinel,sizeof x),
          "an exhausted subdivision leaves the caller's previous result intact");
}

static void affine_checks(void)
{
    const int one[] = {0,1,2};
    const double plane[] = {-2,-2,0, 12,-2,0, -2,12,0};
    const double split[] = {0,0,1, 1,0,1, 0,1,1, 2,0,3, 4,0,3, 2,2,3};
    const int faces[] = {0,1,2,3,4,5};
    mk_mmeas_mesh b = {3,1,plane,one}, a = {6,2,split,faces};
    mk_mmeas_distance s = {0};
    double tol = 1e-8;
    mk_mmeas_status rc = mk_mmeas_directed(&a,&b,tol,2,&s);
    CHECK(rc == MK_MMEAS_OK && bracket(s,3,tol) && fabs(s.mean-2.6) <= tol && fabs(s.rms-sqrt(7.4)) <= tol,
          "two constant gaps one and three on faces of area ratio one to four have the area-weighted mean and RMS");
    const double slope[] = {0,0,0, 1,0,0, 0,1,3};
    a = (mk_mmeas_mesh){3,1,slope,one};
    rc = mk_mmeas_directed(&a,&b,tol,1,&s);
    CHECK(rc == MK_MMEAS_OK && bracket(s,3,tol) && fabs(s.mean-1) <= tol && fabs(s.rms-sqrt(1.5)) <= tol,
          "linearly rising gap integrates its square on one triangle without refinement");
    const double base[] = {1000000,-2000000,500000, 1000003,-2000000,500000, 1000000,-1999996,500000};
    double moved[9];
    memcpy(moved,base,sizeof moved);
    for (int i = 0; i < 3; ++i) moved[3*i+2] += 0.375;
    a = (mk_mmeas_mesh){3,1,base,one}; b = (mk_mmeas_mesh){3,1,moved,one};
    rc = mk_mmeas_symmetric(&a,&b,tol,1,&s);
    CHECK(rc == MK_MMEAS_OK && bracket(s,0.375,tol) && fabs(s.mean-0.375) <= tol && fabs(s.rms-0.375) <= tol,
          "translated copies far from the origin return their physical spacing in both directions");
    double unused[12] = {0,0,0, 1,0,0, 0,1,0, 1e100,0,0};
    a = (mk_mmeas_mesh){4,1,unused,one};
    b = (mk_mmeas_mesh){3,1,unused,one};
    rc = mk_mmeas_directed(&a,&b,tol,1,&s);
    CHECK(rc == MK_MMEAS_OK && bracket(s,0,tol) && s.mean <= tol && s.rms <= tol,
          "unused distant vertices leave the surface distance, integral and working precision unchanged");
}

/* All three points lie exactly in the thin target: x >= y/h and x <= 1.
   A poor nearest projection can cause an explicit accuracy refusal. It must
   never certify a positive lower bound for this zero Hausdorff distance. */
static void sliver_check(void)
{
    const double h = 0x1p-27, tol = h/1024;
    const double target[] = {0,0,0,1,0,0,1,h,0};
    const double source[] = {0.5,h/4,0, 0.625,h/4,0, 0.5,h*0.375,0};
    const int t[] = {0,1,2};
    mk_mmeas_mesh a = {3,1,source,t}, b = {3,1,target,t};
    mk_mmeas_distance old = {21,22,23,24}, d = old;
    mk_mmeas_status code = mk_mmeas_directed(&a,&b,tol,257,&d);
    CHECK((code == MK_MMEAS_OK && bracket(d,0,tol)) ||
          (code == MK_MMEAS_LIMIT && !memcmp(&d,&old,sizeof d)),
          "coplanar thin-face containment certifies zero or explicitly refuses the requested precision");
}

static void remote_query(void)
{
    const double target[] = {0,0,0, 1,0,0, 0,1,0, 0,0,1};
    const int tetra[] = {0,2,1, 0,1,3, 1,2,3, 2,0,3};
    const double query[] = {0.125,0.25,0.25, 0.25,-0.125,0.25, 0.25,0.25,0, 1e200,0,0};
    const int one[] = {0,1,2};
    mk_mmeas_mesh a = {4,1,query,one}, b = {4,4,target,tetra};
    mk_mmeas_hit h[4], saved[4];
    memset(h,0x3c,sizeof h); memcpy(saved,h,sizeof h);
    int signed_target = 17;
    mk_mmeas_status rc = mk_mmeas_vertices(&a,&b,h,&signed_target);
    CHECK(rc == MK_MMEAS_RANGE && signed_target == 17 && !memcmp(h,saved,sizeof h),
          "an unresolved remote query cannot change the nearest faces or signs of the other vertices");
}

static void rounded_tie(void)
{
    const double z = 0x1p32;
    const double vertices[] = {0,0,0, 1,0,0, 0,1,0, 1,1,0};
    const double queries[] = {0.875,0.875,z, 0.125,0.125,z, 0.75,0.625,z};
    const int faces[] = {0,1,2, 1,3,2}, one[] = {0,1,2};
    mk_mmeas_mesh a = {3,1,queries,one}, b = {4,2,vertices,faces};
    mk_mmeas_hit h[3] = {0};
    int sign = -1;
    mk_mmeas_status rc = mk_mmeas_vertices(&a,&b,h,&sign);
    int ok = rc == MK_MMEAS_OK && !sign;
    if (ok) for (int i = 0; i < 3; ++i) ok &= h[i].triangle == (i != 1) && h[i].distance == z &&
        h[i].point[0] == queries[3*i] && h[i].point[1] == queries[3*i+1] && h[i].point[2] == 0;
    /* A distant second target component makes all LOCAL squared distances
       round to zero. The physical feet still distinguish the closest face. */
    const double huge = 0x1p800;
    const double parts[] = {0,0,0, 1,0,0, 0,1,0, 0,0,1,
                            huge,0,0, 2*huge,0,0, huge,huge,0, huge,0,huge};
    const int tetra[] = {0,2,1, 0,1,3, 1,2,3, 2,0,3, 4,6,5, 4,5,7, 5,6,7, 6,4,7};
    const double local[] = {0.125,0.25,0.25, 0.25,-0.125,0.25, 0.25,0.25,0};
    a = (mk_mmeas_mesh){3,1,local,one}; b = (mk_mmeas_mesh){8,8,parts,tetra};
    rc = mk_mmeas_vertices(&a,&b,h,&sign);
    ok &= rc == MK_MMEAS_OK && sign && h[0].triangle == 3 && h[0].distance == -0.125 &&
          h[0].point[0] == 0 && h[1].triangle == 1 && h[1].distance == 0.125 && h[1].point[1] == 0;
    CHECK(ok,"both large and underflowed squared-distance ties retain the correct physical closest face and foot");
}

/* A query just above the inside of an oblique, well-shaped face has an
   ordinary closest point; so does a lifted copy of that face. */
static void oblique_near(void)
{
    const double t[] = {0,0,0, 1,0,0, 0.3,0.9,0.2};
    const int one[] = {0,1,2};
    const long double n[3] = {0, -0.2L, 0.9L}, len = sqrtl(0.85L);
    mk_mmeas_mesh b = {3,1,t,one};
    int ok = 1;
    for (int k = 12; k <= 44; k += 4) {
        double v[12];
        memcpy(v,t,sizeof t);
        for (int j = 0; j < 3; ++j)
            v[9+j] = (double)(0.3L*t[j] + 0.3L*t[3+j] + 0.4L*t[6+j] + ldexpl(1,-k)*n[j]/len);
        mk_mmeas_mesh a = {4,1,v,one};
        mk_mmeas_hit h[4];
        int sign;
        ok &= mk_mmeas_vertices(&a,&b,h,&sign) == MK_MMEAS_OK && h[3].triangle == 0 &&
              fabs(h[3].distance-ldexp(1,-k)) <= 1e-15;
        /* the same height beyond the oblique edge 1-2, in the face's plane */
        const long double e[3] = {-0.7L,0.9L,0.2L}, m[3] = {0,-0.2L/len,0.9L/len};
        long double w[3] = {e[1]*m[2]-e[2]*m[1], e[2]*m[0]-e[0]*m[2], e[0]*m[1]-e[1]*m[0]};
        long double wl = sqrtl(w[0]*w[0]+w[1]*w[1]+w[2]*w[2]);
        if (-0.5L*w[0] + 0.3L*w[1] + 0.2L/3*w[2] > 0) wl = -wl;
        for (int j = 0; j < 3; ++j) v[9+j] = (double)((t[3+j] + t[6+j])/2.0L + ldexpl(1,-k)*w[j]/wl);
        ok &= mk_mmeas_vertices(&a,&b,h,&sign) == MK_MMEAS_OK && h[3].triangle == 0 &&
              fabs(h[3].distance-ldexp(1,-k)) <= 1e-15;
    }
    double lifted[9];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        long double c = (t[j] + t[3+j] + t[6+j])/3.0L;
        lifted[3*i+j] = (double)(c + 0.5L*(t[3*i+j] - c) + 0x1p-28L*n[j]/len);
    }
    mk_mmeas_mesh a = {3,1,lifted,one};
    mk_mmeas_distance s;
    ok &= mk_mmeas_directed(&a,&b,1e-9,1u << 20,&s) == MK_MMEAS_OK && bracket(s,0x1p-28,1e-9);
    CHECK(ok,"queries 2^-12 to 2^-44 above an oblique face or beyond its edge, and a lifted face, are certified");
}

int main(void)
{
    oblique_near();
    vertex_checks();
    batch_check();
    wall_checks();
    affine_checks();
    sliver_check();
    remote_query();
    rounded_tie();
    return wrong;
}
