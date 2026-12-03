/* Closest segment pair against rational stationary points on the square's four sides and
   interior, plus exact binary64 fixtures for scale, translation and nearly parallel lines. */
#include "../include/mk_geom.h"
#include "t.h"

typedef struct { long long s, t, den, num; } exact_pair;
static void candidate(exact_pair *best, const int *u, const int *v, const int *w, long long s, long long t, long long den)
{
    if (den <= 0 || s < 0 || s > den || t < 0 || t > den) return;
    long long dist = 0;
    for (int k = 0; k < 3; ++k) {
        long long gap = den * w[k] + t * v[k] - s * u[k];
        dist += gap * gap;
    }
    /* All candidates are stationary along every free coordinate, so den divides dist.
       Coordinates in [-8,8] keep these integer distances and their comparisons in int64. */
    if (dist % den) abort();
    long long num = dist / den;
    if (!best->den || num * best->den < best->num * den ||
        (num * best->den == best->num * den &&
         (s * best->den < best->s * den || (s * best->den == best->s * den && t * best->den < best->t * den))))
        *best = (exact_pair){s, t, den, num};
}
static exact_pair oracle(const double x[4][3])
{
    int u[3], v[3], w[3];
    long long uu = 0, vv = 0, uv = 0, wu = 0, wv = 0;
    for (int k = 0; k < 3; ++k) {
        u[k] = (int)(x[1][k] - x[0][k]); v[k] = (int)(x[3][k] - x[2][k]); w[k] = (int)(x[2][k] - x[0][k]);
        uu += u[k] * u[k]; vv += v[k] * v[k]; uv += u[k] * v[k]; wu += w[k] * u[k]; wv += w[k] * v[k];
    }
    exact_pair b = {0, 0, 0, 0};
    for (int i = 0; i <= 1; ++i) {
        for (int j = 0; j <= 1; ++j) candidate(&b, u, v, w, i, j, 1);
        candidate(&b, u, v, w, i * vv, i * uv - wv, vv);
        candidate(&b, u, v, w, wu + i * uv, i * uu, uu);
    }
    candidate(&b, u, v, w, wu * vv - wv * uv, wu * uv - wv * uu, uu * vv - uv * uv);
    return b;
}
static int close_to(double x, double y)
{
    return x == y || (isfinite(x) && isfinite(y) && fabs(x - y) <= 8 * DBL_EPSILON * fmax(1, fabs(y)));
}
static int matches(const double x[4][3], double *errors)
{
    exact_pair r = oracle(x);
    double p[3], q[3], s, t, d2 = mk_closest_seg_seg(x[0], x[1], x[2], x[3], &s, &t, p, q);
    double den = (double)r.den, ss = (double)r.s / den, tt = (double)r.t / den, dd = (double)r.num / den;
    int ok = close_to(s, ss) && close_to(t, tt) && close_to(d2, dd) && s >= 0 && s <= 1 && t >= 0 && t <= 1;
    errors[0] = fmax(errors[0], fmax(fabs(s - ss), fabs(t - tt)));
    errors[1] = fmax(errors[1], fabs(d2 - dd));
    for (int k = 0; k < 3; ++k) {
        double a = (x[0][k] * (double)(r.den - r.s) + x[1][k] * (double)r.s) / den;
        double b = (x[2][k] * (double)(r.den - r.t) + x[3][k] * (double)r.t) / den;
        ok = ok && close_to(p[k], a) && close_to(q[k], b);
        errors[2] = fmax(errors[2], fmax(fabs(p[k] - a), fabs(q[k] - b)));
    }
    return ok;
}

int main(void)
{
    const double cases[][4][3] = {
        {{0,0,0},{4,0,0},{1,-3,0},{1,1,0}}, {{0,0,0},{4,0,0},{1,-3,2},{1,1,2}},
        {{4,0,0},{0,0,0},{1,2,0},{3,2,0}}, {{0,0,0},{4,0,0},{3,0,0},{1,0,0}},
        {{1,2,3},{1,2,3},{4,7,1},{4,7,1}}, {{1,2,3},{1,2,3},{0,0,1},{4,0,1}},
        {{0,0,1},{4,0,1},{1,2,3},{1,2,3}}, {{-6,1,0},{-3,-1,1},{5,3,4},{7,2,6}},
        {{0,0,0},{8,0,0},{6,2,0},{7,4,0}}, {{0,0,0},{8,0,0},{7,4,0},{6,2,0}}
    };
    const char *names[] = {"crossing", "skew", "offset parallel", "collinear overlap", "point-point", "point-segment",
                           "segment-point", "separated endpoints", "lower endpoint projection", "upper endpoint projection"};
    double errors[3] = {0};
    for (size_t i = 0; i < sizeof cases / sizeof *cases; ++i)
        CHECK(matches(cases[i], errors), "segment pair %s against exact rational result", names[i]);

    int ok = 1;
    for (int i = 0; i < 12000; ++i) {
        double x[4][3];
        for (int j = 0; j < 4; ++j) for (int k = 0; k < 3; ++k) x[j][k] = floor(8.5 * (t_rand() + 1)) - 8;
        if (i % 9 == 0) memcpy(x[1], x[0], sizeof x[0]);
        if (i % 13 == 0) memcpy(x[2], x[3], sizeof x[2]);
        if (!matches(x, errors)) ok = 0;
    }
    CHECK(ok, "12000 integer segment pairs against exact active-set distances, parameters and witnesses");
    double k = 0x1p49, z = 3, s, t, p[3], q[3];
    double a[3] = {0,0,0}, b[3] = {k,k-1,0}, c[3] = {-0.5,-0.5,z}, d[3] = {k+0.5,k-0.5,z};
    double dist = mk_closest_seg_seg(a,b,c,d,&s,&t,p,q);
    CHECK(dist == 9 && s == 0.5 && t == 0.5 && p[0] == 0.5*k && p[1] == 0.5*(k-1) && q[2] == 3,
          "nearly parallel skew lines with integer cross product one and interior minimum");
    c[2] = d[2] = 0;
    dist = mk_closest_seg_seg(a,b,c,d,&s,&t,p,q);
    CHECK(dist == 0 && s == 0.5 && t == 0.5 && !memcmp(p,q,sizeof p),
          "nearly parallel noncollinear lines cross at their midpoints");

    const int exps[] = {-1022, -900, -537, -500, -250, 0, 250, 500, 700, 900, 1018};
    ok = 1;
    for (size_t i = 0; i < sizeof exps / sizeof *exps; ++i) {
        int e = exps[i];
        double h = scalbn(1, e);
        const double x[4][3] = {{0,0,0},{4*h,0,0},{h,-3*h,h},{h,h,h}};
        dist = mk_closest_seg_seg(x[0],x[1],x[2],x[3],&s,&t,p,q);
        ok = ok && dist == scalbn(1, 2*e) && s == 0.25 && t == 0.75 &&
             p[0] == h && p[1] == 0 && p[2] == 0 && q[0] == h && q[1] == 0 && q[2] == h;
    }
    CHECK(ok, "same skew geometry across 2040 binary exponents, including underflow and overflow of squared distance");

    const double high = 0x1p52;
    double L[4][3] = {{0,2,5},{5,5,6},{2,4,4},{1,2,6}};
    for (int j = 0; j < 4; ++j) for (int i = 0; i < 3; ++i) L[j][i] += high;
    dist = mk_closest_seg_seg(L[0],L[1],L[2],L[3],&s,&t,p,q);
    CHECK(dist == 1.0/234 && s == 7.0/26 && t == 145.0/234 && !memcmp(p,q,sizeof p) &&
          p[0] == high+1 && p[1] == high+3 && p[2] == high+5,
          "translated skew pair retains squared gap 1/234 when its rounded witnesses coincide");
    const double H = DBL_MAX;
    double aa[3] = {-H,-H,0}, bb[3] = {H,H,0}, pt[3] = {3,4,1};
    dist = mk_closest_seg_seg(aa,bb,pt,pt,&s,&t,p,q);
#if LDBL_MAX_EXP >= 8 * (DBL_MAX_EXP + DBL_MANT_DIG + 2)
    CHECK(dist == 1.5 && s == 0.5 && t == 0 && p[0] == 3.5 && p[1] == 3.5 && p[2] == 0 && !memcmp(q,pt,sizeof q),
          "oblique point projection with overflowing double direction and sub-ulp parameter offset");
    aa[1] = bb[1] = 0;
    double cc[3] = {3,-H,1}, dd[3] = {3,H,1};
    dist = mk_closest_seg_seg(aa,bb,cc,dd,&s,&t,p,q);
    CHECK(dist == 1 && s == 0.5 && t == 0.5 && p[0] == 3 && p[1] == 0 && p[2] == 0 &&
          q[0] == 3 && q[1] == 0 && q[2] == 1,
          "two long skew segments with an interior witness unresolved by its rounded parameter");
    const double R = 0x1p900;
    const double mixed[4][3] = {{-R,3/R,0},{R,2,0},{-R,2,0},{R,0,0}};
    dist = mk_closest_seg_seg(mixed[0],mixed[1],mixed[2],mixed[3],&s,&t,p,q);
    CHECK(dist == 0 && s == 0.5 && t == 0.5 && p[0] == -0.75 && p[1] == 1 && !memcmp(p,q,sizeof p),
          "both line interpolants cancel at a crossing with x = -3/(4-3/R)");
#else
    CHECK(isnan(dist), "coordinate span exceeding the narrow long double exponent range is refused");
#endif
    double far[3] = {H,H,H}, nf[3] = {-H,-H,-H};
    dist = mk_closest_seg_seg(far,far,nf,nf,&s,&t,p,q);
    CHECK(isinf(dist) && dist > 0 && s == 0 && t == 0 && !memcmp(far,p,sizeof p) && !memcmp(nf,q,sizeof q),
          "finite endpoints farther apart than the squared-distance range retain their witnesses");

    double xx[4][3] = {{0,0,0},{4,0,0},{1,-3,2},{1,1,2}};
    for (int mask = 0, pass = 1; mask < 16; ++mask) {
        s = t = p[0] = q[0] = -9;
        dist = mk_closest_seg_seg(xx[0],xx[1],xx[2],xx[3],mask&1?&s:NULL,mask&2?&t:NULL,mask&4?p:NULL,mask&8?q:NULL);
        pass = pass && dist == 4 && s == (mask&1?0.25:-9) && t == (mask&2?0.75:-9) &&
               p[0] == (mask&4?1:-9) && q[0] == (mask&8?1:-9);
        if (mask == 15) CHECK(pass, "all sixteen combinations of optional outputs");
    }
    double sent[8] = {-1,-2,-3,-4,-5,-6,-7,-8}, out[8];
    const double invalid[] = {NAN, INFINITY, -INFINITY};
    ok = 1;
    for (int j = 0; j < 4; ++j) {
        const double *ptr[4] = {xx[0],xx[1],xx[2],xx[3]};
        ptr[j] = NULL;
        memcpy(out,sent,sizeof out);
        dist = mk_closest_seg_seg(ptr[0],ptr[1],ptr[2],ptr[3],out,out+1,out+2,out+5);
        ok = ok && isnan(dist) && !memcmp(out,sent,sizeof out);
        for (int h = 0; h < 3; ++h) for (int i = 0; i < 3; ++i) {
            double old = xx[j][i];
            xx[j][i] = invalid[h];
            memcpy(out,sent,sizeof out);
            dist = mk_closest_seg_seg(xx[0],xx[1],xx[2],xx[3],out,out+1,out+2,out+5);
            xx[j][i] = old;
            ok = ok && isnan(dist) && !memcmp(out,sent,sizeof out);
        }
    }
    CHECK(ok, "four null endpoints and every NaN or signed infinity leave all outputs untouched");
    dist = mk_closest_seg_seg(xx[0],xx[1],xx[2],xx[3],&s,&t,xx[2],xx[0]);
    CHECK(dist == 4 && xx[2][0] == 1 && xx[2][2] == 0 && xx[0][0] == 1 && xx[0][2] == 2,
          "point outputs may reuse input storage");
    const double end[4][3] = {{0,0,0},{2,0,0},{-2,-1,2},{-3,-2,3}};
    const double edge[4][3] = {{0,0,0},{8,0,0},{2,3,2},{3,5,4}};
    dist = mk_closest_seg_seg(end[0],end[1],end[2],end[3],&s,&t,NULL,NULL);
    ok = dist == 9 && s == 0 && t == 0;
    dist = mk_closest_seg_seg(edge[0],edge[1],edge[2],edge[3],&s,&t,NULL,NULL);
    ok = ok && dist == 13 && s == 0.25 && t == 0;
    dist = mk_closest_seg_seg(edge[2],edge[3],edge[0],edge[1],&s,&t,NULL,NULL);
    CHECK(ok && dist == 13 && s == 0 && t == 0.25,
          "separated corner and both endpoint projections with point outputs omitted");
    return wrong;
}
