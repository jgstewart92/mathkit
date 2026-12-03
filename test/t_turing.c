/* Two-species tests solve det(J-qD)=0 for both edges. At an interior
   stationary maximum differentiate the upper eigenvalue of the 2x2 matrix.
   These formulas do not call the kit's eigensolver or one-dimensional searches. */
#include <stdlib.h>
static int alloc_count, fail_at;
static void *test_malloc(size_t n)
{
    if (++alloc_count == fail_at) return NULL;
    return malloc(n);
}
#define malloc test_malloc
#include "../include/mk_turing.h"
#undef malloc
#include "t.h"

typedef struct { double lo, hi, k, rate; } expected;

static expected closed_form(const double J[4], double u, double v)
{
    long double a = J[0], b = J[1], c = J[2], d = J[3];
    long double h = v*a + u*d, det = a*d-b*c, p = (long double)u*v;
    long double disc = sqrtl(h*h-4*p*det);
    long double qlo = 2*det/(h+disc), qhi = (h+disc)/(2*p);
    long double delta = (long double)v-u, sum = (long double)v+u;
    long double q = (copysignl(sum*sqrtl(-b*c/p),delta) - (a-d))/delta;
    long double r = (h-2*p*q)/sum;
    return (expected){(double)sqrtl(qlo),(double)sqrtl(qhi),(double)sqrtl(q),(double)r};
}

static void check_model(const char *name, const double J[4], const double D[2], double hi)
{
    const mk_turing_system s = {2,J,D,1};
    const expected e = closed_form(J,D[0],D[1]);
    mk_turing_band band[3] = {{0}};
    mk_turing_peak p = {0};
    int count = -1;
    int rc = mk_turing_scan(&s,0,hi,37,band,3,&count,&p);
    CHECK(rc == 0 && count == 1 && p.mode == -1, "%s one unstable band over k in [0,%.5g]",name,hi);
    CHECK(rc == 0 && fabs(band[0].lo/e.lo-1) < 2e-12 && fabs(band[0].hi/e.hi-1) < 2e-12,
          "%s band edges %.14g %.14g; closed-form relative errors %.3g %.3g",
          name,band[0].lo,band[0].hi,band[0].lo/e.lo-1,band[0].hi/e.hi-1);
    CHECK(rc == 0 && fabs(p.k/e.k-1) < 3e-7 && fabs(p.wavelength*e.k/(2*T_PI)-1) < 3e-7 &&
          fabs(p.rate/e.rate-1) < 2e-12,
          "%s peak k %.12g wavelength %.12g rate %.14g; relative k and rate errors %.3g %.3g",
          name,p.k,p.wavelength,p.rate,p.k/e.k-1,p.rate/e.rate-1);
    double r0 = 0, r = 0, rhi = 0;
    CHECK(mk_turing_rate(&s,0,&r0) == 0 && r0 < 0 &&
          mk_turing_rate(&s,e.k*e.k,&r) == 0 && fabs(r-e.rate) < 2e-12 &&
          mk_turing_rate(&s,hi*hi,&rhi) == 0 && rhi < 0,
          "%s homogeneous and short waves decay; finite wavelengths grow",name);
}

static void kinetic_models(void)
{
    /* Murray (2003) II pp. 76–78, (2.3), (2.7), gamma=1.
       f=a-u+u²v, g=b-u²v, with u=a+b, v=b/u². */
    const double a = 0.1, b = 0.9, u = a+b, v = b/(u*u);
    const double J[] = {-1+2*u*v,u*u,-2*u*v,-u*u}, D[] = {1,20};
    check_model("Schnakenberg",J,D,1.1);

    /* Gierer and Meinhardt (1972) p. 33, (15a,b); Murray II (2.4).
       f=s-mu*A+c*A²/H, g=r*A²-nu*H. The numerical coefficients are
       synthetic. All five kinetic coefficients are positive. */
    const double source = 0.1, mu = 1.5, c = 0.7, r = 1, nu = 2;
    const double A = (source + c*nu/r)/mu, H = r*A*A/nu;
    const double G[] = {-mu+2*c*A/H,-c*A*A/(H*H),2*r*A,-nu}, E[] = {0.5,12};
    check_model("Gierer-Meinhardt",G,E,2);

    /* A positive band narrower than a single cell by eighteen orders of
       magnitude. At the determinant minimum the leading root is positive. */
    const double tiny[] = {1e24,2e25};
    const mk_turing_system narrow = {2,J,tiny,1};
    expected n = closed_form(J,tiny[0],tiny[1]);
    int count = 0;
    mk_turing_peak p = {0};
    mk_turing_band bands[2] = {{0}};
    int rc = mk_turing_scan(&narrow,0,1e7,8,bands,2,&count,&p);
    CHECK(rc == 0 && count == 1 && fabs(bands[0].lo/n.lo-1) < 2e-11 &&
          fabs(bands[0].hi/n.hi-1) < 2e-11 && p.rate > 0,
          "two-species sub-grid band on [0,1e7], edges %.12g %.12g",bands[0].lo,bands[0].hi);
}

static void full_and_modes(void)
{
    /* Simultaneous similarity S=[[1,1],[0,1]] transforms the diagonal
       diffusion example. Transposing D alone changes its spectrum. */
    const double J[] = {0.8,1,-1.8,-1}, D[] = {1,20};
    const double K[] = {-1,1,-1.8,0.8}, E[] = {1,19,0,20};
    const mk_turing_system s = {2,J,D,1}, f = {2,K,E,0};
    double worst = 0;
    int good = 1;
    for (int j = 0; j <= 30; ++j) {
        double q = j/20.0, x, y;
        if (mk_turing_rate(&s,q,&x) || mk_turing_rate(&f,q,&y)) good = 0;
        else worst = fmax(worst,fabs(x-y));
    }
    CHECK(good && worst < 5e-12,"full nonsymmetric cross diffusion, simultaneous similarity, max rate error %.3g",worst);

    const double osc[] = {-4,0,0,0,-1,-7,0,7,-1}, diffusion[] = {1,0.4,0.4};
    const mk_turing_system wave = {3,osc,diffusion,1};
    double rate = 0;
    CHECK(mk_turing_rate(&wave,0.5,&rate) == 0 && fabs(rate+1.2) < 2e-14,
          "leading complex pair, real rate %.14g, angular frequency 7",rate);

    const double j[] = {1}, d[] = {0.5}, q[] = {2,0.5,3,0.5,8};
    mk_turing_system one = {1,j,d,1};
    double rates[5] = {0};
    int ids[5] = {0}, ng = -1;
    mk_turing_peak p = {0};
    int rc = mk_turing_spectrum(&one,q,5,rates,ids,&ng,&p);
    CHECK(rc == 0 && ng == 2 && ids[0] == 1 && ids[1] == 3 && rates[0] == 0 &&
          rates[1] == 0.75 && rates[2] == -0.5 && rates[3] == 0.75 && rates[4] == -3,
          "mesh q in supplied order; neutral excluded, repeated growing modes retained");
    CHECK(rc == 0 && p.mode == 1 && p.rate == 0.75 && p.k == sqrt(0.5) &&
          fabs(p.wavelength*p.k/(2*T_PI)-1) < 4e-15,
          "mesh fastest tie selects first index and gives wavelength 2 pi/k");
    const double Q[] = {4,0,4};
    rc = mk_turing_spectrum(&one,Q,3,rates,ids,&ng,&p);
    CHECK(rc == 0 && ng == 1 && ids[0] == 1 && p.mode == 1 && p.k == 0 &&
          p.rate == 1 && p.wavelength == HUGE_VAL,"homogeneous growing mode has infinite wavelength");

    /* Two uncoupled kinetics with the second band's k six times as large
       and its growth rate 1.5 times as large (a second timescale). */
    const double twoJ[] = {0.8,1,0,0,-1.8,-1,0,0,0,0,1.2,1.5,0,0,-2.7,-1.5};
    const double twoD[] = {1,20,1.5/36,30.0/36};
    const mk_turing_system two = {4,twoJ,twoD,1};
    expected truth = closed_form(J,1,20);
    mk_turing_band bands[3] = {{0}};
    rc = mk_turing_scan(&two,0,6,83,bands,3,&ng,&p);
    CHECK(rc == 0 && ng == 2 && fabs(bands[0].lo/truth.lo-1) < 2e-12 &&
          fabs(bands[0].hi/truth.hi-1) < 2e-12 && fabs(bands[1].lo/(6*truth.lo)-1) < 2e-12 &&
          fabs(bands[1].hi/(6*truth.hi)-1) < 2e-12 && fabs(p.k/(6*truth.k)-1) < 3e-7 &&
          fabs(p.rate/(1.5*truth.rate)-1) < 2e-12,"four species, two disjoint bands; global fastest is in second");
    bands[1] = (mk_turing_band){-7,-9};
    rc = mk_turing_scan(&two,0,6,83,bands,1,&ng,&p);
    CHECK(rc == 1 && ng == 2 && bands[1].lo == -7 && bands[1].hi == -9 &&
          fabs(bands[0].hi/truth.hi-1) < 2e-12,"short band buffer reports total and preserves guard");
    CHECK(mk_turing_scan(&two,0,6,83,NULL,0,&ng,&p) == 1 && ng == 2,
          "count-only search on two disjoint bands");
    const double p2 = 2.0;
    one.J = &p2;
    rc = mk_turing_scan(&one,0.4,0.8,1,bands,2,&ng,&p);
    CHECK(rc == 0 && ng == 1 && bands[0].lo == 0.4 && bands[0].hi == 0.8 &&
          p.k == 0.4,"both clipped endpoints, maximum at left");
    const double neg = -1.0;
    one.J = &neg;
    rc = mk_turing_scan(&one,0,2,10,NULL,0,&ng,&p);
    CHECK(rc == 0 && ng == 0 && p.k == 0 && p.rate == -1 && p.wavelength == HUGE_VAL,
          "all modes decay, no band, slowest decay at zero");
    const double rev = -0.5;
    one.D = &rev;
    rc = mk_turing_scan(&one,0,2,3,bands,2,&ng,&p);
    CHECK(rc == 0 && ng == 1 && fabs(bands[0].lo-sqrt(2.0)) < 1e-14 &&
          bands[0].hi == 2 && p.k == 2 && p.rate == 1,"finite window for a signed diffusion coefficient");
}

static void refusals(void)
{
    double J[] = {1}, D[] = {2}, r = 0, q[] = {0,1}, rates[2];
    int ids[2], count = 0;
    mk_turing_peak p = {0};
    mk_turing_band b = {0};
    mk_turing_system s = {1,J,D,1}, bad = s;
    CHECK(mk_turing_rate(NULL,0,&r) < 0 && mk_turing_rate(&s,0,NULL) < 0,"refuse missing system and rate output");
    bad.n = 0;
    CHECK(mk_turing_rate(&bad,0,&r) < 0,"refuse empty system");
    bad.n = INT_MAX;
    CHECK(mk_turing_rate(&bad,0,&r) < 0,"refuse matrix extent beyond dense eigensolver");
    bad = s; bad.J = NULL;
    CHECK(mk_turing_rate(&bad,0,&r) < 0,"refuse missing Jacobian");
    bad = s; bad.D = NULL;
    CHECK(mk_turing_rate(&bad,0,&r) < 0,"refuse missing diffusion matrix");
    bad = s; bad.diagonal = -1;
    CHECK(mk_turing_rate(&bad,0,&r) < 0,"refuse unknown diffusion layout");
    CHECK(mk_turing_rate(&s,-1,&r) < 0 && mk_turing_rate(&s,NAN,&r) < 0 &&
          mk_turing_rate(&s,HUGE_VAL,&r) < 0,"refuse negative, NaN and infinite squared wavenumber");
    J[0] = NAN;
    CHECK(mk_turing_rate(&s,0,&r) < 0 && mk_turing_scan(&s,0,1,2,&b,1,&count,&p) < 0,
          "refuse nonfinite Jacobian, including scan");
    J[0] = 1; D[0] = HUGE_VAL;
    CHECK(mk_turing_rate(&s,0,&r) < 0,"refuse nonfinite D even at q=0");
    J[0] = DBL_MAX; D[0] = DBL_MAX;
    CHECK(mk_turing_rate(&s,2,&r) == 0 && r == -DBL_MAX,"fused affine matrix entry survives intermediate overflow");
    J[0] = -DBL_MAX;
    CHECK(mk_turing_rate(&s,1,&r) < 0,"refuse unrepresentable finite-input matrix difference");
    J[0] = 1; D[0] = 2;
    CHECK(mk_turing_spectrum(&s,q,0,rates,ids,&count,&p) < 0 &&
          mk_turing_spectrum(&s,NULL,2,rates,ids,&count,&p) < 0,"refuse empty and missing mode list");
    CHECK(mk_turing_spectrum(&s,q,2,NULL,ids,&count,&p) < 0 &&
          mk_turing_spectrum(&s,q,2,rates,NULL,&count,&p) < 0 &&
          mk_turing_spectrum(&s,q,2,rates,ids,NULL,&p) < 0 &&
          mk_turing_spectrum(&s,q,2,rates,ids,&count,NULL) < 0 &&
          mk_turing_spectrum(NULL,q,2,rates,ids,&count,&p) < 0,"refuse missing spectrum inputs and outputs");
    q[1] = -1;
    CHECK(mk_turing_spectrum(&s,q,2,rates,ids,&count,&p) < 0,"refuse late negative mesh eigenvalue");
    CHECK(mk_turing_scan(&s,0,1,2,NULL,1,&count,&p) < 0 &&
          mk_turing_scan(&s,0,1,2,&b,-1,&count,&p) < 0,"refuse invalid band storage");
    CHECK(mk_turing_scan(&s,0,1,2,&b,1,NULL,&p) < 0 && mk_turing_scan(&s,0,1,2,&b,1,&count,NULL) < 0 &&
          mk_turing_scan(NULL,0,1,2,&b,1,&count,&p) < 0,"refuse missing scan inputs and outputs");
    CHECK(mk_turing_scan(&s,-1,1,2,&b,1,&count,&p) < 0 && mk_turing_scan(&s,2,1,2,&b,1,&count,&p) < 0 &&
          mk_turing_scan(&s,1,1,2,&b,1,&count,&p) < 0 && mk_turing_scan(&s,0,NAN,2,&b,1,&count,&p) < 0 &&
          mk_turing_scan(&s,NAN,1,2,&b,1,&count,&p) < 0,"refuse invalid search interval");
    CHECK(mk_turing_scan(&s,0,1,0,&b,1,&count,&p) < 0 && mk_turing_scan(&s,0,1,INT_MAX,&b,1,&count,&p) < 0,
          "refuse empty or unrepresentable candidate count");
    CHECK(mk_turing_scan(&s,0,DBL_MAX,2,&b,1,&count,&p) < 0 &&
          mk_turing_scan(&s,DBL_TRUE_MIN,1,2,&b,1,&count,&p) < 0 &&
          mk_turing_scan(&s,0,DBL_TRUE_MIN,2,&b,1,&count,&p) < 0,"refuse k squared overflow and underflow");
}

static void failed_allocations(void)
{
    /* Fail each allocation in turn, including inside the eigenvalue evaluation
       during peak refinement and during both instability edge solves. */
    const double J[] = {0.8,1,-1.8,-1}, D[] = {1,20}, q[] = {0,0.25};
    const mk_turing_system s = {2,J,D,1};
    mk_turing_band b[2];
    mk_turing_peak p;
    int count = 0, ids[2], good = 1;
    double rates[2];
    alloc_count = 0;
    int rc = mk_turing_scan(&s,0,1,4,b,2,&count,&p);
    int n = alloc_count;
    for (int i = 1; i <= n; ++i) {
        alloc_count = 0;
        fail_at = i;
        if (mk_turing_scan(&s,0,1,4,b,2,&count,&p) != -1) good = 0;
    }
    fail_at = 0;
    CHECK(rc == 0 && n > 5 && good,"scan propagates all %d single allocation failures",n);
    for (int i = 1; i <= 4; ++i) {
        alloc_count = 0;
        fail_at = i;
        if (mk_turing_spectrum(&s,q,2,rates,ids,&count,&p) != -1) good = 0;
    }
    fail_at = 0;
    CHECK(good && mk_turing_spectrum(&s,q,2,rates,ids,&count,&p) == 0,
          "spectrum propagates allocation failures including a late mode; a retry succeeds");
}

int main(void)
{
    kinetic_models();
    full_and_modes();
    refusals();
    failed_allocations();
    return wrong;
}
