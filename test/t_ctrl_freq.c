/* Plant parameters, gains and sample grids in these checks are MADE UP. */
#include "../include/mk_ctrl_freq.h"
#include "t.h"
#include <string.h>

int main(void)
{
    const double a[] = {-1,-2,2,-1}, b[] = {1,0}, c[] = {2,3};
    const mk_ctrl_ss s = {2,a,b,c,0.5,0,0};
    double store[6];
    mk_ctrl_tf g;
    int rc = mk_ctrl_ss_tf(&s,store,6,&g);
    CHECK(!rc && g.na == 3 && g.nb == 3 && fabs(g.a[1]-2) < 1e-14 &&
          fabs(g.a[2]-5) < 1e-14 && g.b[0] == 0.5 && fabs(g.b[1]-3) < 1e-14 &&
          fabs(g.b[2]-10.5) < 1e-14, "general state space gives the independently expanded numerator and denominator");

    const double num[] = {0,2,8}, den[] = {1,2,5};
    g = (mk_ctrl_tf){3,3,num,den,0.5,1};
    double complex p[4] = {0}, z[3] = {0};
    int np = -1, nz = -1;
    rc = mk_ctrl_roots(&g,0,NULL,0,&np);
    rc |= mk_ctrl_roots(&g,0,p,4,&np);
    rc |= mk_ctrl_roots(&g,1,z,3,&nz);
    CHECK(!rc && np == 4 && nz == 1 && cabs(p[0]-mk_re_z_(-1,2)) < 1e-13 &&
          cabs(p[1]-mk_re_z_(-1,-2)) < 1e-13 && p[2] == 0 && p[3] == 0 && z[0] == -4,
          "finite polynomial roots include conjugate poles, an unequal-degree zero and two delay poles");

    const double one[] = {1}, lag[] = {1,1}, ar[] = {1,-0.5};
    g = (mk_ctrl_tf){1,2,one,lag,0,3};
    const double w[] = {0,2,5,10};
    mk_ctrl_point points[4];
    rc = mk_ctrl_bode(&g,w,4,points);
    double expected_phase = -atan(10.0)-30;
    double complex expected = cexp(mk_re_z_(0,-30))/mk_re_z_(1,10);
    CHECK(!rc && cabs(points[3].response-expected) < 1e-14 &&
          fabs(points[3].phase-expected_phase) < 1e-13 && fabs(points[3].db+10*log10(101.0)) < 1e-13,
          "continuous Bode and Nyquist retain the full delay phase across several turns");
    g = (mk_ctrl_tf){1,2,one,ar,0.25,0.25};
    double complex plus = 0, minus = 0;
    rc = mk_ctrl_frequency(&g,2*T_PI,&plus);
    rc |= mk_ctrl_frequency(&g,-2*T_PI,&minus);
    CHECK(!rc && cabs(plus-mk_re_z_(-0.8,0.4)) < 1e-14 && minus == conj(plus),
          "sampled response uses radians per second and includes the one-sample delay on both Nyquist branches");

    const double bad_w[] = {0,1,6*T_PI};
    memset(points,0xa5,sizeof points);
    unsigned char saved[sizeof points];
    memcpy(saved,points,sizeof saved);
    rc = mk_ctrl_bode(&g,bad_w,3,points);
    CHECK(rc == -1 && !memcmp(saved,points,sizeof saved), "a final point beyond Nyquist leaves the entire output untouched");

    double grid[301];
    for (int i = 0; i <= 300; ++i) grid[i] = 0.015 + 0.023*i;
    const double k3[] = {sqrt(10.0)}, a3[] = {1,3,2,0};
    g = (mk_ctrl_tf){1,4,k3,a3,0,0};
    mk_ctrl_margin m;
    rc = mk_ctrl_margins(&g,grid,301,&m);
    CHECK(!rc && fabs(m.gain-6/sqrt(10.0)) < 1e-12 && fabs(m.wg-sqrt(2.0)) < 1e-12 &&
          fabs(m.phase-atan(1.0/3)) < 1e-12 && fabs(m.wp-1) < 1e-12,
          "three-pole loop crosses the negative real axis at sqrt(2) and unity gain at 1 rad/s");

    const double k2[] = {sqrt(20.0)}, a2[] = {1,1,0};
    g = (mk_ctrl_tf){1,3,k2,a2,0,0};
    rc = mk_ctrl_margins(&g,grid,301,&m);
    CHECK(!rc && isinf(m.gain) && isnan(m.wg) && fabs(m.delay-atan(0.5)/2) < 1e-12 &&
          fabs(m.wd-2) < 1e-12, "integrator and real lag have no finite gain margin and an analytic added delay");

    const double bp[] = {sqrt(13.0),0}, band[] = {1,2,4};
    double lead = atan(1.5), delay = T_PI+lead+0.05;
    g = (mk_ctrl_tf){2,3,bp,band,0,delay};
    rc = mk_ctrl_margins(&g,grid,301,&m);
    double d4 = fmod(T_PI-lead-4*delay+6*T_PI,2*T_PI)/4;
    CHECK(!rc && fabs(m.phase+0.05) < 1e-12 && fabs(m.wp-1) < 1e-12 &&
          fabs(m.delay-d4) < 1e-12 && fabs(m.wd-4) < 1e-12,
          "two unity crossings give the least signed phase distance and least extra delay at different frequencies");

    g = (mk_ctrl_tf){1,2,one,ar,0.5,0};
    for (int i = 0; i < 300; ++i) grid[i] = 0.01+i*(2*T_PI-0.01)/300;
    grid[300] = 2*T_PI;
    rc = mk_ctrl_margins(&g,grid,301,&m);
    CHECK(!rc && fabs(m.wp-2*acos(0.25)) < 1e-12 && fabs(m.gain-1.5) < 1e-14 && m.wg == grid[300],
          "sampled pole has the expected unity crossover and includes the real crossing at Nyquist");
    return wrong;
}
