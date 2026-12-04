/* Transfer realizations, delay operators, held input, bilinear sampling and
   zero-state responses. The plants, signals and gains are synthetic. */
#include "../include/mk_ctrl_system.h"
#include "t.h"
#include <complex.h>

static int near(double got, double want, double tol)
{
    return fabs(got-want) <= tol;
}

static int realization(void)
{
    const double b[] = {4,-2,10}, a[] = {2,6,8};
    mk_ctrl_tf tf = {3,3,b,a,0,0.5};
    mk_ctrl_ss s;
    double store[8];
    if (mk_ctrl_tf_ss(&tf,store,8,&s)) return 0;
    if (!(s.n == 2 && s.d == 2 && s.a[0] == -3 && s.a[1] == -4 &&
          s.a[2] == 1 && s.a[3] == 0 && s.b[0] == 1 && s.b[1] == 0 &&
          s.c[0] == -7 && s.c[1] == -3 && s.delay == tf.delay && s.dt == 0)) return 0;
    /* 1/(2s^2+6s+8) also exercises the numerator's missing leading powers. */
    tf.nb = 1;
    tf.b = (double[]){1};
    if (mk_ctrl_tf_ss(&tf,store,8,&s) || s.d != 0 || s.c[0] != 0 || s.c[1] != 0.5) return 0;
    tf = (mk_ctrl_tf){1,1,b,a,0.5,1};
    return !mk_ctrl_tf_ss(&tf,NULL,0,&s) && s.n == 0 && s.d == 2 && s.dt == 0.5 && s.delay == 1;
}

static int transition(void)
{
    const double a[] = {0,-4,4,0}, b[] = {1,0}, c[] = {1,1};
    mk_ctrl_ss p = {2,a,b,c,0,0,0}, d;
    double store[8], h = 0.75, angle = 4*h;
    if (mk_ctrl_zoh(&p,h,store,8,&d)) return 0;
    if (!(near(d.a[0],cos(angle),1e-14) && near(d.a[1],-sin(angle),1e-14) &&
          near(d.a[2],sin(angle),1e-14) && near(d.a[3],cos(angle),1e-14) &&
          near(d.b[0],sin(angle)/4,1e-14) && near(d.b[1],(1-cos(angle))/4,1e-14))) return 0;
    /* Slow diagonal decay must survive the scaling set by the fast mode. */
    p.a = (double[]){-1,0,0,-0x1p80};
    p.b = (double[]){1,1};
    if (mk_ctrl_zoh(&p,1,store,8,&d)) return 0;
    return near(d.a[0],exp(-1),1e-13) && d.a[3] == 0 &&
           near(d.b[0],-expm1(-1),1e-13) && near(d.b[1]*0x1p80,1,1e-13);
}

static int integrator(void)
{
    const double a[] = {0,1,0,0}, b[] = {0,1}, c[] = {1,0};
    mk_ctrl_ss p = {2,a,b,c,2,0,0}, d;
    double store[8], h = 0.375;
    if (mk_ctrl_zoh(&p,h,store,8,&d)) return 0;
    return d.n == 2 && d.a[0] == 1 && d.a[1] == h && d.a[2] == 0 && d.a[3] == 1 &&
           d.b[0] == h*h/2 && d.b[1] == h && d.d == 2 && d.dt == h;
}

static int switching_delay(void)
{
    const double a = -2, b = 1, c = 3, h = 0.25, delay = 0.59375;
    const double u[] = {0.3,-0.875,1.5,1.125,-0.25,-1,0,2,0.125,-1.375,0.25};
    mk_ctrl_ss p = {1,&a,&b,&c,0.25,0,delay}, d;
    double store[24], x[4] = {0}, w[4], y = 0;
    if (mk_ctrl_zoh_order(&p,h) != 4 || mk_ctrl_zoh(&p,h,store,24,&d) || d.delay != 0) return 0;
    for (int k = 0; k < (int)(sizeof u/sizeof u[0]); ++k) {
        /* Independently superpose continuous step responses of every input jump. */
        double want = 0;
        for (int j = 0; j <= k; ++j) {
            double age = (k-j)*h-delay;
            if (age >= 0) want += (u[j]-(j ? u[j-1] : 0))*(p.d-1.5*expm1(-2*age));
        }
        if (mk_ctrl_ss_step(&d,u[k],x,w,&y) || !near(y,want,3e-14)) return 0;
    }
    return 1;
}

static int transport(void)
{
    const double h = 0.25, delays[] = {0,2*h,2.5*h,nextafter(h,1),DBL_TRUE_MIN};
    const int lags[] = {0,2,3,2,1};
    for (int k = 0; k < 5; ++k) {
        mk_ctrl_ss p = {0,NULL,NULL,NULL,-2,0,delays[k]}, d;
        double store[15], x[3] = {0}, w[3], y;
        if (mk_ctrl_zoh(&p,h,store,15,&d) || d.n != lags[k]) return 0;
        for (int j = 0; j < 8; ++j) {
            double want = j < lags[k] ? 0 : -2*(1+j-lags[k]);
            if (mk_ctrl_ss_step(&d,j+1,x,w,&y) || y != want) return 0;
        }
    }
    return 1;
}

static int warp(void)
{
    const double a = -3.25, b = 2, c = -1.25, h = 0.4, omega = 5;
    mk_ctrl_ss p = {1,&a,&b,&c,0.25,0,0}, d;
    double store[3];
    if (mk_ctrl_tustin(&p,h,omega,store,3,&d)) return 0;
    double complex z = cexp((double complex)I*omega*h);
    double complex gd = d.d+d.c[0]*d.b[0]/(z-d.a[0]);
    double complex gc = p.d+c*b/((double complex)I*omega-a);
    return cabs(gd-gc) < 2e-14;
}

static int bilinear(void)
{
    const double a[] = {1,4,-2,-3}, b[] = {0.5,-1}, c[] = {1.25,2};
    const double h = 0.2, alpha = h/2;
    mk_ctrl_ss p = {2,a,b,c,0.3,0,3*h}, d;
    double store[8];
    if (mk_ctrl_tustin(&p,h,0,store,8,&d) || d.dt != h || d.delay != p.delay) return 0;
    double direct = p.d;
    for (int i = 0; i < 2; ++i) {
        double bd = 0, cd = 0;
        for (int j = 0; j < 2; ++j) {
            double ad = 0;
            for (int k = 0; k < 2; ++k) ad += ((i == k)-alpha*a[i*2+k])*d.a[k*2+j];
            if (!near(ad,(i == j)+alpha*a[i*2+j],2e-14)) return 0;
            bd += ((i == j)-alpha*a[i*2+j])*d.b[j];
            cd += d.c[j]*((j == i)-alpha*a[j*2+i]);
        }
        if (!near(bd,2*alpha*b[i],2e-14) || !near(cd,c[i],2e-14)) return 0;
        direct += 0.5*c[i]*d.b[i];
    }
    return near(d.d,direct,2e-14);
}

static int rational_delay(void)
{
    const double b[] = {2,3}, a[] = {4,5}, tau = 2;
    mk_ctrl_tf p = {2,2,b,a,0,tau}, out;
    double bn[5], an[5];
    /* Closed forms for orders one through three, independent of the recurrence. */
    const double coef[3][4] = {{1,1},{1,1,1.0/3},{1,1,0.4,1.0/15}};
    for (int k = 1; k <= 3; ++k) {
        if (mk_ctrl_pade(&p,k,bn,5,an,5,&out) || out.na != k+2 || out.nb != k+2 ||
            out.delay != 0 || out.dt != 0) return 0;
        for (int j = 0; j < 2+k; ++j) {
            double x = 0, y = 0;
            for (int i = 0; i <= 1; ++i) {
                int power = k-j+i;
                if (power < 0 || power > k) continue;
                x += b[i]*coef[k-1][power]*(power % 2 ? -1 : 1);
                y += a[i]*coef[k-1][power];
            }
            if (!near(bn[j],x,2e-15) || !near(an[j],y,2e-15)) return 0;
        }
    }
    p.delay = 0;
    return !mk_ctrl_pade(&p,3,bn,2,an,2,&out) &&
           out.na == 2 && out.nb == 2 && !memcmp(b,bn,sizeof b) && !memcmp(a,an,sizeof a);
}

static int overflow_refusal(void)
{
    const double a = 2, b = DBL_MAX/2, c = 1;
    mk_ctrl_ss s = {1,&a,&b,&c,0,1,0};
    double x = DBL_MAX, w = 0, y = -23, trace[4] = {1,2,3,4}, expected[4] = {1,2,3,4};
    if (mk_ctrl_ss_step(&s,0,&x,&w,&y) == 0 || x != DBL_MAX || y != -23) return 0;
    if (mk_ctrl_step_response(&s,1,1,4,trace) == 0 || memcmp(trace,expected,sizeof trace)) return 0;
    /* With only two samples, the last output is finite; its next state is irrelevant. */
    return !mk_ctrl_step_response(&s,1,1,2,trace) && trace[0] == 0 && trace[1] == b;
}

static int responses(void)
{
    const double a = -2, b = 6, c = 0.5, h = 0.125, tau = 0.3;
    mk_ctrl_ss p = {1,&a,&b,&c,0.75,0,tau}, d;
    double y[12];
    if (mk_ctrl_step_response(&p,h,-2,12,y)) return 0;
    for (int k = 0; k < 12; ++k) {
        double t = k*h-tau, want = t < 0 ? 0 : -2*(0.75-1.5*expm1(-2*t));
        if (!near(y[k],want,2e-14)) return 0;
    }
    p.delay = 1e12;
    if (mk_ctrl_step_response(&p,h,1,12,y)) return 0;
    for (int k = 0; k < 12; ++k) if (y[k] != 0) return 0;
    d = (mk_ctrl_ss){1,(double[]){0.5},(double[]){1},(double[]){0.25},0.125,h,2*h};
    if (mk_ctrl_step_response(&d,h,1,12,y)) return 0;
    for (int k = 0; k < 12; ++k) {
        int j = k-2;
        double want = j < 0 ? 0 : 0.125+0.5*(1-ldexp(1,-j));
        if (y[k] != want) return 0;
    }
    return 1;
}

static int refusals(void)
{
    const double a = 2, b = 1, c = 1;
    mk_ctrl_ss p = {1,&a,&b,&c,1,0,0}, s = p, edge;
    double dst[3] = {5,6,7}, init[] = {5,6,7};
    double edge_store[3], nyquist = acos(-1.0);
    mk_ctrl_tf tf = {1,1,&b,&a,0,0.1}, out = tf;
    if (mk_ctrl_tustin(&p,1,nextafter(nyquist,0),edge_store,3,&edge) ||
        mk_ctrl_zoh(&p,0.5,dst,2,&s) == 0 || mk_ctrl_tustin(&p,1,0,dst,3,&s) == 0 ||
        mk_ctrl_tustin(&p,1,nyquist,dst,3,&s) == 0 ||
        mk_ctrl_tustin(&p,1,4,dst,3,&s) == 0 || mk_ctrl_zoh(&p,-1,dst,3,&s) == 0 ||
        s.n != p.n || s.a != p.a || s.d != p.d || s.dt != 0 || memcmp(dst,init,sizeof dst)) return 0;
    if (mk_ctrl_pade(&tf,2,dst,1,dst+1,2,&out) == 0 ||
        memcmp(dst,init,sizeof dst) || out.b != tf.b || out.delay != tf.delay) return 0;
    p.delay = 0.1;
    return mk_ctrl_tustin(&p,1,0,dst,3,&s) < 0 && !memcmp(dst,init,sizeof dst) &&
           mk_ctrl_ss_size(-1) == SIZE_MAX && mk_ctrl_ss_size(46341) == SIZE_MAX;
}

static int sample_delays(void)
{
    double unity = 1;
    mk_ctrl_tf tf = {1,1,&unity,&unity,0.1,0.3};
    if (!mk_ctrl_tf_valid_(&tf) || mk_ctrl_delay_samples(0.3,0.1) != 3 ||
        mk_ctrl_delay_samples(0,0.1) != 0) return 0;
    tf.delay = 0.16;
    return !mk_ctrl_tf_valid_(&tf) && mk_ctrl_delay_samples(0.16,0.1) < 0 &&
           mk_ctrl_delay_samples(DBL_TRUE_MIN,0.1) < 0 &&
           mk_ctrl_delay_samples(DBL_MAX,DBL_TRUE_MIN) < 0 && mk_ctrl_delay_samples(1,0) < 0;
}

int main(void)
{
    CHECK(realization(), "proper, strictly proper and static companion realizations");
    CHECK(transition(), "held rotation and widely separated exact decay rates");
    CHECK(integrator(), "held double integrator including the position input coefficient");
    CHECK(switching_delay(), "fractional transport of changing inputs against summed continuous steps");
    CHECK(transport(), "direct feedthrough at whole, fractional and adjacent sample boundaries");
    CHECK(warp(), "prewarped bilinear response at the specified angular frequency");
    CHECK(bilinear(), "ordinary bilinear state, input, output and direct equations");
    CHECK(rational_delay(), "diagonal Pade delay coefficients and multiplication by a plant");
    CHECK(overflow_refusal(), "overflow preserves the previous state, output and entire response");
    CHECK(responses(), "continuous and sampled delayed step traces from rest");
    CHECK(refusals(), "refusals for singular transforms, delay, prewarp and storage are atomic");
    CHECK(sample_delays(), "sampled transfer functions admit integral transport only");
    return wrong;
}
