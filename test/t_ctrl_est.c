/* Linear state estimation and model identification on manufactured data.
   Fixture values and seeds are MADE UP. Covariance references use scalar
   algebra or a hand-inverted 2 x 2 innovation matrix. */
#include "../include/mk_ctrl_est.h"
#include "t.h"

static int est_near(const double *a, const double *b, int n, double tol)
{
    for (int i = 0; i < n; ++i)
        if (!(fabs(a[i]-b[i]) <= tol)) return 0;
    return 1;
}

static void test_filter(void)
{
    const double f[] = {1,0.5,-0.25,1}, q[] = {0.25,-0.125,-0.125,0.5}, bu[] = {0.25,-0.5};
    const double orig[] = {2,0.5,0.5,1}, prior[] = {3,0.3125,0.3125,1.375}, xp[] = {1.75,-2};
    double p[4], x[] = {2,-1}, work[40], g[4];
    memcpy(p,orig,sizeof p);
    int status = mk_ctrl_kalman_predict(2,f,q,bu,x,p,work,mk_ctrl_kalman_work(2,0));
    CHECK(status == 0 && est_near(p,prior,4,0) && est_near(x,xp,2,0),
          "kalman predict: known control and correlated process covariance");

    const double h[] = {1,1,0,1}, r[] = {0.5,0.25,0.25,1}, z[] = {3,0.5};
    const double kref[] = {66.0/95,-34.0/95,20.0/95,30.0/95};
    const double xref[] = {271.0/95,-10.0/95};
    const double pref[] = {42.0/95,-17.5/95,-17.5/95,35.0/95};
    memcpy(p,orig,sizeof p);
    x[0] = 2;
    x[1] = -1;
    status = mk_ctrl_kalman_correct(2,2,h,r,z,x,p,g,work,mk_ctrl_kalman_work(2,2));
    CHECK(status == 0 && est_near(g,kref,4,2e-14) && est_near(x,xref,2,2e-14),
          "kalman correction: coupled sensors and signed innovation");
    int cov = status == 0 && est_near(p,pref,4,2e-14) && p[1] == p[2];
    double one = 1, reg = 1e24;
    status = mk_ctrl_kalman_correct(1,1,&one,&one,NULL,NULL,&reg,NULL,work,40);
    CHECK(cov && status == 0 && fabs(reg-1) < 1e-12,
          "kalman posterior: two-sensor reference and nearly exact observation");

    const double eye[] = {1,0,0,1}, badq[] = {1,1.25,1.25,1}, singular[] = {1,1,1,1};
    const double savedx[] = {2,-1};
    memcpy(x,savedx,sizeof x);
    memcpy(p,orig,sizeof p);
    memset(g,0,sizeof g);
    const double zero[] = {0,0,0,0};
    int bad = mk_ctrl_kalman_predict(2,eye,badq,NULL,x,p,work,40) == -1 &&
              memcmp(x,savedx,sizeof x) == 0 && memcmp(p,orig,sizeof p) == 0;
    bad = bad && mk_ctrl_kalman_correct(2,2,zero,singular,z,x,p,g,work,40) == -1 &&
          memcmp(g,zero,sizeof g) == 0 && memcmp(x,savedx,sizeof x) == 0 && memcmp(p,orig,sizeof p) == 0;
    bad = bad && mk_ctrl_kalman_correct(2,2,h,r,z,x,p,g,work,mk_ctrl_kalman_work(2,2)-1) == -1 &&
          mk_ctrl_kalman_predict(2,eye,singular,NULL,NULL,p,work,40) == 0;
    CHECK(bad, "kalman covariances: singular noise accepted, indefinite noise and singular innovation refused intact");

    /* rank-one priors: the exact results are rank one, semidefinite only to their own rounding */
    const double h1[] = {1,0}, r1[] = {1e-3}, z1[] = {0.5}, f1[] = {-0.65,-1,1.0/3,0.1}, q0[] = {0,0,0,0};
    double p1[] = {1,-9,-9,81}, x1[] = {0,0}, g1[] = {0,0};
    status = mk_ctrl_kalman_correct(2,1,h1,r1,z1,x1,p1,g1,work,40);
    const double c1 = r1[0]/(1+r1[0]), k1 = 1/(1+r1[0]);
    CHECK(status == 0 && fabs(p1[0]-c1) < 1e-15 && fabs(p1[1]+9*c1) < 1e-14 && p1[1] == p1[2] &&
          fabs(p1[3]-81*c1) < 1e-13 && fabs(g1[0]-k1) < 1e-15 && fabs(g1[1]+9*k1) < 1e-14 &&
          fabs(x1[0]-0.5*k1) < 1e-15 && fabs(x1[1]+4.5*k1) < 1e-14,
          "kalman correction: a singular prior gives its singular posterior, not a refusal");
    double p2[] = {1,-3,-3,9};
    status = mk_ctrl_kalman_predict(2,f1,q0,NULL,NULL,p2,work,40);
    const double v0 = -0.65+3, v1 = 1.0/3-0.3;
    CHECK(status == 0 && fabs(p2[0]-v0*v0) < 1e-14 && fabs(p2[1]-v0*v1) < 1e-14 && p2[1] == p2[2] &&
          fabs(p2[3]-v1*v1) < 1e-14,
          "kalman prediction: a singular prior without process noise stays singular, not refused");
}

static void test_steady(void)
{
    const double f = 0.8, h = 1, q = 0.36, r = 0.75;
    const double b = q+r-f*f*r;
    const double post = (2*r*q)/(b+sqrt(b*b+4*f*f*r*q)), kref = post/r;
    double pss = -1, kss = -1, work[24];
    int ok = mk_ctrl_riccati(1,1,&f,&h,&q,&r,NULL,1e-14,150,&pss,&kss) == 0 &&
             fabs(pss-post) < 2e-14 && fabs(kss-kref) < 2e-14;
    const unsigned long long seeds[] = {0x813b2d4c9ULL,0xa643ce9f5ULL};
    for (int rep = 0; rep < 2; ++rep) {
        t_state = seeds[rep];
        double truth = 0, x = 0, p = 20, k = 0, mse = 0, obs_mse = 0;
        for (int i = 0; i < 8192 && ok; ++i) {
            const double w = sqrt(3*q)*t_rand();
            const double noise = sqrt(3*r)*t_rand();
            truth = f*truth+w;
            const double z = truth+noise;
            ok = mk_ctrl_kalman_predict(1,&f,&q,NULL,&x,&p,work,24) == 0 &&
                 mk_ctrl_kalman_correct(1,1,&h,&r,&z,&x,&p,&k,work,24) == 0;
            if (i >= 64) {
                const double e = x-truth;
                mse += e*e;
                obs_mse += noise*noise;
            }
        }
        mse /= 8192-64;
        ok = ok && fabs(k-kss) < 2e-14 && fabs(p-pss) < 2e-14 &&
             fabs(mse/post-1) < 0.09 && mse < obs_mse/(8192-64);
    }
    /* Transform two independent scalar filters with x1 <- x1 + x2. */
    const double a2 = 0.5, q2 = 0.15, r2 = 0.6, b2 = q2+r2-a2*a2*r2;
    const double p2 = 2*r2*q2/(b2+sqrt(b2*b2+4*a2*a2*r2*q2)), k2 = p2/r2;
    const double ff[] = {f,a2-f,0,a2}, hh[] = {1,-1,0,1};
    const double qq[] = {q+q2,q2,q2,q2}, rr[] = {r,0,0,r2};
    const double pref[] = {post+p2,p2,p2,p2}, gref[] = {kref,k2,0,k2}, no_noise[4] = {0};
    double pm[4], gm[4];
    ok = ok && mk_ctrl_riccati(2,2,ff,hh,qq,rr,NULL,1e-13,150,pm,gm) == 0 &&
         est_near(pm,pref,4,1e-13) && est_near(gm,gref,4,1e-13) &&
         mk_ctrl_riccati(2,2,ff,hh,no_noise,rr,NULL,1e-13,2,pm,gm) == 0 &&
         est_near(pm,no_noise,4,0) && est_near(gm,no_noise,4,0);
    CHECK(ok, "kalman simulation: seeded errors, algebraic gains and a coupled change of coordinates");

    double zero = 0, unstable = 1.2;
    pss = -7;
    kss = -8;
    ok = mk_ctrl_riccati(1,1,&f,&h,&q,&r,NULL,1e-14,1,&pss,&kss) == 1 &&
         pss == -7 && kss == -8 &&
         mk_ctrl_riccati(1,1,&unstable,&zero,&zero,&r,&zero,1e-12,4,&pss,&kss) == -1 &&
         pss == -7 && kss == -8;
    CHECK(ok, "riccati iteration preserves outputs at its limit and at a nonstabilizing fixed point");
}

static void test_arx(void)
{
    enum { N = 320 };
    double u[N], y[N] = {0}, coef[5], rms;
    const double ref[] = {-0.7,0.12,0.8,-0.3,0.1};
    t_state = 0xaf6e42b3ULL;
    for (int i = 0; i < N; ++i) {
        u[i] = t_rand();
        if (i >= 4) y[i] = 0.7*y[i-1]-0.12*y[i-2]+0.8*u[i-2]-0.3*u[i-3]+0.1*u[i-4];
    }
    int ok = mk_ctrl_arx(u,y,220,2,3,2,coef,&rms) == 0 && est_near(coef,ref,5,1e-11) && rms < 2e-15;
    for (int i = 220; ok && i < N; ++i) {
        const double next = -coef[0]*y[i-1]-coef[1]*y[i-2]+coef[2]*u[i-2]+coef[3]*u[i-3]+coef[4]*u[i-4];
        ok = fabs(next-y[i]) < 2e-13;
    }
    ok = ok && mk_ctrl_arx(u,u,N,0,1,0,coef,NULL) == 0 && fabs(coef[0]-1) < 1e-13;
    CHECK(ok, "arx recovers two output lags and three delayed input terms on held-out samples, plus direct feedthrough");

    for (int i = 0; i < N; ++i) u[i] = y[i] = 1;
    const double sentinel[] = {7,6,5,4,3};
    memcpy(coef,sentinel,sizeof coef);
    rms = -8;
    ok = mk_ctrl_arx(u,y,N,2,3,2,coef,&rms) == -1 && rms == -8 && memcmp(coef,sentinel,sizeof coef) == 0 &&
         mk_ctrl_arx(u,y,N,0,1,INT_MAX,coef,NULL) == -1 && mk_ctrl_arx(u,y,N,INT_MAX,2,0,coef,NULL) == -1;
    CHECK(ok, "arx refuses unidentifiable records and invalid lags without changing the fit");
}

static void test_step_fit(void)
{
    enum { N = 92 };
    const double gain = -3.2, tau = 1.31, lag = 0.3975, y0 = 8.5, du = 1.7;
    double t[N], y[N];
    for (int i = 0; i < N; ++i) {
        t[i] = i ? t[i-1]+0.078+0.009*(i%4) : -0.37;
        y[i] = y0 + (t[i] > lag ? du*gain*(1-exp(-(t[i]-lag)/tau)) : 0);
    }
    mk_ctrl_stepfit fit;
    int ok = 1;
    const int counts[] = {N,23};
    for (int i = 0; i < 2; ++i) {
        ok = ok && mk_ctrl_fopdt(t,y,counts[i],y0,du,&fit) == 0 &&
             fabs(fit.gain-gain) < 5e-8 && fabs(fit.delay-lag) < 2e-9 &&
             fabs(fit.tau-tau) < 3e-8 && fit.rms < 1e-10;
    }
    CHECK(ok, "first-order step fit resolves a fractional delay even when the record ends before settling");

    const double du2 = -1.8;
    for (int i = 0; i < N; ++i) {
        t[i] = i*0.05;
        y[i] = y0+du2*1.4*(1-exp(-t[i]/0.72)) + 0.001*sin(2.3*i);
    }
    ok = mk_ctrl_fopdt(t,y,N,y0,du2,&fit) == 0 && fabs(fit.gain-1.4) < 0.001 &&
         fit.delay < 0.001 && fabs(fit.tau-0.72) < 0.001 && fit.rms > 0 && fit.rms < 0.001;
    CHECK(ok, "first-order step fit handles a negative input step, nonzero baseline and noisy zero-delay response");

    const mk_ctrl_stepfit sentinel = {2,3,4,5};
    fit = sentinel;
    t[4] = t[3];
    ok = mk_ctrl_fopdt(t,y,N,y0,du2,&fit) == -1 && memcmp(&fit,&sentinel,sizeof fit) == 0;
    t[4] = 0.2;
    for (int i = 0; i < N; ++i) y[i] = y0;
    ok = ok && mk_ctrl_fopdt(t,y,N,y0,du2,&fit) == -1 && memcmp(&fit,&sentinel,sizeof fit) == 0 &&
         mk_ctrl_fopdt(t,y,N,y0,0,&fit) == -1;
    CHECK(ok, "first-order step fit refuses duplicate times, a flat record and a zero input step intact");
}

int main(void)
{
    test_filter();
    test_steady();
    test_arx();
    test_step_fit();
    return wrong;
}
