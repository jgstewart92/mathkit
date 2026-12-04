/* JCGM 100 H.1 and H.2 use the published observations. Synthetic inputs, seeds, trial counts, sampling
   tolerances and Gaussian laws for H.1 components specified only by a spread are MADE UP test settings. */
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int fail_after = -1;
static int fail_allocation(void)
{
    if (fail_after < 0) return 0;
    if (fail_after == 0) return 1;
    --fail_after;
    return 0;
}
static inline void *budget_malloc(size_t n) { return fail_allocation() ? NULL : malloc(n); }
static inline void *budget_calloc(size_t n, size_t b) { return fail_allocation() ? NULL : calloc(n,b); }
#define malloc budget_malloc
#define calloc budget_calloc
#include "../include/mk_ubudget.h"
#undef calloc
#undef malloc
#include "t.h"

static int report_values;
static int near(double value, double expected, double tol)
{
    return isfinite(value) && fabs(value - expected) <= tol;
}
/* Expose each coefficient in the original input order, independently of the reported rank. */
static int by_input(const mk_ub_row *rows, const mk_ub_input *in, int n, mk_ub_row *ordered)
{
    for (int i = 0; i < n; ++i) {
        int j = 0;
        while (j < n && rows[j].input != i) ++j;
        if (j == n || !rows[j].name || strcmp(rows[j].name,in[i].name)) return 0;
        ordered[i] = rows[j];
    }
    return 1;
}
static void identity(const double *x, double *y, void *ctx) { (void)ctx; *y = x[0]; }
static void second(const double *x, double *y, void *ctx) { (void)ctx; *y = x[1]; }
static void square(const double *x, double *y, void *ctx) { (void)ctx; *y = x[0]*x[0]; }
static void sum3(const double *x, double *y, void *ctx) { (void)ctx; *y = x[0]+x[1]+x[2]; }
static void linear3(const double *x, double *y, void *ctx) { (void)ctx; *y = 2*x[0]-x[1]+x[2]; }

/* H.3. Lengths are offsets from 50 mm in nm; expansion coefficients are in ppm per degree C. */
static void gauge(const double *x, double *y, void *ctx)
{
    (void)ctx;
    const double standard_mm = 50 + x[0]*1e-6;
    *y = x[0]+x[1]+x[2]+x[3] - standard_mm*(x[7]*(x[5]+x[6]) + x[4]*x[8]);
}

static void end_gauge(void)
{
    const mk_ub_input in[] = {
        {"standard",623,75./3,18,MK_UB_NORMAL},
        {"observed difference",215,13/sqrt(5.),24,MK_UB_NORMAL},
        {"comparator random",0,10/2.57,5,MK_UB_NORMAL},
        {"comparator systematic",0,20./3,8,MK_UB_NORMAL},
        {"standard expansion",11.5,2/sqrt(3.),INFINITY,MK_UB_UNIFORM},
        {"mean bed temperature",-.1,.2,INFINITY,MK_UB_NORMAL},
        {"room temperature cycle",0,.5/sqrt(2.),INFINITY,MK_UB_ARCSINE},
        {"expansion difference",0,1/sqrt(3.),50,MK_UB_UNIFORM},
        {"temperature difference",0,.05/sqrt(3.),2,MK_UB_UNIFORM}
    };
    mk_ub_gum g = {0}, d = {0};
    mk_ub_row rows[9] = {{0}}, ordered[9] = {{0}}, drows[3];
    int ok = mk_ubudget_gum(gauge,NULL,9,in,NULL,0,.99,NULL,&g,rows) == MK_UB_OK &&
             by_input(rows,in,9,ordered);
    int cmp = mk_ubudget_gum(sum3,NULL,3,in+1,NULL,0,.99,NULL,&d,drows) == MK_UB_OK;
    const double signed_nm[] = {25,5.8,3.9,6.7,0,0,0,2.9,-16.6};
    const double slope[] = {1,1,1,1,0,0,0,5.0000623,-575.0071645};
    int components = ok && rows[0].input == 0 && rows[1].input == 8;
    for (int i = 0; i < 9; ++i)
        components &= near(ordered[i].effect,signed_nm[i],.05) &&
                      near(ordered[i].sensitivity,slope[i],2e-7) &&
                      near(ordered[i].variance,ordered[i].effect*ordered[i].effect,1e-6);
    CHECK(components && cmp && near(d.u*d.u,93,.5) && near(d.u,9.7,.05) && near(d.dof,25.6,.05),
          "H.1 end gauge primitive contributions, sensitivity signs and pooled comparison degrees of freedom");
    /* H.6b's printed addends sum to 1003.06. The primitive values give 1002.24596.
       H.1.6 gives 16.7 from the unrounded variance; substituting its displayed 32^4 gives 17.4718.
       Using its rounded 32 nm and k=2.92 gives 93 nm; carrying the digits gives 92.4669 nm. */
    const double length_mm = 50 + g.estimate*1e-6;
    CHECK(ok && near(length_mm,50.000838,.5e-6) && near(g.u*g.u,1002,.5) && near(g.u,32,.5) &&
          near(g.dof,16.7,.05) && floor(g.dof) == 16 && near(g.k,2.92,.005) &&
          near(g.expanded,92.4668886,.0001) && near(g.low,838-92.4668886,.0001) &&
          near(g.high,838+92.4668886,.0001) && g.coverage == .99 &&
          near(round(g.u)*round(g.k*100)/100,93,.5) &&
          near(round(g.u)/(length_mm*1e6),6.4e-7,.05e-7) &&
          near(93/(length_mm*1e6),1.9e-6,.05e-6),
          "H.1 first-order variance, effective degrees, 99 percent limits and the printed rounding convention");
    /* Independent product variances from H.1.7. The random length has a further relative variance
       (25 nm/50.000623 mm)^2 on the product terms, immaterial at these digits. */
    const double t1 = 50.000623*in[7].u*hypot(in[5].u,in[6].u);
    const double t2 = 50.000623*in[4].u*in[8].u;
    const double expected = sqrt(g.u*g.u + t1*t1 + t2*t2);
    mk_ub_mc m = {0};
    int mc = mk_ubudget_mc(gauge,NULL,9,in,NULL,NULL,NULL,.99,49152,91307,&m) == MK_UB_OK;
    CHECK(ok && mc && near(t1,11.7,.05) && near(t2,1.7,.05) && near(expected,34,.5) &&
          near(m.mean,838,.9) && near(m.u,expected,.55),
          "H.1 product terms raise the end-gauge standard uncertainty from 32 to 34 nm");
    if (report_values)
        fprintf(stderr,"H.1\tlength_mm\t%.12g\tu_nm\t%.12g\tdf\t%.12g\tk99\t%.12g\tU99_nm\t%.12g"
                "\tMC_mean_offset_nm\t%.12g\tMC_u_nm\t%.12g\n",length_mm,g.u,g.dof,g.k,g.expanded,m.mean,m.u);
}

static void impedance(const double *x, double *y, void *ctx)
{
    const int component = *(const int *)ctx;
    const double z = 1000*x[0]/x[1]; /* current in mA */
    *y = component == 0 ? z*cos(x[2]) : component == 1 ? z*sin(x[2]) : z;
}

/* Five simultaneous observations. The covariance of two sample means has divisor n(n-1). */
static void five_sets(const double obs[5][3], double mean[3], double u[3], double corr[9])
{
    for (int i = 0; i < 3; ++i) {
        double sum = 0;
        for (int k = 0; k < 5; ++k) sum += obs[k][i];
        mean[i] = sum/5;
    }
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        double sum = 0;
        for (int k = 0; k < 5; ++k) sum += (obs[k][i]-mean[i])*(obs[k][j]-mean[j]);
        corr[3*i+j] = sum/20;
    }
    for (int i = 0; i < 3; ++i) u[i] = sqrt(corr[3*i+i]);
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
        corr[3*i+j] = i == j ? 1 : corr[3*i+j]/(u[i]*u[j]);
}

static void resistance(void)
{
    const double obs[5][3] = {{5.007,19.663,1.0456},{4.994,19.639,1.0438},{5.005,19.640,1.0468},
                              {4.990,19.685,1.0428},{4.999,19.678,1.0433}};
    const double nominal[3] = {127.732,219.847,254.260};
    const double published_u[3] = {.071,.295,.236};
    const double relative[2][3] = {{.0006,.0013,.0009},{.0015,.0009,.0008}};
    const double expected_r[2][3] = {{-.588,-.485,.993},{.056,.527,.878}};
    const double independent_u[3] = {.195,.201,.204};
    const char *names[] = {"voltage","current","phase"};
    double mean[3], u[3], corr[9];
    five_sets(obs,mean,u,corr);
    mk_ub_input in[3];
    for (int i = 0; i < 3; ++i) in[i] = (mk_ub_input){names[i],mean[i],u[i],4,MK_UB_NORMAL};
    const int inputs = near(mean[0],4.9990,.00005) && near(mean[1],19.6610,.00005) &&
                       near(mean[2],1.04446,.000005) && near(u[0],.0032,.00005) &&
                       near(u[1],.0095,.00005) && near(u[2],.00075,.000005) &&
                       near(corr[1],-.36,.005) && near(corr[2],.86,.005) && near(corr[5],-.65,.005);
    int passed[2] = {inputs,inputs};
    for (int mode = 0; mode < 2; ++mode) {
        const double *r = mode == 0 ? corr : NULL;
        double effect[3][3] = {{0}}, output_r[3] = {0};
        mk_ub_gum g[3] = {{0}};
        for (int i = 0; i < 3; ++i) {
            mk_ub_row rows[3] = {{0}}, ordered[3] = {{0}};
            passed[mode] &= mk_ubudget_gum(impedance,&i,3,in,r,4,.95,NULL,&g[i],rows) == MK_UB_OK &&
                            by_input(rows,in,3,ordered);
            for (int j = 0; j < 3; ++j) effect[i][j] = ordered[j].effect;
            /* Table H.3 prints 0.295 ohm for X; its input observations yield 0.295581677,
               while averaging the five output observations (Table H.4) yields 0.295489086. */
            int sd = mode == 1 ? near(g[i].u,independent_u[i],.0005) :
                     i == 1 ? near(g[i].u,.295581677,2e-8) : near(g[i].u,published_u[i],.0005);
            passed[mode] &= sd && near(g[i].estimate,nominal[i],.0005) && g[i].dof == 4 &&
                            near(g[i].k,2.7764451052,1e-8) &&
                            near(g[i].u/g[i].estimate,relative[mode][i],.00005);
        }
        int p = 0;
        for (int i = 0; i < 3; ++i) for (int j = i+1; j < 3; ++j) {
            double c = 0;
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b)
                c += effect[i][a] * effect[j][b] * (r ? r[3*a+b] : (double)(a == b));
            output_r[p] = c/(g[i].u*g[j].u);
            passed[mode] &= near(output_r[p],expected_r[mode][p],.0005);
            ++p;
        }
        if (report_values)
            fprintf(stderr,"H.2.%s\tRXZ_ohm\t%.12g\t%.12g\t%.12g\tu_ohm\t%.12g\t%.12g\t%.12g"
                    "\tr_RX_RZ_XZ\t%.12g\t%.12g\t%.12g\n",mode ? "H5" : "H3",g[0].estimate,g[1].estimate,
                    g[2].estimate,g[0].u,g[1].u,g[2].u,output_r[0],output_r[1],output_r[2]);
    }
    CHECK(passed[0],"H.2 paired observations give the resistance, reactance, magnitude and their correlations");
    CHECK(passed[1],"H.2 removing input correlations reproduces the uncertainties and output correlations in Table H.5");

    const double printed_input_u[3] = {.0032,.0095,.00075};
    double printed_output_u[3];
    int rounded = 1;
    for (int j = 0; j < 3; ++j) in[j].u = printed_input_u[j];
    for (int i = 0; i < 3; ++i) {
        mk_ub_gum g = {0};
        mk_ub_row rows[3];
        rounded &= mk_ubudget_gum(impedance,&i,3,in,corr,4,.95,NULL,&g,rows) == MK_UB_OK &&
                   near(g.u,published_u[i],.0005);
        printed_output_u[i] = g.u;
    }
    CHECK(rounded,"H.2 printed input standard uncertainties and observed correlations give all three printed H.3 uncertainties");
    if (report_values)
        fprintf(stderr,"H.2.H3_printed_input_u\tu_ohm\t%.12g\t%.12g\t%.12g\n",
                printed_output_u[0],printed_output_u[1],printed_output_u[2]);

    const double individual[5][3] = {{127.67,220.32,254.64},{127.89,219.79,254.29},{127.51,220.64,254.84},
                                     {127.71,218.97,253.49},{127.88,219.51,254.04}};
    double y[5][3];
    int ok = 1;
    for (int k = 0; k < 5; ++k) {
        for (int j = 0; j < 3; ++j) in[j].x = obs[k][j];
        for (int i = 0; i < 3; ++i) {
            mk_ub_gum g = {0};
            mk_ub_row rows[3];
            ok &= mk_ubudget_gum(impedance,&i,3,in,corr,4,.95,NULL,&g,rows) == MK_UB_OK;
            y[k][i] = g.estimate;
            ok &= near(y[k][i],individual[k][i],.005);
        }
    }
    five_sets(y,mean,u,corr);
    for (int i = 0; i < 3; ++i) ok &= near(mean[i],nominal[i],.0005) && near(u[i],published_u[i],.0005);
    CHECK(ok && near(corr[1],-.588,.0005) && near(corr[2],-.485,.0005) && near(corr[5],.993,.0005),
          "H.2 the five individual output observations reproduce the printed Table H.4 results");
}

static void linear_budgets(void)
{
    mk_ub_input in[] = {{"a",0,2,5,MK_UB_NORMAL},{"b",0,1,3,MK_UB_NORMAL},{"c",0,.5,INFINITY,MK_UB_NORMAL}};
    const double corr[] = {1,.75,0, .75,1,0, 0,0,1};
    mk_ub_gum g = {0};
    mk_ub_row rows[3] = {{0}};
    int ok = mk_ubudget_gum(linear3,NULL,3,in,NULL,0,.95,NULL,&g,rows) == MK_UB_OK;
    const double df = 17.25*17.25 / (256./5+1./3);
    const double k5 = 2.5705818356363;
    CHECK(ok && g.estimate == 0 && near(g.u,sqrt(17.25),1e-12) && near(g.dof,df,1e-12) &&
          near(g.k,k5,1e-10) && near(g.low,-k5*sqrt(17.25),1e-9) && near(g.high,k5*sqrt(17.25),1e-9),
          "independent linear budget gives exact variance, fractional Welch degrees and a Student band");

    ok = mk_ubudget_gum(linear3,NULL,3,in,corr,0,.95,NULL,&g,rows) == MK_UB_OK;
    const double variance[] = {13,-2,.25}, slope[] = {2,-1,1}, effect[] = {4,-1,.5};
    int rank = ok;
    for (int i = 0; i < 3; ++i)
        rank &= rows[i].input == i && rows[i].name == in[i].name &&
                near(rows[i].sensitivity,slope[i],1e-12) && near(rows[i].effect,effect[i],1e-12) &&
                near(rows[i].variance,variance[i],1e-10);
    CHECK(rank && near(g.u,sqrt(11.25),1e-12) &&
          near(rows[0].variance+rows[1].variance+rows[2].variance,g.u*g.u,1e-10),
          "signed covariance contributions 13, -2 and 0.25 add to total variance and rank by magnitude");
    CHECK(ok && near(g.u,sqrt(11.25),1e-12) && isnan(g.dof) && isnan(g.k) && isnan(g.expanded) &&
          isnan(g.low) && isnan(g.high) && g.coverage == .95,
          "correlated finite uncertainties without covariance provenance retain the budget with unknown coverage limits");
    ok = mk_ubudget_gum(linear3,NULL,3,in,corr,7,.95,NULL,&g,rows) == MK_UB_OK;
    CHECK(ok && near(g.u,sqrt(11.25),1e-12) && g.dof == 7 && near(g.k,2.36462425159,1e-9),
          "one observed covariance group uses its supplied degrees of freedom for expansion");

    const mk_ub_input pair[] = {{"unused",0,1,3,MK_UB_NORMAL},{"measured",0,1,7,MK_UB_NORMAL}};
    const double weak[] = {1,.03,.03,1};
    ok = mk_ubudget_gum(second,NULL,2,pair,weak,0,.95,NULL,&g,rows) == MK_UB_OK;
    CHECK(ok && g.u == 1 && g.dof == 7 && near(g.k,2.36462425159,1e-9),
          "correlation with an inactive input preserves the measured input's seven degrees of freedom");

    for (int i = 0; i < 3; ++i) in[i].dof = INFINITY;
    ok = mk_ubudget_gum(linear3,NULL,3,in,corr,0,.95,NULL,&g,rows) == MK_UB_OK;
    mk_ub_mc m = {0}, repeat = {0}, other = {0};
    const uint64_t seed = 807511;
    ok &= mk_ubudget_mc(linear3,NULL,3,in,corr,NULL,NULL,.95,32768,seed,&m) == MK_UB_OK;
    int replay = mk_ubudget_mc(linear3,NULL,3,in,corr,NULL,NULL,.95,32768,seed,&repeat) == MK_UB_OK &&
                 mk_ubudget_mc(linear3,NULL,3,in,corr,NULL,NULL,.95,32768,seed+1,&other) == MK_UB_OK;
    const double width = 1.95996398454*sqrt(11.25);
    CHECK(ok && isinf(g.dof) && near(g.k,1.95996398454,1e-10) && near(m.mean,0,.12) &&
          near(m.u,sqrt(11.25),.09) && near(m.low,-width,.22) && near(m.high,width,.22) &&
          mk_ubudget_compare(&g,&m,.22) == MK_UB_AGREE,
          "correlated Gaussian draws reproduce the analytic linear mean, standard uncertainty and coverage interval");
    CHECK(ok && replay && !memcmp(&m,&repeat,sizeof m) && memcmp(&m,&other,sizeof m),
          "the same seed replays Monte Carlo result bytes and a different seed changes them");
    if (report_values)
        fprintf(stderr,"linear_correlated\tu_GUM\t%.12g\tGUM_limits\t%.12g\t%.12g\tMC_mean\t%.12g"
                "\tMC_u\t%.12g\tMC_limits\t%.12g\t%.12g\n",g.u,g.low,g.high,m.mean,m.u,m.low,m.high);

    in[0].u = in[1].u = in[2].u = 1;
    in[0].name = in[1].name;
    ok = mk_ubudget_gum(sum3,NULL,3,in,NULL,0,.95,NULL,&g,rows) == MK_UB_OK;
    CHECK(ok && rows[0].input == 0 && rows[1].input == 1 && rows[2].input == 2 &&
          rows[0].variance == 1 && rows[1].variance == 1 && rows[2].variance == 1,
          "equal contributions keep input order even when two names coincide");
}

static void sum2(const double *x, double *y, void *ctx) { (void)ctx; *y = x[0]+x[1]; }
static void twice_plus(const double *x, double *y, void *ctx) { (void)ctx; *y = 2*x[0]+x[1]; }
static int coupled_uniform(mk_rng *rng, double *x, int n, void *ctx)
{
    (void)ctx;
    if (n != 2) return 1;
    x[0] = 1+2*(2*mk_rng_u53(rng)-1);
    x[1] = 5-2*x[0];
    return 0;
}

static void dependent_laws(void)
{
    const double anti[] = {1,-1,-1,1};
    mk_ub_input in[2] = {{"a",0,1,INFINITY,MK_UB_NORMAL},{"b",0,1,INFINITY,MK_UB_NORMAL}};
    mk_ub_gum g = {0}; mk_ub_mc m = {0}; mk_ub_row rows[2];
    int ok = mk_ubudget_gum(sum2,NULL,2,in,anti,0,.9,NULL,&g,rows) == MK_UB_OK &&
             mk_ubudget_mc(sum2,NULL,2,in,anti,NULL,NULL,.9,512,39,&m) == MK_UB_OK;
    CHECK(ok && near(g.u,0,1e-12) && near(m.mean,0,1e-12) && near(m.u,0,1e-12) &&
          near(m.low,0,1e-12) && near(m.high,0,1e-12),
          "a singular Gaussian correlation cancels the sum in both budgets");
    in[0] = (mk_ub_input){"a",1,2/sqrt(3.),INFINITY,MK_UB_UNIFORM};
    in[1] = (mk_ub_input){"b",3,4/sqrt(3.),INFINITY,MK_UB_UNIFORM};
    mk_ub_mc before;
    memset(&m,0x53,sizeof m); memcpy(&before,&m,sizeof m);
    ok = mk_ubudget_mc(twice_plus,NULL,2,in,anti,NULL,NULL,.95,1024,157,&m) == MK_UB_JOINT &&
         !memcmp(&m,&before,sizeof m);
    ok &= mk_ubudget_mc(twice_plus,NULL,2,in,anti,coupled_uniform,NULL,.95,1024,157,&m) == MK_UB_OK;
    CHECK(ok && near(m.mean,5,1e-14) && near(m.u,0,1e-14) && near(m.low,5,1e-14) && near(m.high,5,1e-14),
          "dependent rectangular marginals require a joint law and honor its physical draws");
}

static void distributions(void)
{
    const int law[] = {MK_UB_NORMAL,MK_UB_UNIFORM,MK_UB_TRIANGULAR,MK_UB_ARCSINE};
    const double q99[] = {2.326347874, .98*sqrt(3.), sqrt(6.)*(1-sqrt(.02)), sqrt(2.)*sin(.49*T_PI)};
    int ok = 1;
    for (int i = 0; i < 4; ++i) {
        const mk_ub_input in = {"x",3,2,7,law[i]};
        mk_ub_mc m = {0};
        ok &= mk_ubudget_mc(identity,NULL,1,&in,NULL,NULL,NULL,.98,24576,7211+(uint64_t)i,&m) == MK_UB_OK;
        ok &= near(m.mean,3,.095) && near(m.u,2,.07) && near(m.low,3-2*q99[i],.19) &&
              near(m.high,3+2*q99[i],.19) && m.coverage == .98;
    }
    CHECK(ok,"normal, rectangular, triangular and arcsine laws retain their assigned means, standard deviations and tails");

    const mk_ub_input normal = {"x",0,1,INFINITY,MK_UB_NORMAL};
    mk_ub_gum g = {0}; mk_ub_mc m = {0}; mk_ub_row row;
    ok = mk_ubudget_gum(square,NULL,1,&normal,NULL,0,.95,NULL,&g,&row) == MK_UB_OK &&
         mk_ubudget_mc(square,NULL,1,&normal,NULL,NULL,NULL,.95,49152,503827,&m) == MK_UB_OK;
    CHECK(ok && g.estimate == 0 && row.sensitivity == 0 && g.u == 0 && g.low == 0 && g.high == 0 &&
          near(m.mean,1,.035) && near(m.u,sqrt(2.),.065) && near(m.low,.0009821,.00035) &&
          near(m.high,5.023886,.24) && mk_ubudget_compare(&g,&m,.1) == MK_UB_DISAGREE,
          "squaring a centered Gaussian has zero first-order width and a nonzero chi-square Monte Carlo band");
    if (report_values)
        fprintf(stderr,"normal_square\tGUM_u\t%.12g\tMC_mean\t%.12g\tMC_u\t%.12g\tMC_limits\t%.12g\t%.12g\n",
                g.u,m.mean,m.u,m.low,m.high);
}

static int discrete_draw(mk_rng *rng, double *x, int n, void *ctx)
{
    (void)rng; (void)n;
    int *k = (int *)ctx;
    x[0] = (5*(*k)++ + 7)%12;
    return 0;
}

static void order_and_comparison(void)
{
    const mk_ub_input in = {"x",5.5,sqrt(143./12),INFINITY,MK_UB_CUSTOM};
    const double p[] = {.46,.56}, upper[] = {64,81};
    int ok = 1;
    for (int i = 0; i < 2; ++i) {
        int count = 0;
        mk_ub_mc m = {0};
        ok &= mk_ubudget_mc(square,NULL,1,&in,NULL,discrete_draw,&count,p[i],12,123,&m) == MK_UB_OK;
        ok &= count == 12 && near(m.mean,506./12,1e-12) && near(m.u,41.1622804681,1e-9) &&
              m.low == 4 && m.high == upper[i] && m.coverage == p[i];
    }
    CHECK(ok,"twelve permuted squares give sample moments and the exact JCGM 7.7.2 even and odd order statistics");
    mk_ub_gum g = {.low=-2,.high=2,.coverage=.9};
    mk_ub_mc m = {.low=-3,.high=3,.coverage=.9};
    ok = mk_ubudget_compare(&g,&m,1) == MK_UB_AGREE;
    m.low = -4;
    ok &= mk_ubudget_compare(&g,&m,1) == MK_UB_DISAGREE;
    m.low = -3; m.high = 4;
    ok &= mk_ubudget_compare(&g,&m,1) == MK_UB_DISAGREE;
    m.coverage = .95;
    ok &= mk_ubudget_compare(&g,&m,1) == MK_UB_UNAVAILABLE;
    m.coverage = .9; m.high = NAN;
    ok &= mk_ubudget_compare(&g,&m,1) == MK_UB_UNAVAILABLE;
    CHECK(ok,"comparison includes its tolerance boundary and checks both endpoints at identical coverage");
}

/* Keep padding, every row and every scalar in the byte comparison after a refusal. */
static int gum_probe(int *kept, mk_vecfn f, void *ctx, int n, const mk_ub_input *in, const double *r,
                     double df, double p, const mk_jac_opts *jac)
{
    struct { mk_ub_gum g; mk_ub_row rows[3]; } out;
    unsigned char before[sizeof out];
    memset(&out,0x53,sizeof out);
    memcpy(before,&out,sizeof out);
    const int status = mk_ubudget_gum(f,ctx,n,in,r,df,p,jac,&out.g,out.rows);
    if (status != MK_UB_OK) *kept &= memcmp(before,&out,sizeof out) == 0;
    return status;
}

static int mc_probe(int *kept, mk_vecfn f, void *ctx, int n, const mk_ub_input *in, const double *r,
                    mk_ub_draw draw, void *dctx, double p, size_t count)
{
    mk_ub_mc out;
    unsigned char before[sizeof out];
    memset(&out,0x53,sizeof out);
    memcpy(before,&out,sizeof out);
    const int status = mk_ubudget_mc(f,ctx,n,in,r,draw,dctx,p,count,7891,&out);
    if (status != MK_UB_OK) *kept &= memcmp(before,&out,sizeof out) == 0;
    return status;
}

static void failed_model(const double *x, double *y, void *ctx)
{
    int *left = (int *)ctx;
    *y = (*left)-- == 0 ? NAN : x[0];
}
static int failed_draw(mk_rng *rng, double *x, int n, void *ctx)
{
    (void)rng; (void)n;
    int *mode = (int *)ctx;
    x[0] = mode[0] == 1 && mode[1] == 3 ? NAN : 1;
    return ++mode[1] == 4 && mode[0] == 0;
}
static int extreme_draw(mk_rng *rng, double *x, int n, void *ctx)
{
    (void)rng; (void)n;
    int *k = (int *)ctx;
    x[0] = (*k)++ % 2 ? DBL_MAX : -DBL_MAX;
    return 0;
}

static void refusals(void)
{
    const mk_ub_input good = {"x",0,1,INFINITY,MK_UB_NORMAL};
    mk_ub_input in[] = {good,good,good};
    mk_jac_opts jac;
    mk_jac_defaults(&jac);
    jac.rel = NAN;
    int kept = 1;
    const double one = 1;
    int ok = gum_probe(&kept,identity,NULL,1,in,NULL,0,.9,&jac) == MK_UB_INVALID &&
             gum_probe(&kept,identity,NULL,1,in,NULL,.5,.9,NULL) == MK_UB_INVALID &&
             gum_probe(&kept,identity,NULL,0,in,NULL,0,.9,NULL) == MK_UB_INVALID &&
             gum_probe(&kept,identity,NULL,46341,in,&one,0,.9,NULL) == MK_UB_INVALID &&
             mc_probe(&kept,identity,NULL,46341,in,&one,NULL,NULL,.9,12) == MK_UB_INVALID &&
             gum_probe(&kept,NULL,NULL,1,in,NULL,0,.9,NULL) == MK_UB_INVALID &&
             mc_probe(&kept,identity,NULL,1,in,NULL,NULL,NULL,.99,12) == MK_UB_INVALID &&
             mc_probe(&kept,identity,NULL,1,in,NULL,NULL,NULL,.01,12) == MK_UB_INVALID &&
             mc_probe(&kept,identity,NULL,1,in,NULL,NULL,NULL,.5,SIZE_MAX) == MK_UB_INVALID &&
             mc_probe(&kept,identity,NULL,1,in,NULL,NULL,NULL,.5,1) == MK_UB_INVALID;
    const mk_ub_input invalid[] = {
        {NULL,0,1,1,MK_UB_NORMAL},{"",0,1,1,MK_UB_NORMAL},{"x",NAN,1,1,MK_UB_NORMAL},
        {"x",0,-1,1,MK_UB_NORMAL},{"x",0,INFINITY,1,MK_UB_NORMAL},{"x",0,1,.5,MK_UB_NORMAL},
        {"x",0,1,NAN,MK_UB_NORMAL},{"x",0,1,1,-1}
    };
    for (size_t i = 0; i < sizeof invalid/sizeof *invalid; ++i) {
        ok &= gum_probe(&kept,identity,NULL,1,invalid+i,NULL,0,.9,NULL) == MK_UB_INVALID;
        ok &= mc_probe(&kept,identity,NULL,1,invalid+i,NULL,NULL,NULL,.9,12) == MK_UB_INVALID;
    }
    CHECK(ok && kept,"invalid inputs, derivative options and unresolved empirical coverage preserve every output byte");

    const double bad_matrix[][9] = {
        {1,.2,0, .4,1,0, 0,0,1},
        {1,0,0, 0,.9,0, 0,0,1},
        {1,1.01,0, 1.01,1,0, 0,0,1},
        {1,.9,.9, .9,1,-.9, .9,-.9,1},
        {1,NAN,0, NAN,1,0, 0,0,1}
    };
    ok = kept = 1;
    for (size_t j = 0; j < sizeof bad_matrix/sizeof *bad_matrix; ++j) {
        ok &= gum_probe(&kept,linear3,NULL,3,in,bad_matrix[j],0,.9,NULL) == MK_UB_INVALID;
        ok &= mc_probe(&kept,linear3,NULL,3,in,bad_matrix[j],NULL,NULL,.9,12) == MK_UB_INVALID;
    }
    CHECK(ok && kept,"asymmetric, indefinite, unnormalized or nonfinite correlations refuse both budgets atomically");

    int left = 0;
    kept = 1;
    ok = gum_probe(&kept,failed_model,&left,1,in,NULL,0,.9,NULL) == MK_UB_MODEL;
    left = 2;
    ok &= gum_probe(&kept,failed_model,&left,1,in,NULL,0,.9,NULL) == MK_UB_MODEL;
    left = 10;
    ok &= mc_probe(&kept,failed_model,&left,1,in,NULL,NULL,NULL,.9,12) == MK_UB_MODEL;
    for (int mode = 0; mode < 2; ++mode) {
        int fail[] = {mode,0};
        ok &= mc_probe(&kept,identity,NULL,1,in,NULL,failed_draw,fail,.9,12) == MK_UB_MODEL;
    }
    CHECK(ok && kept,"failed nominal or displaced model evaluations, a late trial and failed joint draws publish no partial result");
    int k = 0;
    kept = 1;
    in[0].u = DBL_MAX;
    ok = gum_probe(&kept,identity,NULL,1,in,NULL,0,.9,NULL) == MK_UB_RANGE;
    ok &= mc_probe(&kept,identity,NULL,1,in,NULL,extreme_draw,&k,.9,12) == MK_UB_RANGE;
    in[0].u = 1e-200;
    ok &= gum_probe(&kept,identity,NULL,1,in,NULL,0,.9,NULL) == MK_UB_RANGE;
    CHECK(ok && kept,"unrepresentable variance contributions or sampled spread are range refusals with untouched destinations");

    in[0] = good;
    const double singular[] = {1,-1,0, -1,1,0, 0,0,1};
    int exhausted[2] = {0,0};
    ok = kept = 1;
    for (int method = 0; method < 2; ++method) {
        for (int kfail = 0; kfail < 32; ++kfail) {
            fail_after = kfail;
            const int rc = method == 0 ? gum_probe(&kept,linear3,NULL,3,in,singular,0,.9,NULL) :
                                        mc_probe(&kept,linear3,NULL,3,in,singular,NULL,NULL,.9,12);
            fail_after = -1;
            if (rc == MK_UB_OK) { exhausted[method] = kfail; break; }
            ok &= rc == MK_UB_NOMEM;
        }
    }
    CHECK(ok && kept && exhausted[0] > 0 && exhausted[1] > 0,
          "every failed allocation in either singular-correlation calculation preserves its outputs and permits retry");
}

int main(void)
{
    report_values = getenv("MK_UBUDGET_VALUES") != NULL;
    end_gauge();
    resistance();
    linear_budgets();
    dependent_laws();
    distributions();
    order_and_comparison();
    refusals();
    return wrong;
}
