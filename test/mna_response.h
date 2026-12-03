/* Closed forms for linear storage and independent reference solutions for two
   switching circuits. Component values and input waveforms are MADE UP fixtures. */
#ifndef MNA_RESPONSE_H
#define MNA_RESPONSE_H
#include "../include/mk_mna.h"
#ifndef CHECK
#include "t.h"
#endif

static double mna_response_peak(double peak, double e)
{
    return isfinite(e) ? fmax(peak, fabs(e)) : (double)INFINITY;
}

static double mna_level(double t, void *ctx)
{
    (void)t;
    return *(const double *)ctx;
}

/* A common voltage step into series RC, RL and RLC. The closed forms below
   are solutions of the continuous equations, sampled at every accepted end. */
static double mna_series_error(int circuit)
{
    double level = 0.0;
    mk_mna_element e[] = {
        {.kind=MK_MNA_V, .p=1, .wave=mna_level, .ctx=&level},
        {.kind=MK_MNA_R, .p=1, .n=2, .value=1.5},
        {.kind=MK_MNA_C, .p=2, .value=0.5},
        {.kind=MK_MNA_C, .p=3, .value=0.25}
    };
    int nodes = 2, count = 3;
    if (circuit == 1) e[2] = (mk_mna_element){.kind=MK_MNA_L, .p=2, .value=0.75};
    if (circuit == 2) {
        nodes = 3;
        count = 4;
        e[1].value = 0.5;
        e[2] = (mk_mna_element){.kind=MK_MNA_L, .p=2, .n=3, .value=0.5};
    }
    mk_mna s = {0};
    mk_mna_report report;
    int rc = mk_mna_init(&s, nodes, e, count, MK_MNA_FIXED);
    if (!rc) rc = mk_mna_dc(&s, 0.0, NULL);
    level = 2.0;
    double peak = 0.0, h = 1.0/256.0;
    for (int n = 1; !rc && n <= 1024; ++n) {
        rc = mk_mna_step(&s, h, MK_MNA_TRAP, NULL, n == 1, NULL, &report);
        if (rc) break;
        double t = n*h, actual, exact;
        if (circuit == 0) {
            actual = s.x[1];
            exact = -level*expm1(-t/0.75);
        } else if (circuit == 1) {
            actual = s.x[s.branch[2]];
            exact = -(level/1.5)*expm1(-2.0*t);
        } else {
            double beta = sqrt(7.75);
            actual = s.x[2];
            exact = level*(1.0-exp(-0.5*t)*(cos(beta*t)+0.5*sin(beta*t)/beta));
        }
        peak = mna_response_peak(peak, actual-exact);
    }
    mk_mna_free(&s);
    return rc ? (double)INFINITY : peak;
}

static double mna_current_ramp(double t, void *ctx)
{
    return *(const double *)ctx * t;
}

/* Two prescribed current slopes isolate the sign and both off-diagonals of
   v=L di/dt. The coupled energy term is M i1 i2, counted once per pair. */
static double mna_mutual_error(void)
{
    const double a = 1.25, b = -0.75;
    double peak = 0.0;
    for (int sign = -1; sign <= 1; sign += 2) {
        double m = sign*0.25;
        mk_mna_element e[] = {
            {.kind=MK_MNA_I, .p=0, .n=1, .wave=mna_current_ramp, .ctx=(void *)&a},
            {.kind=MK_MNA_I, .p=0, .n=2, .wave=mna_current_ramp, .ctx=(void *)&b},
            {.kind=MK_MNA_L, .p=1, .value=0.5}, {.kind=MK_MNA_L, .p=2, .value=0.75},
            {.kind=MK_MNA_MUTUAL, .ctrl=2, .other=3, .value=m}
        };
        mk_mna s = {0};
        mk_mna_report report;
        int rc = mk_mna_init(&s, 2, e, 5, MK_MNA_FIXED);
        if (!rc) rc = mk_mna_dc(&s, 0.0, NULL);
        for (int n = 1; !rc && n <= 8; ++n) {
            const double h = 0.125;
            rc = mk_mna_step(&s, h, MK_MNA_TRAP, NULL, n == 1, NULL, &report);
            if (rc) break;
            double i = a*n*h, j = b*n*h;
            peak = mna_response_peak(peak, s.x[0]-(0.5*a+m*b));
            peak = mna_response_peak(peak, s.x[1]-(m*a+0.75*b));
            peak = mna_response_peak(peak, report.stored-(0.25*i*i+m*i*j+0.375*j*j));
        }
        mk_mna_free(&s);
        if (rc) return (double)INFINITY;
    }
    return peak;
}

static double mna_rectifier_drive(double t, void *ctx)
{
    (void)ctx;
    return 0.9*sin(2.0*T_PI*t);
}

static double mna_rectifier_error(void)
{
    mk_mna_element e[] = {
        {.kind=MK_MNA_V, .p=1, .wave=mna_rectifier_drive},
        {.kind=MK_MNA_DIODE, .p=1, .n=2, .value=1e-9, .scale=0.04},
        {.kind=MK_MNA_R, .p=2, .value=1000.0}
    };
    mk_mna s = {0};
    mk_mna_report report;
    int rc = mk_mna_init(&s, 2, e, 3, MK_MNA_FIXED);
    if (!rc) rc = mk_mna_dc(&s, 0.0, NULL);
    double peak = 0.0;
    for (int n = 1; !rc && n <= 64; ++n) {
        rc = mk_mna_step(&s, 1.0/64.0, MK_MNA_TRAP, NULL, 0, NULL, &report);
        if (rc) break;
        double u = mna_rectifier_drive(n/64.0, NULL);
        double lo = fmin(u, 0.0), hi = fmax(u, 0.0);
        for (int k = 0; k < 60; ++k) {
            double drop = (lo+hi)/2.0;
            if (drop+1e-6*expm1(drop/0.04) > u) hi = drop;
            else lo = drop;
        }
        peak = mna_response_peak(peak, s.x[1]-(u-(lo+hi)/2.0));
    }
    mk_mna_free(&s);
    return rc ? (double)INFINITY : peak;
}

/* The buck's two phases are RLC step responses. Center each interval at its
   applied voltage, and carry the exact initial voltage and derivative across. */
static void mna_buck_phase(double *v, double *i, double input, double h)
{
    const double beta = sqrt(7.0);
    double u = *v-input, d = 4.0*(*i-0.5*(*v));
    double c = cos(beta*h), b = sin(beta*h)/beta, decay = exp(-h);
    *v = input + decay*(u*c+(d+u)*b);
    *i = 0.5*(*v) + 0.25*decay*(d*c-(8.0*u+d)*b);
}

typedef struct { double mean, current_pp, voltage_pp, ref_current_pp, ref_voltage_pp; } mna_buck_value;

static int mna_buck_result(mna_buck_value *out)
{
    mk_mna_element e[] = {
        {.kind=MK_MNA_V, .p=1, .value=4.0},
        {.kind=MK_MNA_SWITCH, .p=1, .n=2}, {.kind=MK_MNA_SWITCH, .p=2, .value=1.0},
        {.kind=MK_MNA_L, .p=2, .n=3, .value=0.5},
        {.kind=MK_MNA_C, .p=3, .value=0.25}, {.kind=MK_MNA_R, .p=3, .value=2.0}
    };
    mk_mna s = {0};
    mk_mna_report report;
    unsigned char sw[6] = {0,0,1,0,0,0};
    int rc = mk_mna_init(&s, 3, e, 6, MK_MNA_FIXED);
    if (!rc) rc = mk_mna_dc(&s, 0.0, sw);
    enum { samples = 64, cycles = 64 };
    const double h = 0.25/samples;
    double v = 0.0, i = 0.0, sum = 0.0;
    double low[4] = {INFINITY,INFINITY,INFINITY,INFINITY};
    double high[4] = {-INFINITY,-INFINITY,-INFINITY,-INFINITY};
    for (int n = 0; !rc && n < cycles*samples; ++n) {
        sw[1] = n % samples < 3*samples/8;
        sw[2] = !sw[1];
        double old = s.x[2];
        rc = mk_mna_step(&s, h, MK_MNA_TRAP, sw, 0, NULL, &report);
        if (rc) break;
        mna_buck_phase(&v, &i, sw[1] ? 4.0 : 0.0, h);
        if (n >= (cycles-1)*samples) {
            double sample[] = {s.x[s.branch[3]], s.x[2], i, v};
            sum += (old+sample[1])/2.0;
            for (int j = 0; j < 4; ++j) {
                if (!isfinite(sample[j])) rc = -1;
                low[j] = fmin(low[j], sample[j]);
                high[j] = fmax(high[j], sample[j]);
            }
        }
    }
    if (!rc) {
        *out = (mna_buck_value){sum/samples, high[0]-low[0], high[1]-low[1],
                               high[2]-low[2], high[3]-low[3]};
        if (!(low[0] > 0.0 && low[2] > 0.0)) rc = -1;
    }
    mk_mna_free(&s);
    return rc;
}

static double mna_smooth_drive(double t, void *ctx)
{
    (void)ctx;
    return 1.0-cos(t)+sin(t);
}

/* RC=1, vin=v+dv/dt with v=1-cos(t). Both v and its first derivative
   start at zero. The BDF mesh alternates h*3/4 and h*5/4 at every refinement. */
static double mna_order_error(int method, int count)
{
    mk_mna_element e[] = {
        {.kind=MK_MNA_V, .p=1, .wave=mna_smooth_drive},
        {.kind=MK_MNA_R, .p=1, .n=2, .value=1.0}, {.kind=MK_MNA_C, .p=2, .value=1.0}
    };
    mk_mna s = {0};
    mk_mna_report report;
    int rc = mk_mna_init(&s, 2, e, 3, MK_MNA_FIXED);
    if (!rc) rc = mk_mna_dc(&s, 0.0, NULL);
    for (int n = 0; !rc && n < count; ++n) {
        double h = 2.0/count;
        if (method == MK_MNA_BDF2) h *= n%2 ? 1.25 : 0.75;
        rc = mk_mna_step(&s, h, method, NULL, 0, NULL, &report);
    }
    double error = rc ? (double)INFINITY : fabs(s.x[1]-(1.0-cos(2.0)));
    mk_mna_free(&s);
    return error;
}

static double mna_pulse(double t, void *ctx)
{
    (void)ctx;
    return t < 1.0 ? sin(T_PI*t) : 0.0;
}

/* First a current pulse supplies energy, then parallel L and C exchange it
   over one free oscillation. Integrate injection and coil current independently
   to check the capacitor plate charge at the shared node. */
static int mna_lc_balance(double *drift, double *charge)
{
    mk_mna_element e[] = {
        {.kind=MK_MNA_I, .p=0, .n=1, .wave=mna_pulse},
        {.kind=MK_MNA_C, .p=1, .value=1.5}, {.kind=MK_MNA_L, .p=1, .value=0.75}
    };
    mk_mna s = {0};
    mk_mna_report r;
    int rc = mk_mna_init(&s, 1, e, 3, MK_MNA_FIXED);
    if (!rc) rc = mk_mna_dc(&s, 0.0, NULL);
    const double h = 1.0/64.0;
    double energy0 = 0.0;
    *drift = 0.0;
    *charge = 0.0;
    for (int n = 1; !rc && n <= 512; ++n) {
        double vold = s.x[0], iold = s.x[s.branch[2]];
        rc = mk_mna_step(&s, h, MK_MNA_TRAP, NULL, 0, NULL, &r);
        if (rc) break;
        double v = s.x[0], i = s.x[s.branch[2]], t = n*h;
        double energy = 0.75*v*v+0.375*i*i;
        if (n == 64) energy0 = energy;
        if (n >= 64) {
            *drift = mna_response_peak(*drift, energy-energy0);
            *drift = mna_response_peak(*drift, r.stored-energy);
            *drift = mna_response_peak(*drift, r.energy_error);
        }
        if (n > 1) {
            double q = 0.5*h*(mna_pulse(t-h,NULL)+mna_pulse(t,NULL)-iold-i);
            *charge = mna_response_peak(*charge, 1.5*(v-vold)-q);
            *charge = mna_response_peak(*charge, r.charge_error);
        }
    }
    mk_mna_free(&s);
    return !rc && energy0 > 0.05;
}

/* The capacitor takes an impulse at the edge. Its regular current at every
   later endpoint is zero. Unrestarted trapezoidal history alternates there. */
static double mna_switch_error(void)
{
    mk_mna_element e[] = {
        {.kind=MK_MNA_V, .p=1, .value=1.0},
        {.kind=MK_MNA_SWITCH, .p=1, .n=2}, {.kind=MK_MNA_SWITCH, .p=2, .value=1.0},
        {.kind=MK_MNA_C, .p=2, .value=1.0}
    };
    mk_mna s = {0};
    mk_mna_report report;
    unsigned char sw[4] = {0,0,1,0};
    int rc = mk_mna_init(&s, 2, e, 4, MK_MNA_FIXED);
    if (!rc) rc = mk_mna_dc(&s, 0.0, sw);
    sw[1] = 1; sw[2] = 0;
    double peak = 0.0;
    for (int n = 0; !rc && n < 8; ++n) {
        rc = mk_mna_step(&s, 0.125, MK_MNA_TRAP, sw, 0, NULL, &report);
        if (rc) break;
        peak = mna_response_peak(peak, s.x[1]-1.0);
        peak = mna_response_peak(peak, s.x[s.branch[3]]);
    }
    mk_mna_free(&s);
    return rc ? (double)INFINITY : peak;
}

static inline void mna_responses(void)
{
    CHECK(mna_series_error(0) < 3e-5, "RC voltage follows the exponential step");
    CHECK(mna_series_error(1) < 4e-5, "RL current follows the exponential step");
    CHECK(mna_series_error(2) < 4e-4, "RLC voltage follows the damped oscillation");
    CHECK(mna_mutual_error() < 1e-11, "signed mutual flux couples both windings");
    CHECK(mna_rectifier_error() < 1e-7, "half-wave rectifier agrees with independent diode roots");
    mna_buck_value b = {0};
    int buck = mna_buck_result(&b) == 0;
    CHECK(buck && fabs(b.mean-1.5) < 0.002, "buck converter mean follows its duty cycle");
    CHECK(buck && fabs(b.current_pp-b.ref_current_pp) < 0.002 && fabs(b.voltage_pp-b.ref_voltage_pp) < 0.001,
          "buck converter ripple agrees with its two analytic phase responses");
    for (int method = MK_MNA_TRAP; method <= MK_MNA_BDF2; ++method) {
        double e1 = mna_order_error(method, 32), e2 = mna_order_error(method, 64), e3 = mna_order_error(method, 128);
        double p = log2(e1/e2), q = log2(e2/e3);
        int second = p > 1.8 && p < 2.2 && q > 1.8 && q < 2.2;
        if (method == MK_MNA_TRAP) {
            CHECK(second, "trapezoidal steps show second-order convergence");
        } else {
            CHECK(second, "unequal BDF2 steps show second-order convergence");
        }
    }
    double energy, charge;
    int charged = mna_lc_balance(&energy, &charge);
    CHECK(charged && energy < 1e-10, "LC oscillation conserves stored energy");
    CHECK(charged && charge < 1e-11, "capacitor charge balances integrated terminal current");
    CHECK(mna_switch_error() < 1e-11, "a switch edge removes the alternating capacitor current");
}
#endif
