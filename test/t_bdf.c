/* mk_bdf.h: exact solutions (a stiff scalar and a stiff linear pair) against the tolerance, the stiff problems of the
   IVP test set (Robertson, Van der Pol, HIRES, the Oregonator, E5, the pollution model) against its published
   reference values, Van der Pol at mu 1e6 against its asymptotic period, the error estimate's constant on a first
   step, the first step's size, dense output, runs in pieces (stopping at each end and stepping past it), a reset,
   per-component tolerances, the order reached, the Jacobian kept, counts, every refusal and failure, a small step on
   a large clock, hmax at the landing, pieces of 8 hmax, what y gets on -1, atol 0 on a component at 0. */
#include "../include/mk_bdf.h"
#include "t.h"

/* y' = -1e6 (y - sin t) + cos t: y = sin t from y(0) = 0 (Prothero and Robinson's test) */
static void pr_f(double t, const double *y, double *dy, void *c) { (void)c; dy[0] = -1e6 * (y[0] - sin(t)) + cos(t); }
static void pr_j(double t, const double *y, double *J, void *c) { (void)t, (void)y, (void)c; J[0] = -1e6; }
/* a stiff pair, eigenvalues -1 and -1000: y = (e^-t + e^-1000t, e^-t - e^-1000t) from (2, 0) */
static void lin_f(double t, const double *y, double *dy, void *c)
{
    (void)t, (void)c;
    dy[0] = -500.5 * y[0] + 499.5 * y[1], dy[1] = 499.5 * y[0] - 500.5 * y[1];
}
static void lin_j(double t, const double *y, double *J, void *c) { (void)t, (void)y, (void)c; J[0] = J[3] = -500.5, J[1] = J[2] = 499.5; }
static void lin_exact(double t, double *y) { y[0] = exp(-t) + exp(-1000 * t), y[1] = exp(-t) - exp(-1000 * t); }
static void dec_f(double t, const double *y, double *dy, void *c) { (void)t, (void)c; dy[0] = -y[0]; }
static void dec_j(double t, const double *y, double *J, void *c) { (void)t, (void)y, (void)c; J[0] = -1; }
/* two decays of different sizes (for per-component tolerances) */
static void dec2_f(double t, const double *y, double *dy, void *c) { (void)t, (void)c; dy[0] = -y[0], dy[1] = -2 * y[1]; }
static void dec2_j(double t, const double *y, double *J, void *c) { (void)t, (void)y, (void)c; J[0] = -1, J[1] = J[2] = 0, J[3] = -2; }
/* y' = 1 */
static void unit_f(double t, const double *y, double *dy, void *c) { (void)t, (void)y, (void)c; dy[0] = 1; }
static void unit_j(double t, const double *y, double *J, void *c) { (void)t, (void)y, (void)c; J[0] = 0; }
/* f NaN past t = 1 */
static void sq_f(double t, const double *y, double *dy, void *c) { (void)y, (void)c; dy[0] = sqrt(1 - t); }
static void sq_j(double t, const double *y, double *J, void *c) { (void)t, (void)y, (void)c; J[0] = 0; }
/* NaN in one component of f at the start, the other finite */
static long nan_calls;
static void nan0_f(double t, const double *y, double *dy, void *c) { (void)t, (void)c, nan_calls++; dy[0] = NAN, dy[1] = -y[1]; }
/* y' = -k(t) (y - cos t) - sin t: y = cos t from 1 whatever k does; k rises from 1 to 1e6 over about 0.02 near 1 */
static double kj_k(double t) { return 1 + 0.5e6 * (1 + tanh((t - 1) / 0.01)); }
static void kj_f(double t, const double *y, double *dy, void *c) { (void)c; dy[0] = -kj_k(t) * (y[0] - cos(t)) - sin(t); }
static void kj_j(double t, const double *y, double *J, void *c) { (void)y, (void)c; J[0] = -kj_k(t); }
/* y' = A y, A = D T D^-1, T = [[-2, 1], [1, -2]] (eigenvalues -1, -3), D = diag(1e-8, 1e5) */
static const double sz_A[4] = {-2, 1e-13, 1e13, -2};
static void sz_f(double t, const double *y, double *dy, void *c) { (void)t, (void)c; dy[0] = sz_A[0] * y[0] + sz_A[1] * y[1], dy[1] = sz_A[2] * y[0] + sz_A[3] * y[1]; }
static void sz_j(double t, const double *y, double *J, void *c) { (void)t, (void)y, (void)c; J[0] = sz_A[0], J[1] = sz_A[1], J[2] = sz_A[2], J[3] = sz_A[3]; }

/* the IVP test set's problems (Mazzia and Magherini): definitions and reference values from its problem files */
static void rober_f(double t, const double *y, double *f, void *c) { (void)t, (void)c; f[0] = -0.04 * y[0] + 1e4 * y[1] * y[2]; f[1] = 0.04 * y[0] - 1e4 * y[1] * y[2] - 3e7 * y[1] * y[1]; f[2] = 3e7 * y[1] * y[1]; }
static void rober_j(double t, const double *y, double *J, void *c)
{
    (void)t, (void)c;
    J[0] = -0.04, J[1] = 1e4 * y[2], J[2] = 1e4 * y[1];
    J[3] = 0.04, J[4] = -1e4 * y[2] - 6e7 * y[1], J[5] = -1e4 * y[1];
    J[6] = 0, J[7] = 6e7 * y[1], J[8] = 0;
}
static double vdp_eps = 1e-6;
static void vdp_f(double t, const double *y, double *f, void *c) { (void)t, (void)c; f[0] = y[1], f[1] = ((1 - y[0] * y[0]) * y[1] - y[0]) / vdp_eps; }
static void vdp_j(double t, const double *y, double *J, void *c) { (void)t, (void)c; J[0] = 0, J[1] = 1, J[2] = (-2 * y[0] * y[1] - 1) / vdp_eps, J[3] = (1 - y[0] * y[0]) / vdp_eps; }
static void hires_f(double t, const double *y, double *f, void *c)
{
    (void)t, (void)c;
    f[0] = -1.71 * y[0] + 0.43 * y[1] + 8.32 * y[2] + 0.0007;
    f[1] = 1.71 * y[0] - 8.75 * y[1];
    f[2] = -10.03 * y[2] + 0.43 * y[3] + 0.035 * y[4];
    f[3] = 8.32 * y[1] + 1.71 * y[2] - 1.12 * y[3];
    f[4] = -1.745 * y[4] + 0.43 * (y[5] + y[6]);
    f[5] = -280 * y[5] * y[7] + 0.69 * y[3] + 1.71 * y[4] - 0.43 * y[5] + 0.69 * y[6];
    f[6] = 280 * y[5] * y[7] - 1.81 * y[6];
    f[7] = -f[6];
}
static void hires_j(double t, const double *y, double *J, void *c)
{
    (void)t, (void)c;
    for (int i = 0; i < 64; i++) J[i] = 0;
    J[0] = -1.71, J[1] = 0.43, J[2] = 8.32;
    J[8] = 1.71, J[9] = -8.75;
    J[18] = -10.03, J[19] = 0.43, J[20] = 0.035;
    J[25] = 8.32, J[26] = 1.71, J[27] = -1.12;
    J[36] = -1.745, J[37] = 0.43, J[38] = 0.43;
    J[43] = 0.69, J[44] = 1.71, J[45] = -0.43 - 280 * y[7], J[46] = 0.69, J[47] = -280 * y[5];
    J[53] = 280 * y[7], J[54] = -1.81, J[55] = 280 * y[5];
    J[61] = -280 * y[7], J[62] = 1.81, J[63] = -280 * y[5];
}
static void orego_f(double t, const double *y, double *f, void *c)
{
    (void)t, (void)c;
    f[0] = 77.27 * (y[1] + y[0] * (1 - 8.375e-6 * y[0] - y[1]));
    f[1] = (y[2] - (1 + y[0]) * y[1]) / 77.27;
    f[2] = 0.161 * (y[0] - y[2]);
}
static void orego_j(double t, const double *y, double *J, void *c)
{
    (void)t, (void)c;
    J[0] = 77.27 * (1 - 2 * 8.375e-6 * y[0] - y[1]), J[1] = 77.27 * (1 - y[0]), J[2] = 0;
    J[3] = -y[1] / 77.27, J[4] = -(1 + y[0]) / 77.27, J[5] = 1 / 77.27;
    J[6] = 0.161, J[7] = 0, J[8] = -0.161;
}
static void e5_f(double t, const double *y, double *f, void *c)
{
    (void)t, (void)c;
    const double p1 = 7.89e-10 * y[0], p2 = 1.1e7 * y[0] * y[2], p3 = 1.13e9 * y[1] * y[2], p4 = 1.13e3 * y[3];
    f[0] = -p1 - p2, f[1] = p1 - p3, f[3] = p2 - p4, f[2] = f[1] - f[3];
}
static void e5_j(double t, const double *y, double *J, void *c)
{
    (void)t, (void)c;
    J[0] = -7.89e-10 - 1.1e7 * y[2], J[1] = 0, J[2] = -1.1e7 * y[0], J[3] = 0;
    J[4] = 7.89e-10, J[5] = -1.13e9 * y[2], J[6] = -1.13e9 * y[1], J[7] = 0;
    J[12] = 1.1e7 * y[2], J[13] = 0, J[14] = 1.1e7 * y[0], J[15] = -1.13e3;
    for (int j = 0; j < 4; j++) J[8 + j] = J[4 + j] - J[12 + j];
}
static const double pk[25] = {.35, .266e2, .123e5, .86e-3, .82e-3, .15e5, .13e-3, .24e5, .165e5, .9e4, .22e-1, .12e5, .188e1,
                               .163e5, .48e7, .35e-3, .175e-1, .1e9, .444e12, .124e4, .21e1, .578e1, .474e-1, .178e4, .312e1};
static void pollu_f(double t, const double *y, double *f, void *c)
{
    (void)t, (void)c;
    double r[25];
    r[0] = pk[0] * y[0], r[1] = pk[1] * y[1] * y[3], r[2] = pk[2] * y[4] * y[1], r[3] = pk[3] * y[6], r[4] = pk[4] * y[6];
    r[5] = pk[5] * y[6] * y[5], r[6] = pk[6] * y[8], r[7] = pk[7] * y[8] * y[5], r[8] = pk[8] * y[10] * y[1], r[9] = pk[9] * y[10] * y[0];
    r[10] = pk[10] * y[12], r[11] = pk[11] * y[9] * y[1], r[12] = pk[12] * y[13], r[13] = pk[13] * y[0] * y[5], r[14] = pk[14] * y[2];
    r[15] = pk[15] * y[3], r[16] = pk[16] * y[3], r[17] = pk[17] * y[15], r[18] = pk[18] * y[15], r[19] = pk[19] * y[16] * y[5];
    r[20] = pk[20] * y[18], r[21] = pk[21] * y[18], r[22] = pk[22] * y[0] * y[3], r[23] = pk[23] * y[18] * y[0], r[24] = pk[24] * y[19];
    f[0] = -r[0] - r[9] - r[13] - r[22] - r[23] + r[1] + r[2] + r[8] + r[10] + r[11] + r[21] + r[24];
    f[1] = -r[1] - r[2] - r[8] - r[11] + r[0] + r[20];
    f[2] = -r[14] + r[0] + r[16] + r[18] + r[21];
    f[3] = -r[1] - r[15] - r[16] - r[22] + r[14];
    f[4] = -r[2] + r[3] + r[3] + r[5] + r[6] + r[12] + r[19];
    f[5] = -r[5] - r[7] - r[13] - r[19] + r[2] + r[17] + r[17];
    f[6] = -r[3] - r[4] - r[5] + r[12];
    f[7] = r[3] + r[4] + r[5] + r[6];
    f[8] = -r[6] - r[7];
    f[9] = -r[11] + r[6] + r[8];
    f[10] = -r[8] - r[9] + r[7] + r[10];
    f[11] = r[8];
    f[12] = -r[10] + r[9];
    f[13] = -r[12] + r[11];
    f[14] = r[13];
    f[15] = -r[17] - r[18] + r[15];
    f[16] = -r[19];
    f[17] = r[19];
    f[18] = -r[20] - r[21] - r[23] + r[22] + r[24];
    f[19] = -r[24] + r[23];
}

typedef struct {
    const char *name;
    int n;
    double t1, y0[20], ref[20], atol;
    mk_odefn f;
    mk_odejac jac;
} prob;
static const prob P[] = {
    {"Robertson", 3, 1e11, {1, 0, 0}, {0.2083340149701255e-07, 0.8333360770334713e-13, 0.9999999791665050e+00}, 1e-20, rober_f, rober_j},
    {"Van der Pol mu 1e3", 2, 2, {2, 0}, {0.1706167732170483e+01, -0.8928097010247975e+00}, 0, vdp_f, vdp_j},
    {"HIRES", 8, 321.8122, {1, 0, 0, 0, 0, 0, 0, 0.0057},
     {0.7371312573325668e-3, 0.1442485726316185e-3, 0.5888729740967575e-4, 0.1175651343283149e-2, 0.2386356198831331e-2,
      0.6238968252742796e-2, 0.2849998395185769e-2, 0.2850001604814231e-2}, -1e-4, hires_f, hires_j},
    {"Oregonator", 3, 360, {1, 2, 3}, {0.1000814870318523e+01, 0.1228178521549917e+04, 0.1320554942846706e+03}, -1e-2, orego_f, orego_j},
    {"E5", 4, 1e13, {1.76e-3, 0, 0, 0}, {0.1152903278711829e-290, 0.8867655517642120e-22, 0.8854814626268838e-22, 0}, 1e-30, e5_f, e5_j},
    {"pollution", 20, 60, {0, 0.2, 0, 0.04, 0, 0, 0.1, 0.3, 0.01, 0, 0, 0, 0, 0, 0, 0, 0.007, 0, 0, 0},
     {0.5646255480022769e-01, 0.1342484130422339e+00, 0.4139734331099427e-08, 0.5523140207484359e-02, 0.2018977262302196e-06,
      0.1464541863493966e-06, 0.7784249118997964e-01, 0.3245075353396018e+00, 0.7494013383880406e-02, 0.1622293157301561e-07,
      0.1135863833257075e-07, 0.2230505975721359e-02, 0.2087162882798630e-03, 0.1396921016840158e-04, 0.8964884856898295e-02,
      0.4352846369330103e-17, 0.6899219696263405e-02, 0.1007803037365946e-03, 0.1772146513969984e-05, 0.5682943292316392e-04},
     1e-24, pollu_f, NULL},
};
/* correct digits at t1: minus log10 of the largest relative error over the components whose reference is above
   1e-30 */
static double digits(const prob *p, const double *y)
{
    double e = 0;
    for (int i = 0; i < p->n; i++) {
        if (!(fabs(p->ref[i]) > 1e-30)) continue;
        const double d = fabs(y[i] - p->ref[i]) / fabs(p->ref[i]);
        if (!(d <= e)) e = d;
    }
    return -log10(e);
}
/* atol: absolute, or (negative) a multiple of rtol; 0: rtol */
static int run_prob(const prob *p, double rtol, double *y, mk_bdf_stats *st)
{
    double a = p->atol > 0 ? p->atol : p->atol < 0 ? -p->atol * rtol : rtol;
    mk_bdf_opts o;
    mk_bdf_defaults(&o);
    o.rtol = rtol, o.atol = a, o.maxsteps = 200000;
    for (int i = 0; i < p->n; i++) y[i] = p->y0[i];
    return mk_bdf(p->f, p->jac, NULL, p->n, 0, y, p->t1, &o, st);
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void unit_f_(double t, const double *y, double *f, void *ctx) { (void)t, (void)y, (void)ctx; f[0] = 1; }
static void unit_j_(double t, const double *y, double *j, void *ctx) { (void)t, (void)y, (void)ctx; j[0] = 0; }
static void landing_rows(void)
{
    mk_bdf_opts o;
    mk_bdf_defaults(&o);
    o.h0 = o.hmax = 1, o.rtol = 1e-13, o.atol = 1e-13;
    double y = 0;
    mk_bdf_state s;
    int r = mk_bdf_init(&s, unit_f_, unit_j_, NULL, 1, 0, &y, &o);
    if (!r) r = mk_bdf_run(&s, 1 + 5e-13, &y);
    CHECK(r == 0 && s.hlast <= o.hmax, "y' = 1 from 0 to 1 + 5e-13 with h0 = hmax = 1: %d, the last step %.17g, not past hmax", r, s.hlast);
    mk_bdf_free(&s);
    mk_bdf_defaults(&o);
    o.h0 = 1, o.rtol = 1e-13, o.atol = 1e-13;
    const double t1 = 1 + 5e-13;
    y = 0;
    r = mk_bdf_init(&s, unit_f_, unit_j_, NULL, 1, 0, &y, &o);
    if (!r) r = mk_bdf_run(&s, t1, &y);
    CHECK(r == 0 && fabs(y - t1) <= DBL_EPSILON && s.tc == 0, "y' = 1 from 0 to 1 + 5e-13 with h0 1: %d, y %.17g at t %.17g, within an ulp of t1 (the landing step not snapped to the last one)", r, y, s.t);
    mk_bdf_free(&s);
}
int main(void)
{
    mk_bdf_opts o;
    { /* the stiff scalar against sin t, rtol 1e-4 .. 1e-10 */
        double err[4], worst = 0;
        long steps[4];
        int bad = 0;
        for (int e = 0; e < 4; e++) {
            const double rtol = pow(10.0, -4 - 2 * e);
            mk_bdf_defaults(&o);
            o.rtol = rtol, o.atol = rtol, o.maxsteps = 200000;
            double y = 0;
            mk_bdf_stats st = {0};
            bad += mk_bdf(pr_f, pr_j, NULL, 1, 0, &y, 10, &o, &st) != 0;
            err[e] = fabs(y - sin(10.0)), steps[e] = st.accepted;
            worst = fmax(worst, err[e] / rtol);
        }
        CHECK(!bad && worst < 3 && err[0] > err[1] && err[1] > err[2] && err[2] > err[3],
              "y' = -1e6 (y - sin t) + cos t to t 10, rtol = atol 1e-4, 1e-6, 1e-8, 1e-10: errors %.2g %.2g %.2g %.2g (at most %.2f rtol), steps %ld %ld %ld %ld",
              err[0], err[1], err[2], err[3], worst, steps[0], steps[1], steps[2], steps[3]);
    }
    { /* the stiff pair, exact solution, and its dense output inside every step */
        double worst = 0, dworst = 0;
        int bad = 0;
        for (int e = 0; e < 3; e++) {
            const double rtol = pow(10.0, -5 - 2 * e);
            mk_bdf_defaults(&o);
            o.rtol = rtol, o.atol = rtol;
            mk_bdf_state s;
            double y0[2] = {2, 0}, y[2], ex[2], yd[2];
            bad += mk_bdf_init(&s, lin_f, lin_j, NULL, 2, 0, y0, &o) != 0;
            o.past = 1;
            mk_bdf_state sp;
            bad += mk_bdf_init(&sp, lin_f, lin_j, NULL, 2, 0, y0, &o) != 0;
            bad += mk_bdf_run(&s, 10, y) != 0;
            lin_exact(10, ex);
            worst = fmax(worst, fmax(fabs(y[0] - ex[0]), fabs(y[1] - ex[1])) / rtol);
            /* one step at a time to 10: inside each step 9 points of the dense output against the exact solution,
               beside the error at the step's end */
            double ew = 0, dw = 0;
            while (sp.t < 10 && !bad) {
                bad += mk_bdf_run(&sp, nextafter(sp.t, INFINITY), yd) != 0;
                lin_exact(sp.t, ex);
                ew = fmax(ew, fmax(fabs(sp.y[0] - ex[0]), fabs(sp.y[1] - ex[1])));
                for (int q = 1; q <= 9; q++) {
                    const double tq = sp.t - 0.1 * q * sp.hlast;
                    if (mk_bdf_dense(&sp, tq, yd)) { bad++; continue; }
                    lin_exact(tq, ex);
                    dw = fmax(dw, fmax(fabs(yd[0] - ex[0]), fabs(yd[1] - ex[1])));
                }
            }
            dworst = fmax(dworst, dw / ew);
            mk_bdf_free(&s), mk_bdf_free(&sp);
        }
        CHECK(!bad && worst < 3 && dworst < 1.5, "stiff pair (eigenvalues -1, -1000) to t 10, rtol = atol 1e-5, 1e-7, 1e-9: error at most %.2f rtol at the end; the dense output inside the steps at most %.2f times the largest error at their ends",
              worst, dworst);
    }
    { /* components of very different sizes under one atol above the smaller: its weight is atol, not its size, so
         D^-1 M D keeps M's spread (with atol 0.1 a pivot under 1e-13 of its largest entry for every
         h / ((1 - kappa) gamma) over 6.3e-7); the rows and columns scaled as well it factors. From D (1, 1) (T's
         eigenvector for -1) to t 1 */
        int bad = 0;
        long most = 0;
        double worst = 0;
        for (int q = 0; q < 2; q++) {
            mk_bdf_defaults(&o);
            o.rtol = 1e-6, o.atol = q ? 1e-3 : 0.1, o.maxsteps = 100000;
            double y[2] = {1e-8, 1e5};
            mk_bdf_stats st = {0};
            bad += mk_bdf(sz_f, sz_j, NULL, 2, 0, y, 1, &o, &st) != 0;
            worst = fmax(worst, fabs(y[1] / (1e5 * exp(-1.0)) - 1));
            most = st.accepted > most ? st.accepted : most;
        }
        CHECK(!bad && most <= 100 && worst < 1e-4, "components 1e-8 and 1e5 coupled under one atol of 0.1 or 1e-3: %ld steps at most, the larger off its exact value by %.2g (relative)",
              most, worst);
    }
    { /* the IVP test set: each problem at rtol 1e-6 and 1e-8 against its reference */
        static const double want[6][2] = {{5.2, 6.4}, {4.6, 6.2}, {4.8, 6.4}, {3.5, 5.2}, {0, 0}, {5.8, 7.4}}; /* MADE UP floors: measured less 0.3-1 */
        for (int i = 0; i < 6; i++) {
            if (i == 4) continue; /* E5 has its own row */
            double y[20], d[2];
            long st6 = 0, st8 = 0;
            int r[2];
            for (int e = 0; e < 2; e++) {
                mk_bdf_stats st = {0};
                r[e] = run_prob(&P[i], e ? 1e-8 : 1e-6, y, &st);
                d[e] = digits(&P[i], y);
                if (e) st8 = st.accepted;
                else st6 = st.accepted;
            }
            CHECK(!r[0] && !r[1] && d[0] >= want[i][0] && d[1] >= want[i][1], "%s against the IVP test set's reference: %.2f correct digits at rtol 1e-6 (%ld steps), %.2f at 1e-8 (%ld)",
                  P[i].name, d[0], st6, d[1], st8);
        }
    }
    { /* Robertson's mass: y1 + y2 + y3 stays 1 to rounding (a linear invariant, kept by any linear multistep formula) */
        double y[3];
        mk_bdf_stats st = {0};
        const int r = run_prob(&P[0], 1e-6, y, &st);
        CHECK(!r && fabs(y[0] + y[1] + y[2] - 1) < 1e-14, "Robertson to 1e11: y1 + y2 + y3 off 1 by %.2g", y[0] + y[1] + y[2] - 1);
    }
    { /* E5: y2 and y3 near 9e-23 at 1e13, the end of the invariant y2 - y3 - y4 = 0 (its rounding, scaled by each
         step increase, stays in it: with ode15s's tenfold increases -4 to 0.5 digits) */
        double y[4], d[2];
        mk_bdf_stats st = {0};
        int r = run_prob(&P[4], 1e-6, y, &st);
        d[0] = digits(&P[4], y);
        r |= run_prob(&P[4], 1e-10, y, &st);
        d[1] = digits(&P[4], y);
        /* MADE UP floor 2 digits (2.45-2.93 measured; the rounding left in the invariant moves with every change of
           arithmetic, the LU's order included) */
        CHECK(!r && d[0] >= 2 && d[1] >= 2, "E5 to 1e13, atol 1e-30: %.2f correct digits in y2 and y3 at rtol 1e-6, %.2f at 1e-10 (%.4g, %.4g), %ld steps in all", d[0], d[1], y[1], y[2], st.accepted);
    }
    { /* Van der Pol at mu 1e6 from 0 to 2 (past the first jump) at rtol 1e-4 and 1e-7, against the run at 1e-12 (it
         agrees with the run at 1e-11 to 2.7e-10). Unscaled, M = I - hg J had pivots 3e-19 of its largest entry at
         y2 near 3e10 (determinant near 1), which mk_lu refuses: both returned -1 */
        vdp_eps = 1e-12;
        const double ref[2] = {1.705546217484, -0.893476362601}, rt[2] = {1e-4, 1e-7};
        double e[2];
        int bad = 0;
        long st2[2];
        for (int q = 0; q < 2; q++) {
            mk_bdf_defaults(&o);
            o.rtol = o.atol = rt[q], o.maxsteps = 200000;
            double y[2] = {2, 0};
            mk_bdf_stats st = {0};
            bad += mk_bdf(vdp_f, vdp_j, NULL, 2, 0, y, 2, &o, &st) != 0;
            e[q] = fmax(fabs(y[0] - ref[0]), fabs(y[1] - ref[1])), st2[q] = st.accepted;
        }
        vdp_eps = 1e-6;
        CHECK(!bad && e[0] < 1e-3 && e[1] < 1e-5, "Van der Pol mu 1e6 to t 2 at rtol 1e-4 and 1e-7: off the rtol 1e-12 run by %.2g and %.2g (%ld and %ld steps)", e[0], e[1], st2[0], st2[1]);
    }
    { /* Van der Pol at mu 1e6 (eps 1e-12): the period against (3 - 2 ln 2) + 3 a eps^(2/3), a = 2.338107 */
        vdp_eps = 1e-12;
        mk_bdf_defaults(&o);
        o.rtol = 1e-8, o.atol = 1e-8, o.past = 1, o.maxsteps = 1000000;
        mk_bdf_state s;
        double y0[2] = {2, 0}, y[2], cross[2];
        int nc = 0, bad = mk_bdf_init(&s, vdp_f, vdp_j, NULL, 2, 0, y0, &o) != 0;
        while (nc < 2 && s.t < 4 && !bad) { /* one step a call (t1 just past the integrator) */
            const double yp = s.y[0];
            bad += mk_bdf_run(&s, nextafter(s.t, INFINITY), y) != 0;
            if (yp > 0 && s.y[0] <= 0) { /* the downward crossing by bisection on the step's dense output */
                double a = s.tlast, b = s.t, ya[2];
                for (int it = 0; it < 100; it++) {
                    const double m = 0.5 * (a + b);
                    mk_bdf_dense(&s, m, ya);
                    if (ya[0] > 0) a = m;
                    else b = m;
                }
                cross[nc++] = 0.5 * (a + b);
            }
        }
        const double per = nc == 2 ? cross[1] - cross[0] : 0, want = 3 - 2 * log(2.0) + 3 * 2.338107 * pow(1e-12, 2.0 / 3);
        CHECK(!bad && nc == 2 && fabs(per - want) < 1e-6 * want, "Van der Pol mu 1e6 at rtol 1e-8: period %.10f against %.10f (asymptotic), %ld steps", per, want, s.st.accepted);
        mk_bdf_free(&s);
        vdp_eps = 1e-6;
    }
    { /* the error estimate's constant: on y' = -y from 1 the first step's Delta is h^2 / (1 - kappa + h) exactly, so
         a first step of 0.95 h* passes and one of 1.05 h* fails, h* where the estimate is 1 */
        int bad = 0;
        double hs[2];
        for (int b = 0; b < 2; b++) {
            const double kap = b ? 0 : -37. / 200, ec = kap + 0.5, sc = 1e-9 + 1e-6; /* the scale atol + rtol |y0| */
            double lo = 0, hi = 1;
            for (int it = 0; it < 200; it++) {
                const double m = 0.5 * (lo + hi);
                if (ec * m * m / (1 - kap + m) / sc < 1) lo = m;
                else hi = m;
            }
            hs[b] = lo;
            for (int q = 0; q < 2; q++) {
                mk_bdf_defaults(&o);
                o.rtol = 1e-6, o.atol = 1e-9, o.ndf = !b, o.h0 = (q ? 1.05 : 0.95) * lo, o.maxsteps = 1;
                mk_bdf_state s;
                double y0 = 1, y;
                bad += mk_bdf_init(&s, dec_f, dec_j, NULL, 1, 0, &y0, &o) != 0;
                mk_bdf_run(&s, 1, &y);
                bad += q ? !(s.st.rejected == 1 && s.st.accepted == 0) : !(s.st.rejected == 0 && s.st.accepted == 1);
                mk_bdf_free(&s);
            }
        }
        CHECK(!bad, "the error estimate's constant: a first step of 0.95 h* passes and one of 1.05 h* fails (h* %.6g for NDF1, %.6g for BDF1)", hs[0], hs[1]);
    }
    { /* the first step from y'' (BDF1's error): on y' = -y from 1, h = 1 / (1.25 sqrt(0.5 |y''| / sc)) */
        mk_bdf_defaults(&o);
        o.maxsteps = 1;
        mk_bdf_state s;
        double y0 = 1, y;
        int bad = mk_bdf_init(&s, dec_f, dec_j, NULL, 1, 0, &y0, &o) != 0;
        mk_bdf_run(&s, 1, &y);
        const double want = 1 / (1.25 * sqrt(0.5 / (1e-9 + 1e-6)));
        CHECK(!bad && s.st.accepted == 1 && fabs(s.hlast - want) < 1e-12 * want, "the first step on y' = -y: %.9g (from y'': %.9g)", s.hlast, want);
        mk_bdf_free(&s);
    }
    { /* h0 is the first step tried; hmax bounds every step */
        mk_bdf_defaults(&o);
        o.h0 = 1e-3, o.maxsteps = 1;
        mk_bdf_state s;
        double y0 = 1, y;
        int bad = mk_bdf_init(&s, dec_f, dec_j, NULL, 1, 0, &y0, &o) != 0;
        mk_bdf_run(&s, 1, &y);
        const double h1 = s.hlast;
        mk_bdf_free(&s);
        mk_bdf_defaults(&o);
        o.hmax = 0.01, o.past = 1;
        bad += mk_bdf_init(&s, dec_f, dec_j, NULL, 1, 0, &y0, &o) != 0;
        double hbig = 0;
        while (s.t < 1 && !bad) {
            bad += mk_bdf_run(&s, fmin(1, s.t + 1e-9), &y) != 0;
            hbig = fmax(hbig, s.hlast);
        }
        /* a step is the one t can take, (t + h) - t: hmax met to within half an ulp of t (1.1e-16 below t 1) */
        CHECK(!bad && h1 == 1e-3 && hbig <= 0.01 + 1.2e-16 && s.st.accepted >= 100, "h0 1e-3: the first step %.9g; hmax 0.01 over [0, 1]: the longest step %.17g, %ld steps", h1, hbig, s.st.accepted);
        mk_bdf_free(&s);
    }
    { /* runs in pieces: 1000 pieces stopping at each end give the one-call answer within the tolerance; stepping past
         the ends gives the one-call state bit for bit */
        mk_bdf_defaults(&o);
        o.rtol = 1e-8, o.atol = 1e-8;
        double ya[2] = {2, 0}, yb[2], ex[2];
        mk_bdf_stats sa = {0};
        int bad = mk_bdf(lin_f, lin_j, NULL, 2, 0, ya, 10, &o, &sa) != 0;
        mk_bdf_state s, sp, s1;
        double y0[2] = {2, 0};
        bad += mk_bdf_init(&s, lin_f, lin_j, NULL, 2, 0, y0, &o) != 0;
        for (int k = 1; k <= 1000; k++) bad += mk_bdf_run(&s, 0.01 * k, yb) != 0;
        lin_exact(10, ex);
        const double dpiece = fmax(fabs(yb[0] - ex[0]), fabs(yb[1] - ex[1]));
        o.past = 1;
        bad += mk_bdf_init(&sp, lin_f, lin_j, NULL, 2, 0, y0, &o) != 0;
        bad += mk_bdf_init(&s1, lin_f, lin_j, NULL, 2, 0, y0, &o) != 0;
        double yp[2], y1[2];
        for (int k = 1; k <= 1000; k++) bad += mk_bdf_run(&sp, 0.01 * k, yp) != 0;
        bad += mk_bdf_run(&s1, 10, y1) != 0;
        const int same = sp.t == s1.t && sp.y[0] == s1.y[0] && sp.y[1] == s1.y[1] && sp.st.accepted == s1.st.accepted;
        /* MADE UP bound 2000 steps (1313 measured; without the equal last steps 5139) */
        CHECK(!bad && s.t == 10 && s.st.accepted <= 2000 && dpiece < 3e-8 && same && fabs(yp[0] - ex[0]) < 3e-8,
              "1000 pieces to t 10: stopping at each end %ld steps (one call %ld), off the exact solution by %.2g; stepping past each end the one call's state bit for bit (%ld steps, t %.6g)",
              s.st.accepted, sa.accepted, dpiece, sp.st.accepted, sp.t);
        mk_bdf_free(&s), mk_bdf_free(&sp), mk_bdf_free(&s1);
    }
    { /* with past, a time before the integrator's last step is refused; one inside it is the polynomial */
        mk_bdf_defaults(&o);
        o.past = 1;
        mk_bdf_state s;
        double y0[2] = {2, 0}, y[2], ex[2];
        int bad = mk_bdf_init(&s, lin_f, lin_j, NULL, 2, 0, y0, &o) != 0;
        bad += mk_bdf_run(&s, 1, y) != 0;
        lin_exact(1, ex);
        const double tin = s.t - 0.5 * s.hlast;
        double yi[2], ei[2];
        const int ri = mk_bdf_run(&s, tin, yi), rb = mk_bdf_run(&s, s.t - 2 * s.hlast, yi + 0);
        mk_bdf_dense(&s, tin, ei);
        CHECK(!bad && s.t > 1 && fabs(y[0] - ex[0]) < 1e-5 && ri == 0 && rb == -1 && fabs(yi[0] - ei[0]) < 1e-300 + 0 * yi[1],
              "past: y(1) %.9f (exact %.9f) with the integrator at %.6g; inside the last step %d, before it %d", y[0], ex[0], s.t, ri, rb);
        mk_bdf_free(&s);
    }
    { /* a reset gives a fresh start: the same bits as a new integrator */
        mk_bdf_defaults(&o);
        mk_bdf_state s, s2;
        double y0[3] = {1, 0, 0}, ya[3], yb[3];
        int bad = mk_bdf_init(&s, rober_f, rober_j, NULL, 3, 0, y0, &o) != 0;
        bad += mk_bdf_run(&s, 40, ya) != 0;
        bad += mk_bdf_reset(&s, 0, y0) != 0;
        const long acc0 = s.st.accepted;
        bad += mk_bdf_run(&s, 40, ya) != 0;
        bad += mk_bdf_init(&s2, rober_f, rober_j, NULL, 3, 0, y0, &o) != 0;
        bad += mk_bdf_run(&s2, 40, yb) != 0;
        CHECK(!bad && ya[0] == yb[0] && ya[1] == yb[1] && ya[2] == yb[2] && s.st.accepted - acc0 == s2.st.accepted,
              "after a reset, Robertson to 40 again: the bits of a new integrator (%ld steps each)", s2.st.accepted);
        mk_bdf_free(&s), mk_bdf_free(&s2);
    }
    { /* per-component atol: the second component 1e-10 of the first */
        mk_bdf_defaults(&o);
        const double av[2] = {1e-12, 1e-22};
        o.rtol = 1e-6, o.atolv = av;
        double ya[2] = {1, 1e-10}, yb[2] = {1, 1e-10};
        int bad = mk_bdf(dec2_f, dec2_j, NULL, 2, 0, ya, 5, &o, NULL) != 0;
        o.atolv = NULL, o.atol = 1e-12;
        bad += mk_bdf(dec2_f, dec2_j, NULL, 2, 0, yb, 5, &o, NULL) != 0;
        const double ea = fabs(ya[1] / (1e-10 * exp(-10.0)) - 1), eb = fabs(yb[1] / (1e-10 * exp(-10.0)) - 1);
        CHECK(!bad && ea < 1e-4 && eb > 10 * ea, "atolv (1e-12, 1e-22): the small component's relative error %.2g; with atol 1e-12 for both %.2g", ea, eb);
    }
    { /* the order rises to 5 on a smooth solution; the Jacobian is kept across steps */
        mk_bdf_defaults(&o);
        o.rtol = 1e-10, o.atol = 1e-10;
        mk_bdf_state s;
        double y0[2] = {2, 0}, y[2];
        int bad = mk_bdf_init(&s, lin_f, lin_j, NULL, 2, 0, y0, &o) != 0, kmax = 0;
        for (int k = 1; k <= 100; k++) bad += mk_bdf_run(&s, 0.1 * k, y) != 0, kmax = s.k > kmax ? s.k : kmax;
        CHECK(!bad && kmax == 5 && s.st.jacs * 20 < s.st.accepted, "the stiff pair at rtol 1e-10: order %d reached; %ld Jacobians for %ld steps", kmax, s.st.jacs, s.st.accepted);
        mk_bdf_free(&s);
    }
    { /* counts: with jac NULL every call of f is a Newton iteration's, a column of a forward difference, or the start's
         and refresh's own; the answer the same as with the exact Jacobian to the tolerance */
        double ya[3], yb[3];
        mk_bdf_stats sa = {0}, sb = {0};
        prob pn = P[0];
        int bad = run_prob(&pn, 1e-6, ya, &sa) != 0;
        pn.jac = NULL;
        bad += run_prob(&pn, 1e-6, yb, &sb) != 0;
        const long want = sb.iters + 1 + 1 + 3 + (sb.jacs - 1) * 4; /* f0, the start's df/dt, 3 columns; each later J: f + 3 */
        CHECK(!bad && sa.evals == sa.iters + 2 && sb.evals == want && digits(&P[0], yb) > 5,
              "counts on Robertson: exact J %ld calls = %ld iterations + 2; by differences %ld calls (iterations, starts and %ld Jacobians: %ld), %.2f digits",
              sa.evals, sa.iters, sb.evals, sb.jacs, want, digits(&P[0], yb));
    }
    { /* a Newton failure with a Jacobian from an earlier step takes a new one: Van der Pol mu 1e3 with few failures */
        double y[2];
        mk_bdf_stats st = {0};
        const int r = run_prob(&P[1], 1e-6, y, &st);
        CHECK(!r && st.accepted < 3000 && st.nfails < st.accepted / 4, "Van der Pol mu 1e3 at rtol 1e-6: %ld steps, %ld Newton failures, %ld Jacobians", st.accepted, st.nfails, st.jacs);
    }
    { /* a Jacobian that moves by 1e6 while y = cos t stays smooth: a J kept from the move contracts Newton slowly
         (rate 0.055 at order 5), which asks for a new one, and one iteration is not taken as enough there (that
         error, amplified by the predictor, froze the step at 0.003: 747 steps). MADE UP bounds, 1.2 and 2 times
         what was measured (133 steps, 7 Newton failures) */
        mk_bdf_defaults(&o);
        o.rtol = 1e-6, o.atol = 1e-6;
        double y = 1;
        mk_bdf_stats st = {0};
        const int r = mk_bdf(kj_f, kj_j, NULL, 1, 0, &y, 3, &o, &st);
        CHECK(!r && fabs(y - cos(3.0)) < 1e-5 && st.accepted <= 160 && st.nfails <= 14, "y' = -k(t) (y - cos t) - sin t, k from 1 to 1e6 near t 1: y(3) off cos 3 by %.2g, %ld steps, %ld Newton failures, %ld Jacobians",
              fabs(y - cos(3.0)), st.accepted, st.nfails, st.jacs);
    }
    { /* against mk_ode23s on Robertson to 40 at the same tolerance */
        double ya[3] = {1, 0, 0}, yb[3] = {1, 0, 0}, h = 0;
        mk_bdf_defaults(&o);
        o.rtol = 1e-7, o.atol = 1e-12;
        mk_bdf_stats st = {0};
        mk_stiff_ctl c = {1e-7, 1e-12, 0, 1, 0, 0, 0, 0, 0, 200000};
        const int r1 = mk_bdf(rober_f, rober_j, NULL, 3, 0, ya, 40, &o, &st), r2 = mk_ode23s(rober_f, rober_j, NULL, 3, 0, yb, 40, &h, &c);
        const double ref0 = 0.7158270687193941, e1 = fabs(ya[0] - ref0) / ref0, e2 = fabs(yb[0] - ref0) / ref0;
        CHECK(!r1 && !r2 && st.accepted * 3 < c.accepted && e1 < 1e-5, "Robertson to 40, rtol 1e-7: mk_bdf %ld steps (y1 off by %.2g), mk_ode23s %ld (%.2g)", st.accepted, e1, c.accepted, e2);
    }
    { /* NDF against BDF on HIRES at rtol 1e-8 with the order at most 2: both to the reference, the NDF's smaller
         error constant (Shampine and Reichelt: steps 26 % longer) in at most 0.85 of the BDF's steps */
        double ya[8], yb[8];
        mk_bdf_stats sa = {0}, sb = {0};
        mk_bdf_defaults(&o);
        o.rtol = 1e-8, o.atol = 1e-12, o.maxorder = 2, o.ndf = 1;
        for (int i = 0; i < 8; i++) ya[i] = yb[i] = P[2].y0[i];
        int bad = mk_bdf(hires_f, hires_j, NULL, 8, 0, ya, P[2].t1, &o, &sa) != 0;
        o.ndf = 0;
        bad += mk_bdf(hires_f, hires_j, NULL, 8, 0, yb, P[2].t1, &o, &sb) != 0;
        CHECK(!bad && sa.accepted < 0.85 * sb.accepted && digits(&P[2], ya) > 5 && digits(&P[2], yb) > 5, "HIRES at rtol 1e-8, orders 1 and 2: NDF %ld steps, %.2f digits; BDF %ld, %.2f",
              sa.accepted, digits(&P[2], ya), sb.accepted, digits(&P[2], yb));
    }
    { /* failures: f NaN past t 1 (-1, the integrator stopped short of 1 with y its state there); maxsteps; a NaN
         in one component of f at the start (-1 before any step) */
        mk_bdf_defaults(&o);
        mk_bdf_state s;
        double y0 = 0, y = 0;
        int bad = mk_bdf_init(&s, sq_f, sq_j, NULL, 1, 0, &y0, &o) != 0;
        const int r = mk_bdf_run(&s, 2, &y);
        const double want = 2.0 / 3 * (1 - pow(1 - s.t, 1.5)), tnan = s.t;
        const int rnan = r;
        mk_bdf_free(&s);
        o.maxsteps = 10;
        double yr[3] = {1, 0, 0};
        bad += mk_bdf_init(&s, rober_f, rober_j, NULL, 3, 0, yr, &o) != 0;
        const int rm = mk_bdf_run(&s, 1e11, yr), rm2 = mk_bdf_run(&s, 1e11, yr);
        const long acc = s.st.accepted;
        const int same = yr[0] == s.y[0] && yr[2] == s.y[2];
        mk_bdf_free(&s);
        mk_bdf_defaults(&o);
        double yn[2] = {1, 1};
        nan_calls = 0;
        const int rn = mk_bdf(nan0_f, NULL, NULL, 2, 0, yn, 1, &o, NULL);
        /* y' = sqrt(1 - t) has f' unbounded at 1: y within 1e-4 there */
        CHECK(!bad && rnan == -1 && tnan < 1 && tnan > 0.999 && fabs(y - want) < 1e-4 && rm == -1 && rm2 == -1 && acc > 10 && acc <= 20 && same && rn == -1 && nan_calls == 1 && yn[0] == 1,
              "f NaN past t 1: %d at t %.9f, y %.9f (%.9f); maxsteps 10: %d, again %d (%ld steps, y the state); f NaN in one component at the start: %d after %ld call",
              rnan, tnan, y, want, rm, rm2, acc, rn, nan_calls);
    }
    { /* refusals */
        double y0[2] = {1, 1}, yb[2] = {1, NAN}, y[2];
        const double avbad[2] = {1e-9, -1};
        mk_bdf_state s;
        int r[16], k = 0;
        mk_bdf_defaults(&o);
        r[k++] = mk_bdf_init(&s, lin_f, NULL, NULL, -1, 0, y0, &o), mk_bdf_free(&s);
        r[k++] = mk_bdf_init(&s, lin_f, NULL, NULL, 46341, 0, y0, &o), mk_bdf_free(&s);
        r[k++] = mk_bdf_init(&s, lin_f, NULL, NULL, 2, NAN, y0, &o), mk_bdf_free(&s);
        r[k++] = mk_bdf_init(&s, lin_f, NULL, NULL, 2, 0, yb, &o), mk_bdf_free(&s);
        r[k++] = mk_bdf_init(&s, NULL, NULL, NULL, 2, 0, y0, &o), mk_bdf_free(&s);
        mk_bdf_opts b = o;
        b.rtol = -1, r[k++] = mk_bdf_init(&s, lin_f, NULL, NULL, 2, 0, y0, &b), mk_bdf_free(&s);
        b = o, b.atol = NAN, r[k++] = mk_bdf_init(&s, lin_f, NULL, NULL, 2, 0, y0, &b), mk_bdf_free(&s);
        b = o, b.atolv = avbad, r[k++] = mk_bdf_init(&s, lin_f, NULL, NULL, 2, 0, y0, &b), mk_bdf_free(&s);
        b = o, b.rtol = 0, b.atol = 0, r[k++] = mk_bdf_init(&s, lin_f, NULL, NULL, 2, 0, y0, &b), mk_bdf_free(&s);
        b = o, b.h0 = -1, r[k++] = mk_bdf_init(&s, lin_f, NULL, NULL, 2, 0, y0, &b), mk_bdf_free(&s);
        b = o, b.hmax = INFINITY, r[k++] = mk_bdf_init(&s, lin_f, NULL, NULL, 2, 0, y0, &b), mk_bdf_free(&s);
        b = o, b.maxorder = 6, r[k++] = mk_bdf_init(&s, lin_f, NULL, NULL, 2, 0, y0, &b), mk_bdf_free(&s);
        b = o, b.ndf = 2, r[k++] = mk_bdf_init(&s, lin_f, NULL, NULL, 2, 0, y0, &b), mk_bdf_free(&s);
        int ok = 1;
        for (int i = 0; i < k; i++) ok &= r[i] == -1;
        int bad = mk_bdf_init(&s, lin_f, lin_j, NULL, 2, 0, y0, &o) != 0;
        const int rt = mk_bdf_run(&s, NAN, y), rp = mk_bdf_run(&s, 1, y), rback = mk_bdf_run(&s, 0.5, y), rd = mk_bdf_dense(&s, -1, y);
        mk_bdf_free(&s), mk_bdf_free(&s);
        double z[1] = {7};
        const int r0 = mk_bdf(lin_f, NULL, NULL, 0, 0, z, 1, NULL, NULL), rback1 = mk_bdf(lin_f, NULL, NULL, 2, 1, y0, 0, NULL, NULL);
        CHECK(ok && !bad && rt == -1 && rp == 0 && rback == -1 && rd == -1 && r0 == 0 && z[0] == 7 && rback1 == -1 && y0[0] == 1,
              "refusals: %d bad options and sizes all -1; a NaN t1 %d; behind the integrator %d; dense output outside the step %d; n 0 integrates nothing (%d); t1 < t0 in one call %d",
              k, rt, rback, rd, r0, rback1);
    }
    { /* a small step on a large clock: y' = 1 from 0 at t0 1.7e9 s (an ulp 2^-22 s) over 2100 ulps in steps of 21.4
         ulps (h0 = hmax), which t can only take as 21 or 22: y(t1) is the span to y's own rounding, stopping at t1
         and stepping past it (t's steps once put y 1.75 % and 1.90 % high); steps of 21 ulps exactly; 2^-10 in steps
         of 21 ulps lands (its last steps once fell under the floor of 16 ulps: -1); and from t0 0 */
        const double u = 0x1p-22;
        double got[5], want[5];
        int r[5];
        long acc[5];
        for (int c = 0; c < 5; c++) {
            const double t0 = c == 4 ? 0 : 1700000000.0, h = c == 2 || c == 3 ? 21 * u : 21.4 * u, sp = c == 3 ? 0x1p-10 : 2100 * u;
            mk_bdf_defaults(&o);
            o.h0 = o.hmax = h, o.past = c == 1, o.rtol = o.atol = 1e-10, o.maxsteps = 15000;
            mk_bdf_state s;
            double y0 = 0, y = -314;
            r[c] = mk_bdf_init(&s, unit_f, unit_j, NULL, 1, t0, &y0, &o);
            if (!r[c]) r[c] = mk_bdf_run(&s, t0 + sp, &y);
            got[c] = y, want[c] = (t0 + sp) - t0, acc[c] = s.st.accepted;
            mk_bdf_free(&s);
        }
        int ok = got[2] == want[2];
        for (int c = 0; c < 5; c++) ok &= r[c] == 0 && (c == 2 || fabs(got[c] - want[c]) <= 1e-13 * want[c]);
        CHECK(ok, "y' = 1 on a clock at 1.7e9 s, 2100 ulps in steps of 21.4: %.17g and past it %.17g (the span %.17g), %ld steps; steps of 21 ulps %.17g; 2^-10 in steps of 21 ulps %d, %.17g; from t0 0 %.17g",
              got[0], got[1], want[0], acc[0], got[2], r[3], got[3], got[4]);
    }
    { /* hmax at the landing: h0 = hmax = 1 from 0 to 1.0625 takes two steps of 0.53125, not one of 1.0625 */
        mk_bdf_defaults(&o);
        o.h0 = o.hmax = 1;
        mk_bdf_state s;
        double y0 = 0, y = 0;
        int bad = mk_bdf_init(&s, unit_f, unit_j, NULL, 1, 0, &y0, &o) != 0;
        bad += mk_bdf_run(&s, 1.0625, &y) != 0;
        CHECK(!bad && s.st.accepted == 2 && s.hlast <= 1 && s.t == 1.0625 && fabs(y - 1.0625) < 1e-15, "hmax 1 to t 1.0625: %ld steps, the last %.17g, y %.17g", s.st.accepted, s.hlast, y);
        mk_bdf_free(&s);
    }
    { /* runs in pieces of 8 hmax (0.1 with hmax 0.0125, 0.7 with 0.0875, neither a binary fraction): every piece after
         the first in 8 steps, the count of steps left read within rounding (the time left over the step a hair past
         7 is 7, not 8 shorter ones and a rescale); MADE UP bound 40 LUs (9 and 14 measured; 135 and 185 when the
         count took t's rounding) */
        int bad = 0, off[2];
        long lus[2];
        for (int q = 0; q < 2; q++) {
            const double piece = q ? 0.7 : 0.1;
            mk_bdf_defaults(&o);
            o.h0 = o.hmax = piece / 8;
            mk_bdf_state s;
            double y0 = 1, y;
            bad += mk_bdf_init(&s, dec_f, dec_j, NULL, 1, 0, &y0, &o) != 0;
            long prev = 0;
            off[q] = 0;
            for (int k = 1; k <= 100 && !bad; k++) {
                bad += mk_bdf_run(&s, piece * k, &y) != 0;
                off[q] += k > 1 && s.st.accepted - prev != 8, prev = s.st.accepted;
            }
            bad += fabs(y - exp(-100 * piece)) > 1e-4 * exp(-100 * piece);
            lus[q] = s.st.lus;
            mk_bdf_free(&s);
        }
        CHECK(!bad && off[0] == 0 && off[1] == 0 && lus[0] <= 40 && lus[1] <= 40, "100 pieces of 8 hmax (0.1 and 0.7): pieces 2 to 100 not in 8 steps %d and %d; %ld and %ld LUs", off[0], off[1], lus[0], lus[1]);
    }
    { /* what y gets on -1: a refused request (a NaN t1, t1 behind the integrator, with past one before its last step)
         leaves it untouched; a failure (maxsteps run out) gives the last accepted state */
        mk_bdf_defaults(&o);
        mk_bdf_state s, sp;
        double y0[2] = {2, 0}, y[2];
        int bad = mk_bdf_init(&s, lin_f, lin_j, NULL, 2, 0, y0, &o) != 0;
        bad += mk_bdf_run(&s, 1, y) != 0;
        y[0] = y[1] = -314;
        const int rn = mk_bdf_run(&s, NAN, y), un = y[0] == -314 && y[1] == -314;
        const int rb = mk_bdf_run(&s, 0.5, y), ub = y[0] == -314 && y[1] == -314;
        o.past = 1;
        bad += mk_bdf_init(&sp, lin_f, lin_j, NULL, 2, 0, y0, &o) != 0;
        bad += mk_bdf_run(&sp, 1, y) != 0;
        y[0] = y[1] = -315;
        const int rp = mk_bdf_run(&sp, sp.tlast - 0.5 * sp.hlast, y), up = y[0] == -315 && y[1] == -315;
        mk_bdf_free(&s), mk_bdf_free(&sp);
        mk_bdf_defaults(&o);
        o.maxsteps = 10;
        double yr[3] = {1, 0, 0};
        bad += mk_bdf_init(&s, rober_f, rober_j, NULL, 3, 0, yr, &o) != 0;
        yr[0] = yr[1] = yr[2] = -316;
        const int rf = mk_bdf_run(&s, 1e11, yr), uf = yr[0] == s.y[0] && yr[1] == s.y[1] && yr[2] == s.y[2] && s.t > 0;
        mk_bdf_free(&s);
        CHECK(!bad && rn == -1 && un && rb == -1 && ub && rp == -1 && up && rf == -1 && uf,
              "on -1: a NaN t1, t1 behind, with past one before the last step leave y untouched (%d %d %d); maxsteps run out gives the state at t %.3g (%d)", un, ub, up, s.t, uf);
    }
    { /* atol 0 (relative error alone) on a component at 0 that f moves: no scale for the first step, -1 before it
         with y the start; atol 1e-10 runs */
        mk_bdf_defaults(&o);
        o.atol = 0, o.h0 = o.hmax = 0.01;
        double ya = 0, yb = 0;
        mk_bdf_stats sa = {0}, sb = {0};
        const int ra = mk_bdf(unit_f, unit_j, NULL, 1, 0, &ya, 0.5, &o, &sa);
        o.atol = 1e-10;
        const int rb = mk_bdf(unit_f, unit_j, NULL, 1, 0, &yb, 0.5, &o, &sb);
        CHECK(ra == -1 && ya == 0 && sa.accepted == 0 && rb == 0 && fabs(yb - 0.5) < 1e-12, "y' = 1 from 0, atol 0: %d before any step (%ld), y %g; atol 1e-10: %d, y %.17g", ra, sa.accepted, ya, rb, yb);
    }
    landing_rows();
    return wrong;
}
