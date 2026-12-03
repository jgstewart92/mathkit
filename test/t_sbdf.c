/* mk_sbdf.h: first and second temporal order on a coupled linear system and two
   semidiscrete reaction-diffusion problems. Check times, shifts, storage, startup,
   refusal and retry. All discretizations and parameters below are synthetic. */
#include "../include/mk_sbdf.h"
#include "../include/mk_amg.h"
#include "../include/mk_ode.h"
#include "t.h"
#include <float.h>
#include <limits.h>

typedef struct {
    double tf, ts, gamma, guess;
    int bad_f, mode, calls;
} scalar_ctx;

static void scalar_f(double t, const double *u, double *f, void *ctx)
{
    scalar_ctx *c = ctx;
    c->tf = t;
    f[0] = c->bad_f ? (double)NAN : t + u[0];
}

static int scalar_solve(double t, double gamma, const double *rhs, double *x, void *ctx)
{
    scalar_ctx *c = ctx;
    c->ts = t;
    c->gamma = gamma;
    c->guess = x[0];
    c->calls++;
    x[0] = rhs[0] / (1 + gamma * t);
    if (c->mode == 1 || c->mode == 2) { x[0] = 42; return c->mode == 1 ? 1 : -2; }
    if (c->mode == 3) x[0] = (double)INFINITY;
    if (c->mode == 4) x[0] = 0.5; /* a solver that masks a bad input */
    return 0;
}

static void fixed_steps(void)
{
    mk_sbdf_state s;
    double w[5] = {0}, u = 2;
    const double h = 0.125, t0 = 2;
    scalar_ctx c = {0};
    int rc = mk_sbdf_init(&s, 1, 2, t0, h, w, 5);
    rc |= mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u);
    const double u1 = (2 + h * 4) / (1 + h * (t0 + h));
    CHECK(rc == 0 && u == u1 && c.gamma == h, "SBDF2 starts with SBDF1 at shift h");
    CHECK(c.tf == t0 && c.ts == t0 + h && c.guess == 2 && c.calls == 1,
          "reaction time, solve time and initial guess at startup");
    const double u2 = (4 * u1 - 2 + 2 * h * (2 * (t0 + h + u1) - 4)) / (3 + 2 * h * (t0 + 2 * h));
    rc = mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u);
    CHECK(rc == 0 && c.gamma == (2.0 / 3.0) * h && fabs(u - u2) < 8 * DBL_EPSILON,
          "SBDF2 at its second step solves the two-level recurrence");
    CHECK(c.tf == t0 + h && c.ts == t0 + 2 * h && c.guess == u1 && c.calls == 2,
          "reaction and implicit operator evaluated at their respective time levels");

    rc = mk_sbdf_init(&s, 1, 2, 0.5, -0.125, w, 5);
    u = 1;
    const double back1 = (1 - 0.125 * 1.5) / (1 - 0.125 * 0.375);
    const double back2 = (4 * back1 - 1 - 0.25 * (2 * (0.375 + back1) - 1.5)) / (3 - 0.25 * 0.25);
    rc |= mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u);
    rc |= mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u);
    CHECK(!rc && fabs(u - back2) < 8 * DBL_EPSILON && s.t == 0.25 && c.gamma < 0,
          "reinitialization discards prior history and supports negative h");
}

static void refusals(void)
{
    mk_sbdf_state s = {0};
    double w[7] = {0}, u = 2;
    scalar_ctx c = {0};
    CHECK(mk_sbdf_work(3, 1) == 6 && mk_sbdf_work(3, 2) == 15 && !mk_sbdf_work(-1, 1)
          && !mk_sbdf_work(0, 2) && !mk_sbdf_work(1, 3)
          && (sizeof(size_t) < 8 || mk_sbdf_work(INT_MAX, 2) == 5u * (size_t)INT_MAX),
          "workspace in doubles at both orders, invalid shapes and a large dimension");
    CHECK(mk_sbdf_init(NULL, 1, 1, 0, 1, w, 7) == -1 && mk_sbdf_init(&s, -1, 1, 0, 1, w, 7) == -1
          && mk_sbdf_init(&s, 0, 3, 0, 1, NULL, 0) == -1 && mk_sbdf_init(&s, 1, 0, 0, 1, w, 7) == -1,
          "init refuses a null state, a negative dimension and undefined orders");
    CHECK(mk_sbdf_init(&s, 1, 1, (double)NAN, 1, w, 7) == -1 && mk_sbdf_init(&s, 1, 1, 0, (double)INFINITY, w, 7) == -1
          && mk_sbdf_init(&s, 1, 2, 0, 0, w, 7) == -1, "init refuses nonfinite time, nonfinite h and zero h");
    CHECK(mk_sbdf_init(&s, 1, 1, 0, 1, NULL, 5) == -1 && mk_sbdf_init(&s, 1, 2, 0, 1, w, 4) == -1
          && mk_sbdf_init(&s, 1, 1, 0, 1, w, 1) == -1, "init refuses a missing or short nonempty workspace");
    CHECK(mk_sbdf_step(NULL, scalar_f, scalar_solve, &c, &u) == -1
          && mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u) == -1, "step refuses a null or zeroed state");
    int rc = mk_sbdf_init(&s, 0, 2, 0x1p30, 0x1.4p-22, NULL, 0);
    for (int i = 0; i < 4; i++) rc |= mk_sbdf_step(&s, NULL, NULL, NULL, NULL);
    CHECK(!rc && s.t == 0x1p30 + 0x1.4p-20 && s.tc == 0, "empty system advances a compensated clock without callbacks");
    rc = mk_sbdf_init(&s, 1, 1, 0x1p60, 0.01, w, 7);
    CHECK(!rc && mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u) == -1 && s.t == 0x1p60,
          "step refuses a clock increment that rounds away");
    rc = mk_sbdf_init(&s, 1, 1, DBL_MAX, DBL_MAX, w, 7);
    CHECK(!rc && mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u) == -1 && s.t == DBL_MAX,
          "step refuses an overflowing clock");
    rc = mk_sbdf_init(&s, 2, 1, 0, 0.25, w + 1, 4);
    CHECK(!rc && mk_sbdf_step(&s, NULL, scalar_solve, &c, &u) == -1
          && mk_sbdf_step(&s, scalar_f, NULL, &c, &u) == -1
          && mk_sbdf_step(&s, scalar_f, scalar_solve, &c, NULL) == -1,
          "a nonempty step requires solution, reaction and solve");
    CHECK(mk_sbdf_step(&s, scalar_f, scalar_solve, &c, w) == -1
          && mk_sbdf_step(&s, scalar_f, scalar_solve, &c, w + 1) == -1
          && mk_sbdf_step(&s, scalar_f, scalar_solve, &c, w + 4) == -1 && c.calls == 0,
          "a solution overlapping either end of workspace is refused before calling the solver");

    int atomic = 1, retries = 1;
    for (int prior = 0; prior <= 1; prior++) {
        for (int mode = 1; mode <= 3; mode++) {
            mk_sbdf_state good;
            double wg[5] = {0}, ref = 2;
            u = 2;
            rc = mk_sbdf_init(&s, 1, 2, 2, 0.125, w, 5);
            rc |= mk_sbdf_init(&good, 1, 2, 2, 0.125, wg, 5);
            c.mode = 0;
            if (prior) {
                rc |= mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u);
                rc |= mk_sbdf_step(&good, scalar_f, scalar_solve, &c, &ref);
            }
            c.mode = mode;
            atomic &= !rc && mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u) == -1
                      && u == ref && s.t == good.t && s.tc == good.tc && s.history == good.history;
            c.mode = 0;
            for (int i = 0; i < 2; i++) {
                rc |= mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u);
                rc |= mk_sbdf_step(&good, scalar_f, scalar_solve, &c, &ref);
            }
            retries &= !rc && u == ref && s.t == good.t;
        }
    }
    CHECK(atomic, "both solve error signs and a nonfinite result leave the solution and clock intact");
    CHECK(retries, "retries at startup and with history are bit-identical to uninterrupted steps");

    c.calls = 0;
    c.bad_f = 1;
    c.mode = 4;
    u = 1;
    rc = mk_sbdf_init(&s, 1, 1, 0, 1, w, 5);
    CHECK(!rc && mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u) == -1 && !c.calls && u == 1,
          "a nonfinite reaction is refused before the shifted solve");
    c.bad_f = 0;
    u = DBL_MAX;
    CHECK(mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u) == -1 && !c.calls && u == DBL_MAX,
          "finite inputs overflowing the right-hand side leave state intact");
    u = (double)NAN;
    CHECK(mk_sbdf_step(&s, scalar_f, scalar_solve, &c, &u) == -1 && !c.calls && isnan(u),
          "a nonfinite input solution is refused");
}

static void lin_f(double t, const double *u, double *f, void *ctx)
{
    (void)t; (void)ctx;
    f[0] = 0.75 * u[0];
    f[1] = 0.75 * u[1];
}

static int lin_solve(double t, double gamma, const double *rhs, double *x, void *ctx)
{
    (void)t; (void)ctx;
    int rp[] = {0, 2, 4}, ci[] = {0, 1, 0, 1};
    double a[] = {1 + 4 * gamma, -gamma, -gamma, 1 + 4 * gamma};
    mk_csr A = {2, rp, ci, a};
    return mk_cg(&A, rhs, x, MK_PC_IC0, 1e-14, 12, NULL, NULL);
}

static int linear(int order, int steps, double *err)
{
    double u[2] = {1.75, 0.25}, w[10] = {0};
    mk_sbdf_state s;
    if (mk_sbdf_init(&s, 2, order, 0, 1.0 / steps, w, 10)) return -1;
    for (int i = 0; i < steps; i++) if (mk_sbdf_step(&s, lin_f, lin_solve, NULL, u)) return -1;
    const double a = exp(-2.25), b = 0.75 * exp(-4.25);
    *err = fmax(fabs(u[0] - (a + b)), fabs(u[1] - (a - b)));
    return 0;
}

/* Periodic unit interval. The dimensionless coefficients and smooth nonconstant initial
   fields are manufactured fixtures for a temporal comparison at fixed spatial resolution.
   Pearson (1993), eq. 2; Gierer and Meinhardt (1972), eqs. 15a,b with constant sources. */
enum { NODES = 12, NVAR = NODES * 2 };
typedef struct {
    int gm, amg, builds, multilevel, solves;
    int rp[NODES + 1], ci[3 * NODES];
    double val[2][3 * NODES], gamma, diffusion[2];
    mk_csr A[2];
    mk_amg G[2];
} ring;

static void ring_init(ring *r, int gm, int amg, double *u)
{
    *r = (ring){0};
    r->gm = gm;
    r->amg = amg;
    r->diffusion[0] = gm ? 0.0025 : 0.01;
    r->diffusion[1] = gm ? 0.02 : 0.005;
    for (int i = 0; i < NODES; i++) {
        const double angle = 2 * T_PI * i / NODES;
        u[i] = (gm ? 1.1 : 0.7) + 0.15 * cos(angle) + 0.04 * sin(2 * angle);
        u[NODES + i] = (gm ? 1.0 : 0.22) + 0.06 * sin(angle) - 0.025 * cos(3 * angle);
        r->rp[i] = 3 * i;
        /* CSR requires sorted columns, including the two rows at the periodic seam. */
        const int left = (i + NODES - 1) % NODES, right = (i + 1) % NODES;
        const int first = i == 0 ? i : (i == NODES - 1 ? right : left);
        const int last = i == 0 ? left : (i == NODES - 1 ? i : right);
        r->ci[3 * i] = first;
        r->ci[3 * i + 1] = left + i + right - first - last;
        r->ci[3 * i + 2] = last;
    }
    r->rp[NODES] = 3 * NODES;
    for (int k = 0; k < 2; k++) r->A[k] = (mk_csr){NODES, r->rp, r->ci, r->val[k]};
}

static void reaction(double t, const double *u, double *f, void *ctx)
{
    (void)t;
    const ring *r = ctx;
    for (int i = 0; i < NODES; i++) {
        const double a = u[i], b = u[NODES + i];
        if (r->gm) {
            f[i] = 0.05 + a * a / b - a;
            f[NODES + i] = a * a - b;
        } else {
            f[i] = -a * b * b + 0.04 * (1 - a);
            f[NODES + i] = a * b * b - (0.04 + 0.06) * b;
        }
    }
}

static void full_rhs(double t, const double *u, double *f, void *ctx)
{
    const ring *r = ctx;
    reaction(t, u, f, ctx);
    for (int k = 0; k < 2; k++)
        for (int i = 0; i < NODES; i++) {
            const double *v = u + k * NODES;
            f[k * NODES + i] += r->diffusion[k] * NODES * NODES
                                 * (v[(i + NODES - 1) % NODES] - 2 * v[i] + v[(i + 1) % NODES]);
        }
}

static int ring_solve(double t, double gamma, const double *rhs, double *x, void *ctx)
{
    (void)t;
    ring *r = ctx;
    if (gamma != r->gamma) {
        mk_amg_opts opt = mk_amg_defaults();
        opt.coarse = 3;
        for (int k = 0; k < 2; k++) {
            const double g = gamma * r->diffusion[k] * NODES * NODES;
            for (int i = 0; i < NODES; i++)
                for (int e = r->rp[i]; e < r->rp[i + 1]; e++)
                    r->val[k][e] = r->ci[e] == i ? 1 + 2 * g : -g;
            if (r->amg) {
                mk_amg_free(&r->G[k]);
                if (mk_amg_build(&r->G[k], &r->A[k], NULL, 0, NULL, 1, NULL, &opt)) return -1;
                if (r->G[k].nl > 1) r->multilevel++;
            }
        }
        r->gamma = gamma;
        r->builds++;
    }
    for (int k = 0; k < 2; k++) {
        const int off = k * NODES;
        int rc;
        if (r->amg) rc = mk_cg_pc(&r->A[k], rhs + off, x + off, mk_amg_pc, &r->G[k], 2e-14, 40, NULL, NULL);
        else rc = mk_cg(&r->A[k], rhs + off, x + off, MK_PC_IC0, 2e-14, 40, NULL, NULL);
        if (rc) return rc;
        r->solves++;
    }
    return 0;
}

static double normdiff(const double *a, const double *b)
{
    double e = 0;
    for (int i = 0; i < NVAR; i++) {
        if (!isfinite(a[i]) || !isfinite(b[i])) return (double)INFINITY;
        e = fmax(e, fabs(a[i] - b[i]));
    }
    return e;
}

static void rk_ref(int gm, int steps, double *u)
{
    ring r;
    ring_init(&r, gm, 0, u);
    double work[MK_RK4_WORK(NVAR)], h = 1.0 / steps;
    for (int i = 0; i < steps; i++) mk_rk4_step(full_rhs, &r, NVAR, i * h, u, h, work);
}

static int ring_error(int gm, int order, int steps, const double *ref, double *e)
{
    ring r;
    double u[NVAR], w[5 * NVAR];
    ring_init(&r, gm, gm, u);
    mk_sbdf_state s;
    int rc = mk_sbdf_init(&s, NVAR, order, 0, 1.0 / steps, w, sizeof(w) / sizeof(*w));
    for (int i = 0; i < steps && !rc; i++) rc = mk_sbdf_step(&s, reaction, ring_solve, &r, u);
    if (r.builds != order || r.solves != 2 * steps || (gm && r.multilevel != 2 * r.builds)) rc = -1;
    *e = normdiff(u, ref);
    for (int k = 0; k < 2; k++) mk_amg_free(&r.G[k]);
    return rc;
}

static void orders(void)
{
    for (int model = 0; model < 3; model++) {
        const char *name = model == 0 ? "coupled linear" : model == 1 ? "Gray-Scott" : "Gierer-Meinhardt";
        double ref[NVAR] = {0}, referr = 0;
        if (model) {
            double coarse[NVAR], fine[NVAR];
            rk_ref(model == 2, 512, coarse);
            rk_ref(model == 2, 1024, fine);
            referr = normdiff(coarse, fine) / 15;
            for (int i = 0; i < NVAR; i++) ref[i] = fine[i] + (fine[i] - coarse[i]) / 15;
        }
        for (int order = 1; order <= 2; order++) {
            int rc = 0;
            double e[3] = {0};
            for (int j = 0; j < 3; j++) {
                const int steps = 32 << j;
                if (model == 0) rc |= linear(order, steps, &e[j]);
                else rc |= ring_error(model == 2, order, steps, ref, &e[j]);
            }
            const double p0 = log2(e[0] / e[1]), p1 = log2(e[1] / e[2]);
            CHECK(!rc && referr < 1e-4 * e[2] && fabs(p0 - order) < 0.18 && fabs(p1 - order) < 0.12,
                  "SBDF%d %s, max errors %.10g %.10g %.10g, orders %.5f %.5f, fine reference correction %.3g",
                  order, name, e[0], e[1], e[2], p0, p1, referr);
        }
    }
}

int main(void)
{
    fixed_steps();
    refusals();
    orders();
    return wrong;
}
