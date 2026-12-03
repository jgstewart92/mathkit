/* Lines and particles in velocities whose paths are known (uniform, a rotation, a saddle: all linear in position, so the
   trilinear field is exact but for the nodes' float rounding), their stops, the sampler of several fields, refusals. */
#include "../include/mk_trace.h"
#include "t.h"

enum { N = 33, CAP = 20000 };
static float U[3][N * N * N];
static unsigned char M[N * N * N];
static double xyz[3 * CAP];
static float speed[CAP];

/* the grid [0, 1]^3 with u = a + B (x - 1/2); the coefficients below are such that every node's value is a float */
static mk_trace_grid field(const double a[3], const double B[3][3])
{
    mk_trace_grid g = {.n = {N, N, N}, .lo = {0, 0, 0}, .h = 1.0 / (N - 1), .u = {U[0], U[1], U[2]}};
    for (int k = 0, id = 0; k < N; k++)
        for (int j = 0; j < N; j++)
            for (int i = 0; i < N; i++, id++)
                for (int c = 0; c < 3; c++)
                    U[c][id] = (float)(a[c] + B[c][0] * (i * g.h - 0.5) + B[c][1] * (j * g.h - 0.5) + B[c][2] * (k * g.h - 0.5));
    return g;
}
static const double none[3][3] = {{0}}, zero[3] = {0}, turn[3][3] = {{0, -1, 0}, {1, 0, 0}, {0, 0, 0}}, saddle[3][3] = {{1, 0, 0}, {0, -1, 0}, {0, 0, 0}};
static double dist(const double *a, const double *b) { return hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]); }

static void sampler(void)
{
    long differ = 0, nans = 0, tot = 0;
    for (int s = 0; s < 3; s++)
        for (int i = 0; i < N * N * N; i++) U[s][i] = (float)t_rand();
    U[1][500] = INFINITY;
    const int shapes[4][3] = {{N, N, N}, {1, 7, 9}, {5, 1, 1}, {2, 2, 2}};
    for (int c = 0; c < 4; c++) {
        mk_sdf g = {.n = {shapes[c][0], shapes[c][1], shapes[c][2]}, .lo = {-3, 1e3, 0.1}, .h = 0.07};
        const float *d[4] = {U[0], U[1], NULL, U[2]};
        for (int k = 0; k < 20000; k++) {
            double p[3], out[4];
            for (int a = 0; a < 3; a++) {
                const double r = t_rand(), node = floor((0.5 + 0.5 * t_rand()) * g.n[a]);
                p[a] = k % 5 == 0 ? g.lo[a] + g.h * node : g.lo[a] + g.h * (g.n[a] - 1) * (0.5 + 0.7 * r);
            }
            if (k % 997 == 0) p[k % 3] = NAN;
            mk_sdf_sample_fields(&g, 4, d, p, out);
            for (int j = 0; j < 4; j++) {
                g.d = (float *)(uintptr_t)d[j];
                const double one = mk_sdf_sample(&g, p);
                differ += isnan(one) ? !isnan(out[j]) : memcmp(&one, &out[j], sizeof one) != 0;
                nans += isnan(one) != 0, tot++;
            }
        }
    }
    CHECK(differ == 0 && nans > 0, "several fields at one point: %ld of %ld values differ from mk_sdf_sample's bits (%ld NaN in both)", differ, tot, nans);
}

static void lines(void)
{
    int stop = -9;
    const double a[3] = {2, 1, 0.5}, s0[3] = {0.1, 0.2, 0.3};
    mk_trace_grid g = field(a, none);
    int n = mk_trace_line(&g, s0, 0.01, 0.8, 0, xyz, speed, CAP, &stop);
    double off = 0, along = 0;
    const double len = sqrt(5.25);
    for (int i = 0; i < n; i++) { /* across the straight line, and along it */
        double r[3], s = 0;
        for (int c = 0; c < 3; c++) r[c] = xyz[3 * i + c] - s0[c], s += r[c] * a[c] / len;
        for (int c = 0; c < 3; c++) r[c] -= s * a[c] / len;
        off = fmax(off, dist(r, zero)), along = fmax(along, fabs(s - 0.01 * i));
    }
    CHECK(stop == MK_TRACE_LENGTH && (n == 81 || n == 82) && off < 5e-15 * 0.8 && along < 1e-14 && fabs(speed[7] - len) < 1e-6,
          "a uniform field: %d points, at most %.1e off the straight line of 0.8 and %.1e along it, stopped by its length", n, off, along);

    g = field(zero, turn);
    const double r0[3] = {0.75, 0.5, 0.5}, centre[3] = {0.5, 0.5, 0.5}, round1 = 2 * T_PI * 0.25;
    double drift = 0, err[3];
    for (int k = 0; k < 3; k++) { /* one turn in 157, 314 and 628 steps: the radius, and where it ends */
        const int steps = 157 << k;
        n = mk_trace_line(&g, r0, round1 / steps, round1 * (1 - 1e-9), 0, xyz, speed, CAP, &stop);
        err[k] = n == steps + 1 ? dist(xyz + 3 * (n - 1), r0) : 1;
        if (k == 1)
            for (int i = 0; i < n; i++) drift = fmax(drift, fabs(dist(xyz + 3 * i, centre) - 0.25));
    }
    CHECK(drift < 2e-10, "a rotation, one turn in 314 steps: the radius 0.25 drifts by %.2e at most", drift);
    const double p1 = log2(err[0] / err[1]), p2 = log2(err[1] / err[2]);
    CHECK(p1 > 3.7 && p1 < 4.3 && p2 > 3.7 && p2 < 4.3, "the same at 157, 314, 628 steps: %.2e, %.2e, %.2e off the start, order %.2f and %.2f", err[0], err[1], err[2], p1, p2);

    /* upstream from the end of a line: back to its start */
    n = mk_trace_line(&g, r0, 0.005, 0.5, 0, xyz, speed, CAP, &stop);
    double end[3] = {xyz[3 * (n - 1)], xyz[3 * (n - 1) + 1], xyz[3 * (n - 1) + 2]};
    const int m = mk_trace_line(&g, end, -0.005, 0.5, 0, xyz, speed, CAP, &stop);
    const double back = m > 0 ? dist(xyz + 3 * (m - 1), r0) : 1;
    CHECK(n > 99 && m == n && stop == MK_TRACE_LENGTH && back < 1e-9, "the line traced back against the flow: %d and %d points, %.1e off its start", n, m, back);
}

static void stops(void)
{
    const double a[3] = {1, 0, 0}, s0[3] = {0.1, 0.5, 0.5};
    int stop = -9;
    mk_trace_grid g = field(a, none);
    memset(M, 0, sizeof M);
    g.mask = M;
    for (int k = 0; k < N; k++)
        for (int j = 0; j < N; j++) M[16 + N * (j + N * k)] = (unsigned char)(1 + (j + k) % 2); /* a wall at x = 1/2, of 1s and 2s */
    const double face = 15.5 / 32, st = 0.003;
    int n = mk_trace_line(&g, s0, st, 5, 0, xyz, speed, CAP, &stop);
    const double last = n > 0 ? xyz[3 * (n - 1)] : 0;
    CHECK(stop == MK_TRACE_CLOSED && last < face && last + st >= face, "a wall of closed nodes at 0.5: the line ends %.4f before the half cell in front of it", face - last);
    g.mask = NULL;
    n = mk_trace_line(&g, s0, st, 5, 0, xyz, speed, CAP, &stop);
    CHECK(stop == MK_TRACE_BOX && n > 1 && xyz[3 * (n - 1)] <= 1 && xyz[3 * (n - 1)] + st > 1, "without the mask: out of the box, the last point at %.6f", xyz[3 * (n - 1)]);
    n = mk_trace_line(&g, s0, st, 5, 0, xyz, speed, 12, &stop);
    CHECK(stop == MK_TRACE_CAP && n == 12, "room for 12 points: %d written", n);
    const double wall[3] = {0.5, 0.5, 0.5}, outside[3] = {1.01, 0.5, 0.5}, nan3[3] = {0.5, NAN, 0.5};
    g.mask = M;
    const int c1 = mk_trace_line(&g, wall, st, 5, 0, xyz, speed, CAP, &stop), w1 = stop, c2 = mk_trace_line(&g, outside, st, 5, 0, xyz, speed, CAP, &stop), w2 = stop,
              c3 = mk_trace_line(&g, nan3, st, 5, 0, xyz, speed, CAP, &stop), w3 = stop;
    CHECK(c1 == 0 && w1 == MK_TRACE_CLOSED && c2 == 0 && w2 == MK_TRACE_BOX && c3 == 0 && w3 == MK_TRACE_BOX && mk_trace_where(&g, wall) == MK_TRACE_CLOSED &&
          mk_trace_where(&g, s0) == MK_TRACE_DONE, "a seed on a closed node, outside and not a number: no points, each with its reason");

    /* the stagnation point of u = (x, -y) about the centre: down the y axis, under a speed; and from the point itself */
    g = field(zero, saddle);
    const double top[3] = {0.5, 0.9, 0.5}, mid[3] = {0.5, 0.5, 0.5};
    n = mk_trace_line(&g, top, 0.002, 5, 0.01, xyz, speed, CAP, &stop);
    const double y = n > 0 ? xyz[3 * (n - 1) + 1] - 0.5 : 1;
    CHECK(stop == MK_TRACE_SLOW && fabs(y) < 0.01 && n > 1 && speed[n - 2] >= 0.01f, "toward a stagnation point: stopped %.4f from it, where the speed falls below 0.01", y);
    n = mk_trace_line(&g, mid, 0.002, 5, 0, xyz, speed, CAP, &stop);
    CHECK(n == 1 && stop == MK_TRACE_SLOW, "from the point at rest with no speed limit: one point, stopped (%d, %d)", n, stop);
    U[0][5 + N * (5 + N * 5)] = NAN;
    const double bad[3] = {5.1 / 32, 5.1 / 32, 5.1 / 32};
    double q[3] = {bad[0], bad[1], bad[2]}, t = -1;
    n = mk_trace_line(&g, bad, 0.002, 5, 0, xyz, speed, CAP, &stop);
    const int wc = mk_trace_carry(&g, q, 1, 10, &t);
    CHECK(n == 1 && stop == MK_TRACE_BAD && wc == MK_TRACE_BAD && t == 0 && !memcmp(q, bad, sizeof q), "a NaN velocity ends the line and the particle where they stand");
    g = field(a, none);
    U[0][8 + N * (16 + N * 16)] = NAN; /* the next cell's corner: the step's later stages meet it */
    const double before[3] = {6.9 / 32, 0.5, 0.5};
    memcpy(q, before, sizeof q);
    n = mk_trace_line(&g, before, 0.02, 5, 0, xyz, speed, CAP, &stop);
    const int wn = mk_trace_carry(&g, q, 0.02, 10, &t);
    CHECK(n == 1 && stop == MK_TRACE_BAD && wn == MK_TRACE_BAD && t == 0 && !memcmp(q, before, sizeof q), "a NaN velocity a step ahead: both end at the last point that was one (%d, %d; t %g)", stop, wn, t);
}

static void particles(void)
{
    mk_trace_grid g = field(zero, turn);
    double p[3] = {0.75, 0.5, 0.5}, t = -1;
    const double T = 2 * T_PI / 3, want[3] = {0.5 + 0.25 * cos(T), 0.5 + 0.25 * sin(T), 0.5};
    int why = mk_trace_carry(&g, p, T, 1000, &t);
    const double e1 = dist(p, want);
    CHECK(why == MK_TRACE_DONE && t == T && e1 < 3e-6, "a particle in the rotation, a third of a turn: %.1e off (steps of one spacing)", e1);
    /* a particle that speeds up: e^t from 1/32 of the way out; steps set by the speed it had at the start would be 32 spacings long at the end */
    g = field(zero, saddle);
    double s[3] = {0.5 + 1.0 / 64, 0.75, 0.5};
    const double S = log(30), far[3] = {0.5 + 30.0 / 64, 0.5 + 0.25 / 30, 0.5};
    why = mk_trace_carry(&g, s, S, 1000, &t);
    const double e2 = dist(s, far);
    CHECK(why == MK_TRACE_DONE && e2 < 2e-3, "a particle that speeds up 30 times along a saddle: %.1e off its exponential", e2);
    /* from 1/100 to 1/2 of a spacing beside the point at rest, where the speed is next to nothing, for e^t = 2 to 1000 */
    double worst = 0;
    int carried = 0;
    for (int i = 0; i < 400; i++) {
        const double off = pow(50, i / 399.0) / 3200, grow = exp(log(2) + (i * 37 % 400) / 399.0 * log(500));
        if (off * grow > 0.45) continue;
        double r[3] = {0.5 + off, 0.5 - off, 0.5};
        const double to[3] = {0.5 + off * grow, 0.5 - off / grow, 0.5};
        why = mk_trace_carry(&g, r, log(grow), 1000, &t);
        worst = fmax(worst, why == MK_TRACE_DONE ? dist(r, to) / (off * grow) : 1), carried++;
    }
    CHECK(carried > 200 && worst < 0.02, "%d particles from beside the point at rest: at most %.1e of the distance travelled off their exponentials", carried, worst);
    double b[3] = {0.5 + 1.0 / 64, 0.75, 0.5}, c[3] = {0.1, 0.5, 0.5}, d[3] = {0.1, 0.5, 0.5}, tb = -1, tc = -1, td = -1;
    const int wb = mk_trace_carry(&g, b, 100, 1000, &tb);
    const double a[3] = {2, 0, 0};
    g = field(a, none);
    memset(M, 0, sizeof M);
    for (int k = 0; k < N; k++)
        for (int j = 0; j < N; j++) M[16 + N * (j + N * k)] = 1;
    g.mask = M;
    const int wc = mk_trace_carry(&g, c, 10, 1000, &tc);
    g.mask = NULL;
    const int wd = mk_trace_carry(&g, d, 0.2, 5, &td);
    CHECK(wb == MK_TRACE_BOX && b[0] > 1 && tb > log(32) && tb < log(32) + 0.1 && wc == MK_TRACE_CLOSED && fabs(tc - (c[0] - 0.1) / 2) < 1e-15 &&
          c[0] >= 15.5 / 32 && c[0] < 16.5 / 32 && wd == MK_TRACE_CAP && td < 0.2 && fabs(d[0] - 0.1 - 2 * td) < 1e-15,
          "particles that end early: out of the box at t %.3f (ln 32 = 3.466), at the wall at %.4f, out of steps at %.4f, each where the time taken puts it", tb, tc, td);
}

static void refusals(void)
{
    const double a[3] = {1, 0, 0}, s0[3] = {0.1, 0.5, 0.5};
    mk_trace_grid g = field(a, none), h;
    int stop = 77, ok = 1;
    xyz[0] = 5, speed[0] = 6;
    const double bad[][3] = {{0, 1, 0}, {NAN, 1, 0}, {INFINITY, 1, 0}, {0.1, -1, 0}, {0.1, NAN, 0}, {0.1, 1, -1}, {0.1, 1, NAN}}; /* step, length, speed */
    for (size_t i = 0; i < sizeof bad / sizeof *bad; i++) ok &= mk_trace_line(&g, s0, bad[i][0], bad[i][1], bad[i][2], xyz, speed, CAP, &stop) == -1;
    ok &= mk_trace_line(&g, s0, 0.1, 1, 0, xyz, speed, 0, &stop) == -1 && mk_trace_line(&g, s0, 0.1, 1, 0, xyz, speed, INT_MIN, &stop) == -1;
    ok &= mk_trace_line(NULL, s0, 0.1, 1, 0, xyz, speed, 9, &stop) == -1 && mk_trace_line(&g, NULL, 0.1, 1, 0, xyz, speed, 9, &stop) == -1;
    double q[3] = {0.1, 0.5, 0.5}, t = 3;
    const double T[] = {-1, NAN, INFINITY};
    for (int i = 0; i < 3; i++) ok &= mk_trace_carry(&g, q, T[i], 9, &t) == MK_TRACE_INVALID;
    ok &= mk_trace_carry(&g, q, 1, 0, &t) == MK_TRACE_INVALID && mk_trace_carry(&g, NULL, 1, 9, &t) == MK_TRACE_INVALID;
    for (int c = 0; c < 6; c++) {
        h = g;
        if (c == 0) h.n[1] = 0;
        if (c == 1) h.n[2] = INT_MIN;
        if (c == 2) h.h = 0;
        if (c == 3) h.h = INFINITY;
        if (c == 4) h.lo[0] = NAN;
        if (c == 5) h.u[2] = NULL;
        ok &= mk_trace_line(&h, s0, 0.1, 1, 0, xyz, speed, 9, &stop) == -1 && mk_trace_carry(&h, q, 1, 9, &t) == MK_TRACE_INVALID && mk_trace_where(&h, s0) == MK_TRACE_INVALID;
    }
    CHECK(ok && stop == 77 && xyz[0] == 5 && speed[0] == 6 && t == 3 && !memcmp(q, s0, sizeof q), "bad steps, lengths, speeds, times, caps and grids are refused with nothing written");
}

int main(void)
{
    sampler();
    lines();
    stops();
    particles();
    refusals();
    return wrong;
}
