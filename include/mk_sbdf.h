/* mathkit: fixed-step semi-implicit backward differentiation for u' = L u + f(t,u).
   Ascher, Ruuth and Wetton, "Implicit-Explicit Methods for Time-Dependent Partial Differential
   Equations" (1995), p. 801 eq. (13) and p. 803 eq. (17). One explicit evaluation and one
   shifted linear solve per step.
   A single SBDF1 step starts SBDF2: its O(h^2) starting error suffices for global order two.

   The caller's solve(tnew, gamma, rhs, x, ctx) solves (I - gamma L(tnew)) x = rhs.
   x starts at the last accepted u and does not overlap rhs. For L = M^-1 K the same
   callback can solve (M - gamma K) x = M rhs. It may use one sparse solve for all
   species, or one per species when L is block diagonal. Return zero on convergence.
   The explicit callback has the mk_odefn signature from mk_ode.h. Both callbacks share
   ctx and the caller chooses the vector layout.

   Allocate mk_sbdf_work(n, order) doubles once, disjoint from u and the state.
   The state borrows this storage; its fields are read-only to the caller. Reinitialize
   to change h or order, or to restart after editing u. No allocation in init or step. */
#ifndef MK_SBDF_H
#define MK_SBDF_H
#include "mk_dd.h" /* compensated summation of fixed steps */
#include <stdint.h>
#include <string.h>

typedef int (*mk_sbdf_solve)(double tnew, double gamma, const double *rhs, double *x, void *ctx);
typedef struct {
    int n, order, history;
    double t, tc, h; /* current time t + its rounding correction tc */
    double *work;
} mk_sbdf_state;

/* Workspace in doubles, including history; zero for an empty system or invalid shape. */
static inline size_t mk_sbdf_work(int n, int order)
{
    if (n <= 0 || (order != 1 && order != 2)) return 0;
    const size_t count = order == 1 ? 2u : 5u;
    if ((size_t)n > SIZE_MAX / sizeof(double) / count) return 0;
    return count * (size_t)n;
}

/* 0 on success, -1 on a bad size, order, time, step or workspace. Either time direction
   is allowed. Empty systems advance their clock without touching arrays or callbacks. */
static inline int mk_sbdf_init(mk_sbdf_state *s, int n, int order, double t0, double h, double *work, size_t nw)
{
    const size_t need = mk_sbdf_work(n, order);
    if (!s || n < 0 || !isfinite(t0) || !isfinite(h) || h == 0) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2738) /* planted fault: accept higher orders for an empty system */
    if (order != 1 && order != 2) return -1;
#endif
    if (n > 0 && (!need || !work)) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2736) /* planted fault: accept a workspace one double short */
    if (nw < need) return -1;
#else
    if (nw < need && need - nw > 1) return -1;
#endif
    *s = (mk_sbdf_state){n, order, 0, t0, 0, h, work};
    return 0;
}

/* u contains the last accepted solution from this state. Return 0 for an accepted
   step, -1 for a bad argument, a clock that cannot advance, a nonfinite arithmetic
   result or a failed linear solve. On refusal u, t and the accepted history survive. */
static inline int mk_sbdf_step(mk_sbdf_state *s, void (*f)(double, const double *, double *, void *),
                               mk_sbdf_solve solve, void *ctx, double *u)
{
    if (!s || s->h == 0) return -1;
    const int n = s->n;
    const mk_dd clock = mk_dd_add_d((mk_dd){s->t, s->tc}, s->h);
    const double tnew = clock.hi, tcnew = clock.lo;
    if (!isfinite(tnew) || !isfinite(tcnew) || tnew == s->t) return -1;
    if (n > 0) {
        if (!u || !f || !solve) return -1;
        const uintptr_t au = (uintptr_t)u, aw = (uintptr_t)s->work;
        const size_t bytes = sizeof(double) * (size_t)n;
        if (au >= aw ? au - aw < sizeof(double) * mk_sbdf_work(n, s->order) : aw - au < bytes) return -1;
        double *rhs = s->work, *x = rhs + n;
        double *now = s->order == 2 ? x + n : rhs;
        double *old_u = s->order == 2 ? now + n : NULL;
        double *old_f = s->order == 2 ? old_u + n : NULL;
        const int second = s->order == 2 && s->history;
        double gamma = second ? (2.0 / 3.0) * s->h : s->h;
#if defined(MK_MUTATE) && MK_MUTATE == 2724
        if (!second) gamma *= 0.5; /* planted fault: half an implicit Euler step */
#elif defined(MK_MUTATE) && MK_MUTATE == 2725
        if (second) gamma = s->h; /* planted fault: Euler's shift in SBDF2 */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2730
        f(tnew, u, now, ctx); /* planted fault: explicit reaction at the new time */
#else
        f(s->t, u, now, ctx);
#endif
        for (int i = 0; i < n; i++) {
            double uterm = u[i], fterm = now[i];
            if (second) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 2726) /* planted fault: omit the change in the explicit reaction */
                fterm += now[i] - old_f[i];
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2727
                uterm += 0.5 * (u[i] - old_u[i]); /* planted fault: wrong history weight */
#else
                uterm += (u[i] - old_u[i]) / 3.0;
#endif
            }
            rhs[i] = uterm + gamma * fterm;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2732) /* planted fault: pass nonfinite input to the solver */
            if (!isfinite(rhs[i])) return -1;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2739
            x[i] = 0; /* planted fault: discard the initial guess */
#else
            x[i] = u[i];
#endif
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2731
        const int rc = solve(s->t, gamma, rhs, x, ctx); /* planted fault: assemble the operator at the old time */
#else
        const int rc = solve(tnew, gamma, rhs, x, ctx);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2735
        if (rc) { s->t = tnew; return -1; } /* planted fault: an unsuccessful solve advances the clock */
#elif defined(MK_MUTATE) && MK_MUTATE == 2733
        if (rc < 0) return -1; /* planted fault: accept an iteration limit */
#else
        if (rc) return -1;
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 2734) /* planted fault: commit a nonfinite result */
        for (int i = 0; i < n; i++) if (!isfinite(x[i])) return -1;
#endif
        if (s->order == 2) {
#if defined(MK_MUTATE) && MK_MUTATE == 2728
            memcpy(old_u, x, bytes); /* planted fault: save the new solution as its predecessor */
#else
            memcpy(old_u, u, bytes);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2729
            memcpy(old_f, rhs, bytes); /* planted fault: save the combined right-hand side as past reaction */
#else
            memcpy(old_f, now, bytes);
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 2737) /* planted fault: never leave the starter */
            s->history = 1;
#endif
        }
        memcpy(u, x, bytes);
    }
    s->t = tnew;
    s->tc = tcnew;
    return 0;
}
#endif
