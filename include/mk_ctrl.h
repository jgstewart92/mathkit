/* Sampled feedback control. Gains use parallel form; time is in seconds.
   All state belongs to the caller. One PID sample takes no heap storage. */
#ifndef MK_CTRL_H
#define MK_CTRL_H
#include <math.h>
#include <string.h>
#include "mk_ctrl_system.h"
#include "mk_ctrl_freq.h"
#include "mk_ctrl_est.h"

typedef struct {
    double kp, ki, kd, tf; /* derivative transfer kd*s/(1+tf*s); tf=0 gives a backward difference */
    double beta, gamma;    /* the reference weights in P and D; the integrator always sees r-y */
} mk_ctrl_gains;

enum { MK_CTRL_CLAMP, MK_CTRL_BACKCALC };
typedef struct {
    double lo, hi;         /* output bounds; use -INFINITY, INFINITY for no bounds */
    double fall, rise;     /* nonnegative output units/s; INFINITY disables that rate limit */
    int antiwindup;
    double tracking_s;     /* positive for back-calculation; unused for clamping */
} mk_ctrl_limits;

typedef struct {
    mk_ctrl_gains gains;
    double out, integral, derivative, last_r, last_y;
    int sampled, automatic, retuned;
} mk_ctrl_pid;

static inline int mk_ctrl_gains_valid_(const mk_ctrl_gains *g)
{
    return g && isfinite(g->kp) && isfinite(g->ki) && isfinite(g->kd) &&
           isfinite(g->tf) && g->tf >= 0 && isfinite(g->beta) && isfinite(g->gamma);
}

/* Apply independent downward/upward rates and then the physical bounds. A
   tightened physical bound takes effect immediately. NAN means invalid input. */
static inline double mk_ctrl_limit(double wanted, double previous, double dt,
                                   double lo, double hi, double fall, double rise)
{
    if (!isfinite(wanted) || !isfinite(previous) || !(dt > 0) || !isfinite(dt) ||
        !(lo <= hi) || lo == HUGE_VAL || hi == -HUGE_VAL || !(fall >= 0) || !(rise >= 0)) return (double)NAN;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3747)
    wanted = fmax(previous - fall*dt, fmin(previous + rise*dt, wanted));
#endif
    return fmax(lo, fmin(hi, wanted));
}

/* The previous actuator output anchors the first rate limit. The first
   automatic sample uses P and feedforward, zero integral and zero derivative. */
static inline int mk_ctrl_pid_init(mk_ctrl_pid *s, const mk_ctrl_gains *g, double previous)
{
    if (!s || !mk_ctrl_gains_valid_(g) || !isfinite(previous)) return -1;
    mk_ctrl_pid fresh;
    memset(&fresh, 0, sizeof fresh);
    fresh.gains = *g;
    fresh.out = previous;
    memcpy(s, &fresh, sizeof fresh);
    return 0;
}

/* Replacing active gains holds the applied output for one sample, clears the
   derivative memory and balances the integral at the new reference/reading.
   Set the new physical limits in step. All refusals preserve the object. */
static inline int mk_ctrl_pid_retune(mk_ctrl_pid *s, const mk_ctrl_gains *g)
{
    if (!s || !mk_ctrl_gains_valid_(g)) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3746)
    if (s->sampled && (s->gains.kp != g->kp || s->gains.ki != g->ki ||
        s->gains.kd != g->kd || s->gains.tf != g->tf || s->gains.beta != g->beta ||
        s->gains.gamma != g->gamma)) s->retuned = 1;
#endif
    s->gains = *g;
    return 0;
}

/* Compute the output from the current integral, then update that integral
   for the next sample. Manual follows the requested command through the same
   limits. The first sample of either mode after a switch holds the applied command.
   Feedforward is in output units. Manual is read only in manual mode.
   Returns 0, or -1 on bad arguments or a nonfinite result, without committing. */
static inline int mk_ctrl_pid_step(mk_ctrl_pid *s, const mk_ctrl_limits *l, double dt,
                                   double r, double y, double ff, int automatic, double manual)
{
    if (!s || !l || !mk_ctrl_gains_valid_(&s->gains) || !isfinite(r) || !isfinite(y) ||
        !isfinite(ff) || !isfinite(dt) || !(dt > 0) || (automatic != 0 && automatic != 1) ||
        (!automatic && !isfinite(manual)) ||
        (l->antiwindup != MK_CTRL_CLAMP && l->antiwindup != MK_CTRL_BACKCALC) ||
        (l->antiwindup == MK_CTRL_BACKCALC && (!(l->tracking_s > 0) || !isfinite(l->tracking_s)))) return -1;
    const mk_ctrl_gains *g = &s->gains;
    int hold = s->sampled && (!s->automatic || s->retuned);
    int hand_to_manual = s->sampled && s->automatic && !automatic;
#if defined(MK_MUTATE) && MK_MUTATE == 3745
    hold = s->sampled && s->retuned;
    hand_to_manual = 0;
#endif
    double prop = g->kp * (g->beta*r - y);
#if defined(MK_MUTATE) && MK_MUTATE == 3740
    prop = g->kp * (r - y);
#endif
    double deriv = 0;
    if (s->sampled && !s->retuned && g->kd != 0) {
        double diff = g->gamma*(r - s->last_r) - (y - s->last_y);
        double den = g->tf + dt;
        if (!isfinite(den)) return -1;
        deriv = (g->tf/den)*s->derivative + g->kd*(diff/den);
#if defined(MK_MUTATE) && MK_MUTATE == 3741
        deriv = g->kd*(diff/dt);
#endif
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3742
    ff = 0;
#endif
    double bias = prop + deriv + ff;
    double raw = automatic ? bias+s->integral : manual;
    if ((automatic && hold) || hand_to_manual) raw = s->out;
    double u = mk_ctrl_limit(raw, s->out, dt, l->lo, l->hi, l->fall, l->rise);
    if (!isfinite(bias) || !isfinite(u)) return -1;
    double integral = s->integral;
    if (!automatic || hold) {
        integral = u-bias;
        raw = u; /* the integral now tracks the limited command */
    }
    /* During manual, tracking alone balances the state. The first automatic
       output is held; its integration still advances the next sample. */
    if (automatic) {
        double di = g->ki*(r-y)*dt;
#if defined(MK_MUTATE) && MK_MUTATE == 3748
        di = g->ki*(r-y);
#endif
        if (l->antiwindup == MK_CTRL_CLAMP) {
            /* A move back toward the admissible interval must always unwind. */
#if !(defined(MK_MUTATE) && MK_MUTATE == 3743)
            double upper = fmax(l->lo, fmin(l->hi, s->out + l->rise*dt));
            double lower = fmin(l->hi, fmax(l->lo, s->out - l->fall*dt));
            if ((raw >= upper && di > 0) || (raw <= lower && di < 0)) di = 0;
#endif
        } else if (u != raw) {
            /* Backward Euler on I' = ki*e + (u-v)/Tt with u held: the
               correction has bounded gain even when a step exceeds Tt. */
            double scale = fmax(dt, l->tracking_s);
            double a = dt/scale, b = l->tracking_s/scale;
#if defined(MK_MUTATE) && MK_MUTATE == 3744
            di *= b/(a+b);
#else
            di = (b/(a+b))*di + (a/(a+b))*(u-raw);
#endif
        }
        integral += di;
    }
#if !(defined(MK_MUTATE) && MK_MUTATE == 3749)
    if (!isfinite(integral)) return -1;
#endif
    s->out = u;
    s->integral = integral;
    s->derivative = deriv;
    s->last_r = r;
    s->last_y = y;
    s->sampled = 1;
    s->automatic = automatic;
    s->retuned = 0;
    return 0;
}
#endif
