/* Plant parameters, gains and sample grids in these checks are MADE UP. */
#include "../include/mk_ctrl.h"
#include "t.h"
#include <float.h>
#include <string.h>

static mk_ctrl_limits free_output(void)
{
    return (mk_ctrl_limits){-INFINITY, INFINITY, INFINITY, INFINITY, MK_CTRL_CLAMP, 0};
}

int main(void)
{
    mk_ctrl_limits l = free_output();
    mk_ctrl_gains g = {2, 0, 0, 0, 0.25, 0};
    mk_ctrl_pid s;
    int rc = mk_ctrl_pid_init(&s, &g, 0);
    rc |= mk_ctrl_pid_step(&s, &l, 0.1, 4, 0.5, 0, 1, NAN);
    CHECK(!rc && s.out == 1, "reference weight multiplies only the proportional set point");
    rc = mk_ctrl_pid_step(&s, &l, 0.1, 4, 0.5, 3, 1, NAN);
    CHECK(!rc && s.out == 4, "feedforward adds directly in actuator units");

    g = (mk_ctrl_gains){0, 0, 2, 0.5, 1, 0.5};
    rc = mk_ctrl_pid_init(&s, &g, 0);
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 0, 0, 0, 1, 0);
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 2, 3, 0, 1, 0);
    double first = s.out;
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 2, 3, 0, 1, 0);
    CHECK(!rc && first == -4 && s.out == -2, "filtered derivative of the weighted reference minus the reading");

    /* P control of y[k+1] = a*y[k] + (1-a)*u[k] has a geometric step. */
    const double a = 0.875, kp = 2, pole = a-(1-a)*kp;
    g = (mk_ctrl_gains){kp, 0, 0, 0, 1, 0};
    rc = mk_ctrl_pid_init(&s, &g, 0);
    double y = 0, worst = 0;
    for (int k = 1; k <= 64; ++k) {
        rc |= mk_ctrl_pid_step(&s, &l, 0.125, 1, y, 0.5, 1, 0);
        y = a*y + (1-a)*s.out;
        worst = fmax(worst, fabs(y-(kp+0.5)/(1+kp)*(1-pow(pole, k))));
    }
    CHECK(!rc && worst < 6*DBL_EPSILON, "64 closed-loop samples agree with the geometric step solution");

    g = (mk_ctrl_gains){2, 1, 0, 0, 1, 0};
    l.lo = -1; l.hi = 1;
    rc = mk_ctrl_pid_init(&s, &g, 0);
    for (int k = 0; k < 400; ++k)
        rc |= mk_ctrl_pid_step(&s, &l, 0.25, 4, 0, 0, 1, 0);
    double at_stop = s.integral;
    rc |= mk_ctrl_pid_step(&s, &l, 0.25, -0.25, 0, 0, 1, 0);
    CHECK(!rc && at_stop == 0 && s.out == -0.5 && s.integral == -0.0625,
          "conditional integration recovers on the first sample after 100 s at the upper stop");

    l.antiwindup = MK_CTRL_BACKCALC; l.tracking_s = 0.25;
    rc = mk_ctrl_pid_init(&s, &g, 0);
    for (int k = 0; k < 100; ++k)
        rc |= mk_ctrl_pid_step(&s, &l, 0.5, 4, 0, 0, 1, 0);
    /* At the stop, I = u-kp*e+Tt*ki*e. Release to the matching unsaturated bias. */
    at_stop = s.integral;
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 0, 0, 6, 1, 0);
    CHECK(!rc && fabs(at_stop+6) < 1e-14 && fabs(s.out) < 1e-14,
          "back-calculation reaches the tracking equilibrium even when a step exceeds tracking time");

    l = free_output();
    g = (mk_ctrl_gains){2, 0.5, 1, 0.5, 1, 0};
    rc = mk_ctrl_pid_init(&s, &g, 0);
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 2, 1, 0, 0, 5);
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 4, 2, -3, 1, NAN);
    first = s.out;
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 4, 2, -3, 1, NAN);
    CHECK(!rc && first == 5 && s.out == 6, "manual handover holds the applied command then resumes integral and derivative action");
    first = s.out;
    g.kp = -3; g.beta = 0.25; g.kd = 2;
    rc |= mk_ctrl_pid_retune(&s, &g);
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 7, -1, 2, 1, NAN);
    double after = s.out;
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 7, -1, 2, 1, NAN);
    CHECK(!rc && after == first && s.out == first+2, "changing active gains holds the actuator and rebalances the integral");

    first = s.out;
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 7, -1, 2, 0, -9);
    after = s.out;
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 7, -1, 2, 0, -9);
    CHECK(!rc && after == first && s.out == -9, "automatic to manual hands over the applied command before following the manual request");

    l = (mk_ctrl_limits){0, 5, 1, 3, MK_CTRL_CLAMP, 0};
    g = (mk_ctrl_gains){0};
    rc = mk_ctrl_pid_init(&s, &g, 0);
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 0, 0, 0, 0, 10);
    first = s.out;
    rc |= mk_ctrl_pid_step(&s, &l, 0.5, 0, 0, 0, 0, -10);
    after = s.out;
    l.lo = 3;
    rc |= mk_ctrl_pid_step(&s, &l, 0.125, 0, 0, 0, 0, -10);
    CHECK(!rc && first == 1.5 && after == 1 && s.out == 3,
          "both slew rates act in manual and a tightened physical bound takes precedence");

    l = free_output();
    g = (mk_ctrl_gains){0, 2, 0, 0, 1, 0};
    rc = mk_ctrl_pid_init(&s, &g, 0);
    rc |= mk_ctrl_pid_step(&s, &l, 0.25, 1, 0, 0, 1, 0);
    first = s.integral;
    rc |= mk_ctrl_pid_step(&s, &l, 0.125, -1, 0, 0, 1, 0);
    CHECK(!rc && first == 0.5 && s.out == first && s.integral == 0.25,
          "integral advances with the actual interval and is used on the next sample");
    g.ki = DBL_MAX;
    rc = mk_ctrl_pid_init(&s, &g, 1);
    unsigned char saved[sizeof s];
    memcpy(saved, &s, sizeof s);
    int bad = mk_ctrl_pid_step(&s, &l, 2, 2, 0, 0, 1, 0);
    l.rise = NAN;
    int invalid = mk_ctrl_pid_step(&s, &l, 1, 1, 0, 0, 1, 0);
    CHECK(!rc && bad == -1 && invalid == -1 && !memcmp(saved, &s, sizeof s),
          "an overflowing update and invalid actuator limits preserve every state byte");
    return wrong;
}
