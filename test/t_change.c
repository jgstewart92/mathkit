/* mk_change.h: known contrasts, two-sided probabilities and an irregularly sampled Gaussian process. */
#include "../include/mk_change.h"
#include "t.h"
#include <string.h>

static const mk_change_alarm *by_test(const mk_change_alarm *a, int n, mk_change_chart_test k)
{
    for (int i = 0; i < n; i++) if (a[i].test == k) return a + i;
    return NULL;
}

static int block(mk_change_params p, const double *t, const double *x, int rows, mk_change_alarm a[3])
{
    mk_change_chart s;
    if (mk_change_init(&s, &p)) return -1;
    for (int i = 0; i < rows; i++) {
        int n = mk_change_push(&s, t[i], x[i], a);
        if (n != 0 || i == rows-1) return i == rows-1 ? n : -1;
    }
    return -1;
}

int main(void)
{
    double work[12], pilot[] = {-1, 0, 1, 2, 999, NAN};
    CHECK(fabs(mk_change_scale(pilot, 6, work) - 1.482602218505602) < 2e-15 &&
          isnan(mk_change_scale(pilot + 5, 1, work)) && mk_change_scale(pilot, 1, work) == 0,
          "Gaussian MAD of a pilot with an outlier and a missing value; empty and unresolved scales");

    mk_change_params p = {.block=4, .sigma=1, .alpha=0.03};
    mk_change_alarm a[3];
    const double t[] = {0,1,2,3}, low[] = {-1.5,-3.5,-3.5,-1.5};
    int n = block(p, t, low, 4, a);
    CHECK(n == 1 && a[0].test == MK_CHANGE_CHART_LEVEL && fabs(a[0].statistic + 5) < 2e-14 &&
          fabs(a[0].p / (3*erfc(5/sqrt(2.0))) - 1) < 3e-14 && a[0].first == 0 && a[0].time == 3,
          "a falling level has z = -5, its three-test tail and the first and closing times");

    const double tm[] = {1e12,1e12+1,1e12+2,1e12+4,1e12+5};
    double line[] = {11,8.3,NAN,6.2,7.5};
    p.origin = 1e12, p.center = 7, p.slope = 0.5;
    n = block(p, tm, line, 5, a);
    const mk_change_alarm *e = by_test(a,n,MK_CHANGE_CHART_SLOPE);
    CHECK(n == 1 && e && fabs(e->statistic + 1.2*sqrt(17.0)) < 2e-14 && e->first == tm[0] && e->time == tm[4],
          "a falling slope against a sloping reference uses elapsed time across a missing row");

    p.origin = p.center = p.slope = 0;
    const double narrow[] = {0.01,-0.01,-0.01,0.01}, wide[] = {4,-4,-4,4};
    n = block(p, t, narrow, 4, a);
    int narrow_ok = n == 1 && a[0].test == MK_CHANGE_CHART_SPREAD &&
                    fabs(a[0].p / (-6*expm1(-0.0002)) - 1) < 1e-12;
    n = block(p, t, wide, 4, a);
    CHECK(narrow_ok && n == 1 && a[0].test == MK_CHANGE_CHART_SPREAD && fabs(a[0].p / (6*exp(-32)) - 1) < 1e-12,
          "narrower and wider readings use the two tails of chi-square with two degrees of freedom");

    const double near[] = {2.2,0.2,0.2,2.2};
    CHECK(block(p,t,near,4,a) == 0, "a raw two-sided probability of 0.0164 stays above the three-test alarm threshold");

    p.block = 3, p.tau = 1/log(2.0);
    const double tc[] = {0,1,3}, xc[] = {-4,-4,-4};
    n = block(p, tc, xc, 3, a);
    e = by_test(a,n,MK_CHANGE_CHART_LEVEL);
    CHECK(e && fabs(e->statistic + 4*sqrt(1.0 + 1.0/3 + 3.0/5)) < 2e-14 &&
          fabs(e->p / (3*erfc(-e->statistic/sqrt(2.0))) - 1) < 4e-14,
          "two unequal gaps whiten a constant offset at correlations 1/2 and 1/4");

    mk_change_chart s, saved;
    mk_change_init(&s,&p);
    mk_change_push(&s,1,0,a);
    memcpy(&saved,&s,sizeof s);
    memset(a,0x28,sizeof a);
    unsigned char old[sizeof a];
    memcpy(old,a,sizeof a);
    p.sigma = 0;
    int bad = mk_change_init(&s,&p) != -1 || mk_change_push(&s,1,0,a) != -1 ||
              mk_change_push(&s,2,INFINITY,a) != -1 || mk_change_push(&s,INFINITY,0,a) != -1;
    CHECK(!bad && !memcmp(&saved,&s,sizeof s) && !memcmp(old,a,sizeof a),
          "a zero reference scale, repeated time, infinity and invalid clock preserve the open block and outputs");

    return wrong;
}
