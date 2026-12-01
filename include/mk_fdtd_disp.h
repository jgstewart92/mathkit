/* Passive dispersive dielectrics and good-conductor boundaries for mk_fdtd.
   Include this header and attach the models to an initialized grid before its
   first step. All three existing step calls advance their histories.

   Djordjevic et al. (2001), doi:10.1109/15.974647, p. 665, eqs. (3)-(5):
   a uniform density of Debye strengths in log relaxation rate integrates to
   log[(f_hi+i*f)/(f_lo+i*f)]. Midpoint quadrature gives positive discrete
   poles. Their common strength and eps_inf are fitted at the input frequency. */
#ifndef MK_FDTD_DISP_H
#define MK_FDTD_DISP_H

#include "mk_fdtd_ade.h"
#include "mk_fdtd_sibc.h"

static inline double mk_fdtd_ds_mid_(double log_lo, double spacing, size_t j)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2423
    return exp(log_lo + (double)j*spacing);
#else
    return exp(log_lo + ((double)j+0.5)*spacing);
#endif
}

/* Frequencies in Hz. At f_ref, eps_ref is the real relative permittivity;
   tan_delta includes the loss from sigma_dc (S/m). Set the grid's eps_r
   and sigma_e to the returned eps_inf and supplied sigma_dc for this medium.
   poles[0..count) and eps_inf must be disjoint; failure preserves both.
   The caller may set each pole's fraction to select cells before binding. */
static inline int mk_fdtd_ds_fit(double f_lo, double f_hi, double f_ref,
                                 double eps_ref, double tan_delta, double sigma_dc,
                                 mk_fdtd_pole *poles, size_t count, double *eps_inf)
{
    if (!poles || !eps_inf || !count || count > SIZE_MAX/sizeof *poles ||
        !mk_fdtd_positive_(f_lo) || !mk_fdtd_positive_(f_hi) ||
        !mk_fdtd_positive_(f_ref) || !mk_fdtd_positive_(eps_ref) ||
        !mk_fdtd_passive_(tan_delta) || !mk_fdtd_passive_(sigma_dc)) return 0;
#if !defined(MK_MUTATE) || MK_MUTATE != 2422
    if (!(f_hi > f_lo)) return 0;
#endif
    const double inv_two_pi = 0.15915494309189533577;
    double dc_loss = (sigma_dc / f_ref) * (inv_two_pi / MK_FDTD_EPS0);
#if defined(MK_MUTATE) && MK_MUTATE == 2419
    dc_loss = 0.0;
#endif
    double loss = eps_ref*tan_delta - dc_loss;
    if (!mk_fdtd_passive_(loss)) return 0;
    double log_lo = log(f_lo);
    double width = (f_hi-f_lo)/f_lo;
    double span = isfinite(width) ? log1p(width) : log(f_hi)-log_lo;
    double spacing = span/(double)count;
    double real_sum = 0.0, loss_sum = 0.0;
    for (size_t j = 0; j < count; ++j) {
        double fp = mk_fdtd_ds_mid_(log_lo,spacing,j);
        if (!mk_fdtd_positive_(inv_two_pi/fp)) return 0;
        double x = fmin(fp,f_ref)/fmax(fp,f_ref);
        double denom = 1.0+x*x;
        real_sum += (f_ref <= fp ? 1.0 : x*x)/denom;
        loss_sum += x/denom;
    }
    if (!(loss_sum > 0.0)) return 0;
    double strength = loss/loss_sum;
    double high = eps_ref - strength*real_sum;
    if (!mk_fdtd_passive_(strength) || !mk_fdtd_positive_(high)) return 0;
    for (size_t j = 0; j < count; ++j) {
        double fp = mk_fdtd_ds_mid_(log_lo,spacing,j);
        double tau = inv_two_pi/fp;
#if defined(MK_MUTATE) && MK_MUTATE == 2420
        tau *= 2.0;
#endif
        poles[j] = (mk_fdtd_pole){.kind=MK_FDTD_DEBYE,.delta_eps=strength,.tau=tau};
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2421
    high = eps_ref;
#endif
    *eps_inf = high;
    return 1;
}

#endif
