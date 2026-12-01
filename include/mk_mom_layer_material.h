/* Evaluate the continuous-time dielectrics from mk_fdtd_disp at a frequency.
   exp(+i omega t): substitute d/dt=i omega in the polarization ODEs.
   For a thick good conductor, solving the decaying normal diffusion mode
   gives E/K=(1+i)*sqrt(pi*f*mu/sigma) ohms/square. */
#ifndef MK_MOM_LAYER_MATERIAL_H
#define MK_MOM_LAYER_MATERIAL_H
#include "mk_fdtd_disp.h"
#include "mk_net.h"

/* Hz, relative high-frequency permittivity, DC conductivity in S/m, and
   zero or more polarization poles. For a pole with fractions the caller
   supplies an in-bounds material site. A uniform layer uses NULL fractions.
   Returns the complex relative permittivity, or NaN on invalid data/a pole. */
static inline double complex mk_mom_layer_epsilon(double hz,double eps_inf,double sigma,
                                        const mk_fdtd_pole *p,int count,size_t site)
{
    double w=6.28318530717958647693*hz;
    if (!mk_fdtd_positive_(w) || !mk_fdtd_positive_(eps_inf) ||
        !mk_fdtd_passive_(sigma) || count<0 || (count && !p)) return (double)NAN;
    double complex er=mk_net_value_(eps_inf,-(sigma/w)/MK_FDTD_EPS0);
#if defined(MK_MUTATE) && MK_MUTATE == 2511
    er=eps_inf;
#endif
    for (int i=0;i<count;++i) {
        double f=p[i].fraction?p[i].fraction[site]:1.0;
        if (!(f>=0.0 && f<=1.0)) return (double)NAN;
        if (f==0.0) continue;
        double complex v;
        if (p[i].kind==MK_FDTD_DEBYE) {
            if (!mk_fdtd_positive_(p[i].tau) || !mk_fdtd_passive_(p[i].delta_eps)) return (double)NAN;
            double wt=w*p[i].tau;
#if defined(MK_MUTATE) && MK_MUTATE == 2512
            wt*=2.0;
#endif
            v=p[i].delta_eps/mk_net_value_(1.0,wt);
        } else {
            int lorentz=p[i].kind==MK_FDTD_LORENTZ;
            if ((!lorentz && p[i].kind!=MK_FDTD_DRUDE) || !mk_fdtd_positive_(p[i].omega) ||
                !mk_fdtd_passive_(p[i].gamma) || (lorentz && !mk_fdtd_passive_(p[i].delta_eps))) return (double)NAN;
#if !defined(MK_MUTATE) || MK_MUTATE != 2510
            if (lorentz && p[i].delta_eps==0.0) continue;
#endif
            double scale=fmax(w,fmax(p[i].omega,p[i].gamma));
            double u=w/scale, r=p[i].omega/scale;
            double complex den=mk_net_value_(lorentz?(r-u)*(r+u):-u*u,(p[i].gamma/scale)*u);
#if defined(MK_MUTATE) && MK_MUTATE == 2513
            if (lorentz) den+=r*r;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2514
            if (!lorentz) den=conj(den);
#endif
            if (den==0.0) {
#if defined(MK_MUTATE) && MK_MUTATE == 2506
                return eps_inf;
#else
                return (double)NAN;
#endif
            }
            v=(lorentz?p[i].delta_eps:1.0)*(r*r)/den;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2503
        er+=f*conj(v);
#else
        er+=f*v;
#endif
    }
    return mk_net_finite_(er)?er:(double)NAN;
}

static inline double complex mk_mom_layer_good_conductor(double hz,double sigma,double mu_r)
{
    if (!mk_fdtd_positive_(hz) || !mk_fdtd_positive_(sigma) || !mk_fdtd_positive_(mu_r)) return (double)NAN;
    double r=sqrt(3.14159265358979323846*MK_FDTD_MU0)*sqrt(hz)*(sqrt(mu_r)/sqrt(sigma));
#if defined(MK_MUTATE) && MK_MUTATE == 2504
    return mk_net_value_(r,-r);
#else
    return isfinite(r)?mk_net_value_(r,r):(double)NAN;
#endif
}
#endif
