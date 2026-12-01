/* Wall-port calibration, exp(+i omega t). For identical lumped shunts P and
   a uniform line T, the two standards are A=P T P and B=P T^2 P. Therefore
   A B^-1 A=P^2 and its lower-left entry is twice the admittance of one end.
   Rautio, A De-Embedding Algorithm for Electromagnetics (1991), pp. 283–285,
   doi:10.1002/mmce.4570010306. All terminal currents point into the device. */
#ifndef MK_MOM_LAYER_PORT_H
#define MK_MOM_LAYER_PORT_H
#if defined(__GNUC__) && !defined(__clang__)
/* GCC can flag the unused wave coefficients in a Z/Y/ABCD-only conversion. */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#endif
#include "mk_net.h"
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif
#include "mk_zlin.h"

/* Supply 2-by-2 Z matrices (ohms) from uniform lines of length L and 2L
   with the same cross section, port and cell size. Return the shunt in S and
   max(|M00-1|, |M11-1|, |M01|/scale_ohm) for the pure-shunt assumption.
   Choose L so the discontinuities do not interact. This residual cannot
   distinguish an ideal impedance transformer. Success is 1. */
static inline int mk_mom_layer_calibrate(const double complex *through,const double complex *twice,
        double scale_ohm,double complex *shunt,double *residual)
{
    if (!through || !twice || !shunt || !residual || !(scale_ohm>0.0) || !isfinite(scale_ohm)) return 0;
    mk_net_basis z={MK_NET_Z,MK_NET_POWER,NULL}, t={MK_NET_ABCD,MK_NET_POWER,NULL};
    double complex a[4],b[4],x[4],m[4];
    int piv[2];
    if (mk_net_convert(2,z,through,t,a) || mk_net_convert(2,z,twice,t,b)) {
#if defined(MK_MUTATE) && MK_MUTATE == 2507
        *shunt=0.0; *residual=0.0; return 1;
#else
        return 0;
#endif
    }
    memcpy(x,a,sizeof x);
    if (mk_zlu(b,2,piv) || mk_zlu_solve(b,2,piv,x,2)) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 2508
    memcpy(m,x,sizeof m);
#else
    if (mk_net_cascade(2,a,x,m)) return 0;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2500
    *shunt=m[2];
#else
    *shunt=0.5*m[2];
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2501
    *residual=cabs(m[0]-1.0);
#else
    *residual=fmax(cabs(m[1])/scale_ohm,fmax(cabs(m[0]-1.0),cabs(m[3]-1.0)));
#endif
    return 1;
}

/* Remove a separately calibrated shunt at each terminal, in siemens. The
   input and corrected Z are in ohms, S uses the given power-wave references.
   On success (1) z can replace measured. z and s must be disjoint. */
static inline int mk_mom_layer_deembed(int n,const double complex *measured,
        const double complex *shunt,const double complex *ref,double complex *z,double complex *s)
{
    if (!mk_net_size_(n) || !measured || !shunt || !ref || !z || !s) return 0;
    double complex *y=malloc((size_t)n*n*sizeof *y);
    if (!y) return 0;
    mk_net_basis az={MK_NET_Z,MK_NET_POWER,NULL},ay={MK_NET_Y,MK_NET_POWER,NULL};
    mk_net_basis as={MK_NET_S,MK_NET_POWER,ref};
    int ok=!mk_net_convert(n,az,measured,ay,y);
    if (ok) {
        for (int i=0;i<n;++i) {
#if defined(MK_MUTATE) && MK_MUTATE == 2502
            y[i*n+i]+=shunt[i];
#else
            y[i*n+i]-=shunt[i];
#endif
        }
        ok=!mk_net_convert(n,ay,y,as,s) && !mk_net_convert(n,ay,y,az,z);
    }
    free(y);
    return ok;
}
#endif
