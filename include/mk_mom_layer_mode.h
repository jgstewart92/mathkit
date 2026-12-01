/* PEC-capped, nonmagnetic dielectric stack, exp(+i omega t). Each transverse
   box harmonic separates into TE and TM transmission lines. Writing E_t=i v,
   the source-free transfer of (v,H_t) over h is [cos(qh), -a sin(qh)/q;
   b sin(qh)/q, cos(qh)], q^2=ab. A tangential current jumps H_t. A normal
   current drives v' and contributes its local displacement field to E_z.
   The Wronskian of the two PEC solutions gives all Galerkin integrals. */
#ifndef MK_MOM_LAYER_MODE_H
#define MK_MOM_LAYER_MODE_H

#include <complex.h>
#include <float.h>
#include <limits.h>
#include <stddef.h>
#include <stdint.h>
#include "mk_root.h"

#define MK_MLM_C_ 299792458.0
#define MK_MLM_MU_ 1.25663706212e-6
#define MK_MLM_ETA_ (MK_MLM_MU_ * MK_MLM_C_)
#define MK_MLM_TAU_ 6.28318530717958647692528676655900577

/* Complex entries in the caller's scratch buffer, or zero for a bad shape. */
static inline size_t mk_mom_layer_mode_work(int n)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2461
    if (n == 0) return 1;
#endif
    if (n < 1 || n > INT_MAX/2) return 0;
    size_t k = (size_t)n, q = 2*k-1;
    if (q > SIZE_MAX/sizeof(double complex)/q ||
        k > (SIZE_MAX/sizeof(double complex)-4)/14) return 0;
    return 14*k+4;
}

static inline int mk_mlm_finite_(double complex v)
{
    return isfinite(creal(v)) && isfinite(cimag(v));
}

typedef struct {
    double complex a, b, q2, c, s, d;
    double decay;
} mk_mlm_slab_;

static inline int mk_mlm_transfer_(double h, double complex er, double complex w, double kt,
                                  int tm, mk_mlm_slab_ *m)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2462
    er = creal(er);
#endif
    if (!(h > 0) || !isfinite(h) || !mk_mlm_finite_(er) || er == 0)
        return 0;
    double complex k0 = w/MK_MLM_C_, wm = w*MK_MLM_MU_;
    double complex we = (k0/MK_MLM_ETA_)*er;
    m->q2 = (k0*k0)*er - kt*kt;
#if defined(MK_MUTATE) && MK_MUTATE == 2450
    m->q2 += 0.25*kt*kt;
#endif
    m->a = tm ? m->q2/we : wm;
    m->b = tm ? we : m->q2/wm;
#if defined(MK_MUTATE) && MK_MUTATE == 2451
    if (tm) m->a *= 1.125;
#endif
    double complex q = csqrt(m->q2), x = q*h;
    if (!mk_mlm_finite_(x) || !mk_mlm_finite_(m->a) || !mk_mlm_finite_(m->b)) return 0;
    double u = creal(x), v = cimag(x), d = fabs(v);
    double decay = exp(-d);
    m->decay = decay;
    if (cabs(x) < 0.02) {
        double complex z = x*x;
        m->c = decay*(1.0 + z*(-0.5 + z*(1.0/24.0 + z*(-1.0/720.0 + z/40320.0))));
        m->s = (decay*h)*(1.0 + z*(-1.0/6.0 + z*(1.0/120.0 + z*(-1.0/5040.0 + z/362880.0))));
        m->d = (decay*h*h)*(0.5 + z*(-1.0/24.0 + z*(1.0/720.0 + z*(-1.0/40320.0 + z/3628800.0))));
#if defined(MK_MUTATE) && MK_MUTATE == 2452
        m->s *= 0.875;
#endif
    } else {
        double ch = 0.5*(1.0+decay*decay);
        double sh = copysign(-0.5*expm1(-2.0*d), v);
#if defined(MK_MUTATE) && MK_MUTATE == 2453
        sh *= 0.875;
#endif
        m->c = cos(u)*ch - (double complex)I*(sin(u)*sh);
        m->s = (sin(u)*ch + (double complex)I*(cos(u)*sh))/q;
        m->d = (decay-m->c)/m->q2;
    }
    return 1;
}

static inline double mk_mlm_normalize_(double complex *v, double complex *h)
{
    if (!mk_mlm_finite_(*v) || !mk_mlm_finite_(*h)) return 0;
    double norm = fmax(cabs(*v)/MK_MLM_ETA_, cabs(*h));
    if (norm > 0 && isfinite(norm)) { *v /= norm; *h /= norm; }
    return norm;
}

/* Row/column order: internal interface sheets, then uniform normal currents
   in successive layers. Tangential TM shape = grad(psi)/kt, TE shape =
   z cross grad(phi)/kt; normal shape = psi. Entries give -E_t or -integral
   E_z dz per current projection. h in m, kt in rad/m, hz in Hz. A passive
   relative permittivity has Im(er)<=0. g holds (2*n-1)^2 complex entries.
   Zero means an invalid input, a pole or an unresolvable numerical result. */
static inline int mk_mom_layer_mode(int n, const double *h, const double complex *er,
                                   double hz, double kt, int tm, double complex *g,
                                   double complex *work)
{
    if (!mk_mom_layer_mode_work(n) || !h || !er || !g || !work ||
        !(hz > 0 && kt > 0) || !isfinite(hz) || !isfinite(kt) || (tm != 0 && tm != 1))
        return 0;
    size_t count = (size_t)n, q = 2*count-1;
    double complex *lv = work, *lh = lv+count+1, *rv = lh+count+1, *rh = rv+count+1;
    double complex *a = rh+count+1, *b = a+count, *c = b+count, *s = c+count;
    double complex *d = s+count, *decay = d+count, *k2 = decay+count;
    double complex *left = k2+count, *right = left+count, *gap = right+count;
    double w = MK_MLM_TAU_*hz, terminal_scale = 0;
    lv[0] = 0; lh[0] = 1;
    for (int l = 0; l < n; ++l) {
        mk_mlm_slab_ m;
        if (cimag(er[l]) > 0 || !mk_mlm_transfer_(h[l], er[l], w, kt, tm, &m)) return 0;
        a[l] = m.a; b[l] = m.b; c[l] = m.c; s[l] = m.s; d[l] = m.d;
        decay[l] = m.decay; k2[l] = m.q2;
        lv[l+1] = m.c*lv[l] - m.a*m.s*lh[l];
        lh[l+1] = m.b*m.s*lv[l] + m.c*lh[l];
        double norm = mk_mlm_normalize_(&lv[l+1], &lh[l+1]);
        if (!(norm > 0) || !isfinite(norm)) return 0;
        left[l] = tm ? (kt/m.b)*(m.b*m.d*lv[l] + m.s*lh[l])/norm : 0;
        if (l == n-1) {
            double slope = w*MK_MLM_MU_;
            if (tm) slope += kt*(kt/cabs(m.b));
            double aq = sqrt(cabs(m.q2));
            terminal_scale = slope*(aq*h[l] > 1.0 ? 1.0/aq : h[l]);
        }
    }
    if (cabs(lv[n]) <= 16*DBL_EPSILON*terminal_scale*cabs(lh[n])) {
#if defined(MK_MUTATE) && MK_MUTATE == 2463
        return 1;
#else
        return 0;
#endif
    }
    rv[n] = 0; rh[n] = 1;
    for (size_t k = 0; k < q*q; ++k) g[k] = 0;
    for (int l = n-1; l >= 0; --l) {
        rv[l] = c[l]*rv[l+1] + a[l]*s[l]*rh[l+1];
        rh[l] = -b[l]*s[l]*rv[l+1] + c[l]*rh[l+1];
        double norm = mk_mlm_normalize_(&rv[l], &rh[l]);
        if (!(norm > 0) || !isfinite(norm)) return 0;
        gap[l] = decay[l]/norm;
        if (!tm) continue;
        double complex charge = kt/b[l], cross = lv[l]*rh[l]-lh[l]*rv[l];
        if (cross == 0) return 0;
        right[l] = charge*(-b[l]*d[l]*rv[l+1] + s[l]*rh[l+1])/norm;
        double len = h[l];
        double complex z = k2[l]*len*len;
        if (n > 1 && cabs(k2[l]) <= 0.5*kt*kt) {
            /* Twice the ordered integrals of sin/q times cos, and sin/q
               times sin/q. Their series are regular through q=0. */
            double complex u, v;
            if (cabs(z) <= 0.25) {
                u = 1.0/3.0; v = 1.0/12.0;
                double complex uterm = u, vterm = v;
                for (int j = 1; j <= 7; ++j) {
                    double m = 2.0*j;
                    uterm *= -z/(m*(m+3));
                    vterm *= -z*(m+2)/(m*(m+3)*(m+4));
                    u += uterm; v += vterm;
                }
                u *= decay[l]*len*len*len;
                v *= decay[l]*len*len*len*len;
            } else {
                u = (s[l]-len*c[l])/k2[l];
                v = (2.0*d[l]-len*s[l])/k2[l];
#if defined(MK_MUTATE) && MK_MUTATE == 2464
                u *= 0.8;
#endif
            }
            double complex pair = len*s[l]*lh[l]*rh[l+1]
                + u*b[l]*(lv[l]*rh[l+1] - lh[l]*rv[l+1])
                - v*b[l]*b[l]*lv[l]*rv[l+1];
            size_t k = count-1+(size_t)l;
            g[k*q+k] = (double complex)I*(charge*charge*pair/(cross*norm)-len/b[l]);
#if defined(MK_MUTATE) && MK_MUTATE == 2454
            g[k*q+k] += (double complex)I*(len/b[l]);
#endif
        }
    }
    for (int i = 1; i < n; ++i) {
        double complex cross = lv[i]*rh[i]-lh[i]*rv[i];
        if (cross == 0) return 0;
        double complex factor = (double complex)I/cross;
        size_t si = (size_t)i-1, vi = count-1+si;
        for (int j = i; j < n; ++j) {
            size_t sj = (size_t)j-1, vj = count+(size_t)j-1;
            g[si*q+sj] = g[sj*q+si] = (lv[i]*rv[j])*factor;
            if (tm) {
                g[vi*q+sj] = g[sj*q+vi] = (left[i-1]*rv[j])*factor;
                g[si*q+vj] = g[vj*q+si] = (lv[i]*right[j])*factor;
                g[vi*q+vj] = g[vj*q+vi] = (left[i-1]*right[j])*factor;
#if defined(MK_MUTATE) && MK_MUTATE == 2455
                g[vi*q+sj] = g[sj*q+vi] = -g[vi*q+sj];
#endif
            }
            factor *= gap[j];
#if defined(MK_MUTATE) && MK_MUTATE == 2456
            factor *= 0.75;
#endif
        }
    }
    if (tm) for (int l = 0; l < n; ++l) {
        if (n > 1 && cabs(k2[l]) <= 0.5*kt*kt) continue;
        /* Shift H by its constant particular solution. This form retains the
           magnetic contribution when dielectric and normal-current fields cancel. */
        double complex ends = 0;
        size_t lo = (size_t)l, hi = lo;
        if (l) { --lo; ends += g[lo*q+lo]; }
        if (l+1 < n) ends += g[hi*q+hi];
        if (l && l+1 < n) ends -= 2.0*g[lo*q+hi];
        double complex shift = -kt/k2[l];
        size_t k = count-1+(size_t)l;
        g[k*q+k] = shift*shift*ends - (double complex)I*((w*MK_MLM_MU_)*h[l])/k2[l];
#if defined(MK_MUTATE) && MK_MUTATE == 2457
        g[k*q+k] = shift*shift*ends;
#endif
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2460
    if (!tm) g[(count-1)*q+count-1] = (double complex)I;
#endif
    for (size_t k = 0; k < q*q; ++k) if (!mk_mlm_finite_(g[k])) return 0;
    return 1;
}

typedef struct { int n, tm; const double *h, *er; double kt; } mk_mlm_pole_;

static inline int mk_mlm_advance_(double len, double complex er, double complex hz,
                                 double kt, int tm, double complex *v, double complex *h)
{
    mk_mlm_slab_ m;
    if (!mk_mlm_transfer_(len, er, MK_MLM_TAU_*hz, kt, tm, &m)) return 0;
    double complex next = m.c*(*v)-m.a*m.s*(*h);
    *h = m.b*m.s*(*v)+m.c*(*h); *v = next;
    double norm = mk_mlm_normalize_(v, h);
    return norm > 0 && isfinite(norm);
}

/* Dimensionless upper-wall E_t residual after firing a unit H_t from the
   lower PEC wall. Positive real rescaling protects deep evanescent stacks;
   its zeros are the Green function poles, including complex frequencies in
   lossy material. Supply er evaluated at hz for a dispersive stack. */
static inline int mk_mom_layer_residual(int n, const double *h, const double complex *er,
                                       double complex hz, double kt, int tm,
                                       double complex *residual)
{
    if (!mk_mom_layer_mode_work(n) || !h || !er || !residual ||
        !(creal(hz) > 0 && kt > 0) || !isfinite(kt) || !mk_mlm_finite_(hz) ||
        (tm != 0 && tm != 1)) return 0;
    double complex v = 0, field = 1;
    for (int l = 0; l < n; ++l)
        if (!mk_mlm_advance_(h[l], er[l], hz, kt, tm, &v, &field)) return 0;
    *residual = v/MK_MLM_ETA_;
#if defined(MK_MUTATE) && MK_MUTATE == 2459
    *residual += 0.05;
#endif
    return 1;
}

/* Refine a nearby simple complex pole of a frequency-independent stack.
   radius_hz limits the distance from seed_hz. Failure leaves *hz untouched.
   With exp(+i omega t), positive Im(hz) describes temporal decay. */
static inline int mk_mom_layer_complex_pole(int n, const double *h, const double complex *er,
                                           double kt, int tm, double complex seed_hz,
                                           double radius_hz, double complex *hz)
{
    if (!mk_mom_layer_mode_work(n) || !h || !er || !hz || !(kt > 0 && radius_hz > 0) ||
        !isfinite(kt) || !isfinite(radius_hz) || !mk_mlm_finite_(seed_hz) ||
        !(creal(seed_hz) > 0) || (tm != 0 && tm != 1)) return 0;
    double complex f = seed_hz;
    for (int it = 0; it < 48; ++it) {
        double complex v = 0, field = 1, dv = 0, dh = 0;
        for (int l = 0; l < n; ++l) {
            mk_mlm_slab_ m;
            double len = h[l];
            if (cimag(er[l]) > 0 || !mk_mlm_transfer_(len,er[l],MK_MLM_TAU_*f,kt,tm,&m))
                return 0;
            /* D=f*d/df. Differentiate the physical transfer, then scale its
               columns and their derivatives by the same positive factor. */
            double complex k0 = (MK_MLM_TAU_/MK_MLM_C_)*f;
            double complex dk = 2.0*k0*k0*er[l], z = m.q2*len*len;
            double complex da = tm ? dk/m.b-m.a : m.a;
            double complex db = tm ? m.b : dk/m.a-m.b;
            double complex dcos = -0.5*len*m.s*dk, dsin;
            if (cabs(z) < 0.0004) {
                double complex factor = 1.0/3.0+z*(-1.0/30.0+z*(1.0/840.0-z/45360.0));
                dsin = (-0.5*m.decay*len*len*len)*dk*factor;
            } else dsin = 0.5*(len*m.c-m.s)*dk/m.q2;
            double complex v1 = m.c*v-m.a*m.s*field;
            double complex h1 = m.b*m.s*v+m.c*field;
            double complex dv1 = m.c*dv-m.a*m.s*dh+dcos*v-(da*m.s+m.a*dsin)*field;
            double complex dh1 = m.b*m.s*dv+m.c*dh+(db*m.s+m.b*dsin)*v+dcos*field;
            double scale = mk_mlm_normalize_(&v1,&h1);
            if (!(scale > 0) || !isfinite(scale)) return 0;
            v = v1; field = h1; dv = dv1/scale; dh = dh1/scale;
        }
        if (dv == 0 || !mk_mlm_finite_(dv)) return 0;
        double complex correction = v/dv;
        double tol = 32.0*(1.0+n)*DBL_EPSILON;
        if (cabs(correction) <= tol && cabs(v)/MK_MLM_ETA_ <= tol) {
            *hz = f;
#if defined(MK_MUTATE) && MK_MUTATE == 2465
            *hz = creal(f);
#endif
            return 1;
        }
        f -= f*correction;
        if (!mk_mlm_finite_(f) || !(creal(f) > 0)) return 0;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2466)
        if (cabs(f-seed_hz) > radius_hz) return 0;
#endif
    }
    return 0;
}

static inline double mk_mlm_det_(double hz, void *arg)
{
    const mk_mlm_pole_ *p = (const mk_mlm_pole_ *)arg;
    double complex v = 0, h = 1;
    for (int l = 0; l < p->n; ++l)
        if (!mk_mlm_advance_(p->h[l], p->er[l], hz, p->kt, p->tm, &v, &h))
            return (double)NAN;
    return creal(v);
}

/* One isolated real PEC-cavity pole in a sign-changing frequency bracket.
   Positive real, frequency-independent relative permittivities. For a box,
   kt=hypot(m*pi/width,n*pi/depth), with both indices positive for TM, or
   at least one positive for TE. A TM harmonic includes its zero axial order. */
static inline int mk_mom_layer_pole(int n, const double *h, const double *er, double kt,
                                   int tm, double low_hz, double high_hz, double *hz)
{
    if (!mk_mom_layer_mode_work(n) || !h || !er || !hz || !(kt > 0) || !isfinite(kt) ||
        !(low_hz > 0 && high_hz > low_hz) || !isfinite(high_hz) || (tm != 0 && tm != 1))
        return 0;
    for (int l = 0; l < n; ++l) if (!(er[l] > 0) || !isfinite(er[l])) return 0;
    mk_mlm_pole_ p = {n, tm, h, er, kt};
    mk_root_out out;
    if (mk_root_brent(mk_mlm_det_, &p, low_hz, high_hz, NULL, &out) != 0) return 0;
    *hz = out.x;
#if defined(MK_MUTATE) && MK_MUTATE == 2458
    *hz *= 1.02;
#endif
    return 1;
}
#endif
