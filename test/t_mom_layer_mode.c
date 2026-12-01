#include "../include/mk_mom_layer_mode.h"
#include "t.h"

static const double c0 = 299792458.0, mu0 = 1.25663706212e-6;

static void bound(const char *label, double x, double limit)
{
    CHECK(isfinite(x) && x <= limit, "%s: %.12g <= %.4g", label, x, limit);
}

/* Direct initial-value shooting, integrating both components of Maxwell's
   equations with the forcing still present. Used only for modest thickness. */
static double complex shoot(int n, const double *h, const double complex *er,
                            double hz, double kt, int tm, int source,
                            double complex initial_h, double complex *tested)
{
    double w = 2*T_PI*hz, k0 = w/c0;
    double complex v = 0, field = initial_h;
    for (int l = 0; l < n; ++l) {
        double complex we = er[l]*w/(mu0*c0*c0), q2 = er[l]*k0*k0-kt*kt;
        double complex a = tm ? q2/we : w*mu0, b = tm ? we : q2/(w*mu0);
        double complex charge = tm ? kt/we : 0;
        double complex q = csqrt(q2), phase = q*h[l], cc, ss, d, e;
        if (cabs(phase) < 1e-3) {
            double complex p = phase*phase;
            cc = 1.0-p/2.0+p*p/24.0;
            ss = h[l]*(1.0-p/6.0+p*p/120.0);
            d = h[l]*h[l]*(0.5-p/24.0+p*p/720.0);
            e = h[l]*h[l]*h[l]*(1.0/6.0-p/120.0+p*p/5040.0);
        } else {
            cc = ccos(phase); ss = csin(phase)/q;
            d = (1.0-cc)/q2; e = (h[l]-ss)/q2;
        }
        double jz = tm && source == n-1+l ? 1.0 : 0.0;
        double complex integrated = b*d*v+ss*field+charge*jz*b*e;
        double complex vn = cc*v-a*ss*field+charge*jz*ss;
        field = b*ss*v+cc*field+charge*jz*b*d;
        if (tested) {
            if (l+1 < n) tested[l] = -(double complex)I*vn;
            tested[n-1+l] = tm ? -(double complex)I*(h[l]*jz/we+charge*integrated) : 0;
        }
        if (l+1 < n && source == l) field -= 1.0;
        v = vn;
    }
    return v;
}

static double compare_fields(const double *h, const double complex *er, double hz,
                             double kt, int tm, int block)
{
    enum { n = 3, q = 5 };
    double complex g[q*q] = {0}, work[14*n+4], expected[q];
    if (!mk_mom_layer_mode(n,h,er,hz,kt,tm,g,work)) return (double)INFINITY;
    double complex homogeneous = shoot(n,h,er,hz,kt,tm,-1,1,NULL);
    double err = 0;
    for (int j = 0; j < q; ++j) {
        double complex forced = shoot(n,h,er,hz,kt,tm,j,0,NULL);
        (void)shoot(n,h,er,hz,kt,tm,j,-forced/homogeneous,expected);
        for (int i = 0; i < q; ++i) {
            if ((i >= n-1)+(j >= n-1) != block) continue;
            double scale = fmax(cabs(expected[i]), 1e-12);
            double diff = cabs(g[q*i+j]-expected[i])/scale;
            if (!isfinite(diff)) return (double)INFINITY;
            err = fmax(err,diff);
        }
    }
    return err;
}

static double pole_error(int n, const double *h, const double *er, double kt, int tm,
                         double exact, double lo, double hi)
{
    double f = 0;
    if (!mk_mom_layer_pole(n,h,er,kt,tm,lo,hi,&f)) return (double)INFINITY;
    return fabs(f/exact-1.0);
}

/* At a simple pole the same tested field has opposite residues on the two
   flanks. The reciprocal of that field interpolates through zero there. */
static double kernel_pole(const double *h, const double *er, double kt, int tm,
                          double f, int index)
{
    double complex eps[2] = {er[0],er[1]}, g[9], work[32];
    double delta = 1e-5;
    if (!mk_mom_layer_mode(2,h,eps,f*(1-delta),kt,tm,g,work)) return (double)INFINITY;
    double complex left = 1.0/g[index];
    if (!mk_mom_layer_mode(2,h,eps,f*(1+delta),kt,tm,g,work)) return (double)INFINITY;
    double complex right = 1.0/g[index];
    if (cimag(left)*cimag(right) >= 0) return (double)INFINITY;
    return delta*cabs((left+right)/(left-right));
}

int main(void)
{
    const double h[] = {0.015,0.009}, er[] = {1.9,3.6}, kt = 100;
    const double loaded[] = {5036714478.4411947555,3076241928.7674559351,
                             5032645370.1766901024};
    const double air[] = {1,1}, homogeneous[] = {2.7,2.7}, total = h[0]+h[1];
    double empty = c0*hypot(kt,T_PI/total)/(2*T_PI);
    double uniform = c0*hypot(kt,2*T_PI/total)/(2*T_PI*sqrt(homogeneous[0]));
    double cutoff = c0*kt/(2*T_PI*sqrt(homogeneous[0]));
    bound("empty box TE pole relative error",pole_error(2,h,air,kt,0,empty,.98*empty,1.02*empty),1e-6);
    bound("uniform dielectric TM pole relative error",pole_error(2,h,homogeneous,kt,1,uniform,.98*uniform,1.02*uniform),1e-6);
    bound("uniform TM zero axial order relative error",pole_error(2,h,homogeneous,kt,1,cutoff,.98*cutoff,1.02*cutoff),1e-6);
    bound("two-layer TE pole relative error",pole_error(2,h,er,kt,0,loaded[0],5e9,5.1e9),1e-6);
    bound("two-layer TM lower pole relative error",pole_error(2,h,er,kt,1,loaded[1],3e9,3.1e9),1e-6);
    bound("two-layer TM upper pole relative error",pole_error(2,h,er,kt,1,loaded[2],5e9,5.1e9),1e-6);
    bound("empty-box pole observed in sheet response",kernel_pole(h,air,kt,0,empty,0),1e-6);
    bound("two-layer TE pole observed in sheet response",kernel_pole(h,er,kt,0,loaded[0],0),1e-6);
    bound("two-layer TM pole observed in via response",kernel_pole(h,er,kt,1,loaded[1],4),1e-6);
    const double hl[] = {.011,.008,.015};
    double complex eps[] = {2.3-(double complex)I*.10,4.5-(double complex)I*.25,
                            2.7-(double complex)I*.03};
    bound("TE sheet fields against forced shooting",compare_fields(hl,eps,5.4e9,kt,0,0),2e-11);
    bound("TE normal-current decoupling",compare_fields(hl,eps,5.4e9,kt,0,2),1e-13);
    bound("TM sheet fields against forced shooting",compare_fields(hl,eps,5.4e9,kt,1,0),2e-11);
    bound("TM sheet to via and via to sheet coupling",compare_fields(hl,eps,5.4e9,kt,1,1),2e-11);
    bound("TM integral via-to-via fields",compare_fields(hl,eps,5.4e9,kt,1,2),2e-11);
    double fcut = 4e9, kcut = 2*T_PI*fcut/c0;
    const double complex local[] = {1,4,3};
    bound("one layer at its own TM cutoff",compare_fields(hl,local,fcut,kcut,1,2),2e-11);
    const double complex near[] = {1.3,1.28,2.2};
    bound("finite-phase TM layer close to cutoff",compare_fields(hl,near,12e9,250,1,2),2e-11);
    eps[1] = -2.0-(double complex)I*.18;
    bound("passive negative-permittivity via field",compare_fields(hl,eps,5.4e9,kt,1,2),2e-11);
    double complex g[9] = {0}, work[32], he[] = {2,2};
    const double deep[] = {.12,.11}, kh = 17200, f = 3.2e9;
    double w = 2*T_PI*f, alpha = sqrt(kh*kh-2*(w/c0)*(w/c0));
    double complex exact = (double complex)I*(w*mu0)/(2*alpha);
    double diff = mk_mom_layer_mode(2,deep,he,f,kh,0,g,work) ? cabs(g[0]/exact-1.0) : (double)INFINITY;
    bound("TE sheet with 1890 evanescent decay lengths per slab",diff,2e-12);
    double gap = .004, low = 40, high_kt = 53;
    double complex vacuum[] = {1};
    w=2*T_PI*low;
    exact=(double complex)I*(w*mu0)*gap/(high_kt*high_kt-(w/c0)*(w/c0));
    diff=mk_mom_layer_mode(1,&gap,vacuum,low,high_kt,1,g,work) ? cabs(g[0]/exact-1.0) : (double)INFINITY;
    bound("normal current between plates in the low-frequency limit",diff,3e-12);
    double complex lossy[] = {2.0-(double complex)I*.34}, residual=0;
    double complex fp=c0*hypot(kt,T_PI/gap)/(2*T_PI*csqrt(lossy[0]));
    diff=mk_mom_layer_residual(1,&gap,lossy,fp,kt,0,&residual) ? cabs(residual) : (double)INFINITY;
    bound("complex pole residual in a lossy cavity",diff,2e-12);
    double complex seed = .98*creal(fp), found = 0;
    diff = mk_mom_layer_complex_pole(1,&gap,lossy,kt,0,seed,.25*creal(fp),&found) ?
        cabs((found-fp)/fp) : (double)INFINITY;
    bound("seeded complex frequency of a lossy cavity",diff,2e-12);
    double complex materials[] = {1.9-(double complex)I*.07,3.6-(double complex)I*.41};
    diff = (double)INFINITY;
    if (mk_mom_layer_complex_pole(2,h,materials,kt,1,loaded[1],.2*loaded[1],&found)) {
        double complex k0 = 2*T_PI*found/c0;
        double complex q1 = csqrt(k0*k0*materials[0]-kt*kt);
        double complex q2 = csqrt(k0*k0*materials[1]-kt*kt);
        double complex one = (q1/materials[0])*csin(q1*h[0])*ccos(q2*h[1]);
        double complex two = (q2/materials[1])*csin(q2*h[1])*ccos(q1*h[0]);
        diff = cabs(one+two)/(cabs(one)+cabs(two));
    }
    CHECK(diff <= 2e-12,"two-layer complex TM pole %.12g + i %.12g Hz: residual %.12g <= 2e-12",
          creal(found),cimag(found),diff);
    double complex saved = 17.0;
    int outside = mk_mom_layer_complex_pole(1,&gap,lossy,kt,0,seed,.001*creal(fp),&saved);
    bound("pole outside the seed radius accepted or written",(double)(outside || saved != 17.0),0);
    double trial = 0;
    int invalid = mk_mom_layer_mode_work(0) != 0 ||
        mk_mom_layer_mode(2,h,he,f,0,1,g,work) ||
        mk_mom_layer_pole(2,h,air,kt,0,empty*.5,empty*.6,&trial) ||
        mk_mom_layer_residual(0,h,he,fp,kt,0,&residual);
    bound("invalid shape mode or unbracketed pole accepted",(double)invalid,0);
    int singular=mk_mom_layer_mode(1,&gap,vacuum,fcut,kcut,1,g,work);
    bound("finite matrix returned at a homogeneous TM cutoff pole",(double)singular,0);
    return wrong;
}
