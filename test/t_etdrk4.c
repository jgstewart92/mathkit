/* Periodic ETDRK4: exact complex-mode evolution and nonlinear order, the
   Kuramoto-Sivashinsky experiment of Kassam and Trefethen (2005), their
   printed contour coefficients, and a rejected step at each callback. */
#include <stdlib.h>

static size_t fail_allocation, allocation_calls;
static void *etd_test_malloc(size_t bytes)
{
    if (fail_allocation && ++allocation_calls==fail_allocation) return NULL;
    return malloc(bytes);
}

#define malloc etd_test_malloc
#include "../include/mk_etdrk4.h"
#undef malloc
#include "t.h"
#include <limits.h>

static const double complex unit_i = (double complex)I;

static int zero_rhs(double t, const double complex *u, double complex *out, void *ctx)
{
    (void)t; (void)u;
    size_t n = *(size_t *)ctx;
    for (size_t i = 0; i < n; ++i) out[i] = 0;
    return 0;
}

static void contour(void)
{
    /* gamma at h=1, Table 2.2, p. 1221. Compare decimal rounding at the
       precision printed, including the larger value printed to 12 places. */
    const double z[] = {10,1,0.1,0.01,0.001,1e-4,1e-5,1e-6,1e-7,1e-8,1e-9};
    const char *digits[] = {"-132.292794768840","0.15484548537714","0.16658049502574",
        "0.16666583054959","0.16666665833055","0.16666666658333","0.16666666666583",
        "0.16666666666666","0.16666666666667","0.16666666666667","0.16666666666667"};
    mk_etdrk4 p = {0};
    const int n = (int)(sizeof z/sizeof *z);
    double complex lambda[sizeof z/sizeof *z];
    for (int i=0; i<n; ++i) lambda[i]=z[i];
    int agree=0;
    if (!mk_etdrk4_plan(&p, 1, &n, 1, 1, lambda)) {
        for (int i=0; i<n; ++i) {
            char decimal[32];
            snprintf(decimal, sizeof decimal, "%.*f", i == 0 ? 12 : 14, creal(p.data[5*n+i]));
            agree += strcmp(decimal, digits[i]) == 0;
        }
    }
    CHECK(agree==n, "Kassam-Trefethen Table 2.2, gamma at printed decimal precision: %d/%d", agree, n);
    /* Q uses the same phi_1 as Table 2.1 (p. 1219): 2 Q / h = phi_1(z)
       at lambda=2*z/h. Exercise the coefficients of the actual plan. */
    const char *phi[] = {"1.71828182845905","1.05170918075648","1.00501670841681",
        "1.00050016670834","1.00005000166671","1.00000500001667","1.00000050000017",
        "1.00000005000000","1.00000000500000","1.00000000050000","1.00000000005000",
        "1.00000000000500","1.00000000000050","1.00000000000005"};
    const int nz=(int)(sizeof phi/sizeof *phi);
    double complex nodes[sizeof phi/sizeof *phi];
    agree=0;
    for (int i=0;i<nz;++i) nodes[i]=2*pow(10.0,-i);
    if (!mk_etdrk4_plan(&p,1,&nz,1,1,nodes)) {
        for (int i=0;i<nz;++i) {
            char decimal[32];
            snprintf(decimal,sizeof decimal,"%.14f",2*creal(p.data[2*nz+i]));
            agree+=strcmp(decimal,phi[i])==0;
        }
    }
    CHECK(agree==nz, "Kassam-Trefethen Table 2.1, phi1 at printed decimal precision: %d/%d",agree,nz);
    mk_etdrk4_free(&p);
}

/* Distinct symbols across every coordinate and species, so even a transform
   that inverts its own mistakes cannot pass the transfer-function comparison. */
static void grid_modes(void)
{
    for (int dim=1; dim<=3; ++dim) {
        int n[3]={7, dim>=2 ? 3 : 1, dim==3 ? 5 : 1};
        size_t pts=(size_t)n[0]*n[1]*n[2], count=2*pts;
        double complex u[210], want[210], lambda[210];
        double h=0.125, worst=0;
        for (int s=0;s<2;++s) {
            int mx=s+1, my=dim>=2 ? 1 : 0, mz=dim==3 ? 2 : 0;
            size_t eigen=(size_t)s*pts+(size_t)((mz*n[1]+my)*n[0]+mx);
            for (int z=0;z<n[2];++z) for (int y=0;y<n[1];++y) for (int x=0;x<n[0];++x) {
                size_t j=(size_t)s*pts+(size_t)((z*n[1]+y)*n[0]+x);
                lambda[j]=-0.03*(x+3*y+7*z+5*s)+unit_i*(0.3*x-0.2*y+z+0.7*s);
                double phase=2*T_PI*((double)mx*x/n[0]+(double)my*y/n[1]+(double)mz*z/n[2]);
                u[j]=(0.4+0.2*s)*cexp(unit_i*phase);
            }
            for (size_t j=(size_t)s*pts;j<(size_t)(s+1)*pts;++j) want[j]=u[j]*cexp(h*lambda[eigen]);
        }
        mk_etdrk4 p={0};
        int rc=mk_etdrk4_plan(&p,dim,n,2,h,lambda);
        if (!rc) rc=mk_etdrk4_step(&p,0,u,zero_rhs,&count);
        for (size_t j=0;j<count;++j) worst=fmax(worst,cabs(u[j]-want[j]));
        CHECK(!rc && worst<2e-14, "%d-D periodic Fourier modes, two complex species, max error %.3g",dim,worst);
        mk_etdrk4_free(&p);
    }
}

static int transfer(double t,const double complex *u,double complex *out,void *ctx)
{
    (void)t;
    int n=*(int *)ctx;
    for (int i=0;i<n;++i) { out[i]=0.7*u[n+i]; out[n+i]=0; }
    return 0;
}

static void coupled_fields(void)
{
    int n=7; double h=0.03125, T=0.5;
    double complex lambda[14], u[14];
    for (int s=0;s<2;++s) for (int j=0;j<n;++j) {
        int k=j<=n/2 ? j : j-n;
        lambda[s*n+j]=-(0.3+0.2*s)*k*k+unit_i*(s ? -0.9*k : 0.4*k);
        u[s*n+j]=(s ? 0.6 : 0.25)*cexp(unit_i*(2*T_PI*j/n));
    }
    mk_etdrk4 p={0};
    int rc=mk_etdrk4_plan(&p,1,&n,2,h,lambda);
    for (int i=0;i<16 && !rc;++i) rc=mk_etdrk4_step(&p,i*h,u,transfer,&n);
    double complex l1=lambda[1],l2=lambda[n+1],e1=cexp(T*l1),e2=cexp(T*l2);
    double complex a=0.25*e1+0.42*(e2-e1)/(l2-l1), b=0.6*e2;
    double worst=0;
    for (int j=0;j<n;++j) {
        double complex phase=cexp(unit_i*(2*T_PI*j/n));
        worst=fmax(worst,fmax(cabs(u[j]-a*phase),cabs(u[n+j]-b*phase)));
    }
    CHECK(!rc && worst<3e-9,"coupled species transfer on a periodic mode against its exact solution: %.5g",worst);
    mk_etdrk4_free(&p);
}

static int cubic(double t, const double complex *u, double complex *out, void *ctx)
{
    const int n=*(int *)ctx;
    double beta=0.65*exp(0.54*t);
    for (int j=0;j<n;++j) {
        double a=creal(u[j]), b=cimag(u[j]);
        out[j]=-beta*(a*a+b*b)*u[j];
    }
    return 0;
}

static double exact_error(int steps)
{
    int n=7; double h=1.0/steps;
    double complex u[7], lambda[7];
    for (int j=0;j<n;++j) {
        int k=j<=n/2 ? j : j-n;
        lambda[j]=-0.27*k*k+unit_i*(1.3*k);
        u[j]=0.8*cexp(unit_i*(2*T_PI*j/n));
    }
    mk_etdrk4 p={0};
    int rc=mk_etdrk4_plan(&p,1,&n,1,h,lambda);
    for (int k=0;k<steps && !rc;++k) rc=mk_etdrk4_step(&p,k*h,u,cubic,&n);
    double worst=0, amp=0.8*exp(-0.27)/sqrt(1+2*0.65*0.8*0.8);
    for (int j=0;j<n;++j) worst=fmax(worst,cabs(u[j]-amp*cexp(unit_i*(2*T_PI*j/n+1.3))));
    mk_etdrk4_free(&p);
    return rc ? INFINITY : worst;
}

static void nonlinear_order(void)
{
    double e[4];
    for (int i=0;i<4;++i) e[i]=exact_error(4<<i);
    double p1=log2(e[1]/e[2]), p2=log2(e[2]/e[3]);
    CHECK(p1>3.8 && p1<4.2 && p2>3.8 && p2<4.2,
          "nonautonomous nonlinear Fourier mode, h=1/4..1/32 errors %.9g %.9g %.9g %.9g, last orders %.5f %.5f",
          e[0],e[1],e[2],e[3],p1,p2);
}

typedef struct { int call, reject; double time[4]; } trial;
static int stage_rhs(double t, const double complex *u, double complex *v, void *ctx)
{
    trial *s=ctx;
    s->time[s->call]=t;
    v[0]=0.05*u[0]+t;
    return ++s->call==s->reject;
}

static int nonfinite_rhs(double t, const double complex *u, double complex *v, void *ctx)
{
    (void)t; (void)u;
    int *k=ctx;
    v[0]=++*k==3 ? NAN : 0;
    return 0;
}

static int large_last(double t, const double complex *u, double complex *v, void *ctx)
{
    (void)t; (void)u;
    int *k=ctx;
    v[0]=++*k==4 ? DBL_MAX : 0;
    return 0;
}

/* Exercise both plan buffers and each FFT axis's persistent and temporary
   allocations. A rejected replacement must leave the old one usable. */
static void failed_allocations(void)
{
    const int n[3]={2,3,5}, one=1;
    double complex lambda[30];
    for (int j=0;j<30;++j) lambda[j]=-0.25;
    mk_etdrk4 fresh={0}, active={0};
    fail_allocation=SIZE_MAX; allocation_calls=0;
    int rc=mk_etdrk4_plan(&fresh,3,n,1,1,lambda);
    size_t total=allocation_calls, caught=0, nodes=1;
    fail_allocation=0;
    mk_etdrk4_free(&fresh);
    if (!rc) rc=mk_etdrk4_plan(&active,1,&one,1,0.25,lambda);
    double complex *original=active.data;
    for (size_t k=1;!rc && k<=total;++k) {
        fail_allocation=k; allocation_calls=0;
        int refusal=mk_etdrk4_plan(&active,3,n,1,1,lambda);
        fail_allocation=0;
        double complex v=1;
        if (refusal<0 && active.data==original && active.count==1 &&
            !mk_etdrk4_step(&active,0,&v,zero_rhs,&nodes) &&
            cabs(v-exp(-0.0625))<2e-15) ++caught;
    }
    if (!rc) rc=mk_etdrk4_plan(&active,3,n,1,1,lambda);
    CHECK(!rc && active.count==30 && total>=8 && caught==total,
          "rejected plan allocations across buffers and three FFT axes preserve the previous solve: %zu/%zu",
          caught,total);
    mk_etdrk4_free(&active);
}

static void refusals(void)
{
    int one=1, zero=0, huge[3]={1<<29,1<<29,1<<29}, past=(1<<29)+1;
    mk_etdrk4 p={0}; double complex lambda=-0.25, bad=NAN, grow=1000, v=1;
    size_t count=1;
    int rc=mk_etdrk4_plan(&p,1,&one,1,0.5,&lambda);
    CHECK(!rc && mk_etdrk4_plan(NULL,1,&one,1,0.5,&lambda)<0
          && mk_etdrk4_plan(&p,0,&one,1,0.5,&lambda)<0 && mk_etdrk4_plan(&p,4,&one,1,0.5,&lambda)<0
          && mk_etdrk4_plan(&p,1,NULL,1,0.5,&lambda)<0 && mk_etdrk4_plan(&p,1,&one,0,0.5,&lambda)<0
          && mk_etdrk4_plan(&p,1,&zero,1,0.5,&lambda)<0 && mk_etdrk4_plan(&p,1,&past,1,0.5,&lambda)<0
          && mk_etdrk4_plan(&p,3,huge,INT_MAX,0.5,&lambda)<0,
          "plan refuses null plan or shape, invalid dimension, count, axis and size product");
    CHECK(mk_etdrk4_plan(&p,1,&one,1,0,&lambda)<0 && mk_etdrk4_plan(&p,1,&one,1,-1,&lambda)<0
          && mk_etdrk4_plan(&p,1,&one,1,INFINITY,&lambda)<0 && mk_etdrk4_plan(&p,1,&one,1,NAN,&lambda)<0,
          "plan refuses zero, negative and nonfinite step sizes");
    CHECK(mk_etdrk4_plan(&p,1,&one,1,0.5,NULL)<0 && mk_etdrk4_plan(&p,1,&one,1,0.5,&bad)<0
          && mk_etdrk4_plan(&p,1,&one,1,1,&grow)<0 && p.h==0.5
          && !mk_etdrk4_step(&p,0,&v,zero_rhs,&count) && cabs(v-exp(-0.125))<2e-15,
          "failed replacement on missing, nonfinite or overflowing symbol preserves a working plan");
    v=1;
    mk_etdrk4 empty={0};
    CHECK(mk_etdrk4_step(NULL,0,&v,zero_rhs,&count)<0 && mk_etdrk4_step(&empty,0,&v,zero_rhs,&count)<0
          && mk_etdrk4_step(&p,0,NULL,zero_rhs,&count)<0 && mk_etdrk4_step(&p,0,&v,NULL,&count)<0
          && mk_etdrk4_step(&p,NAN,&v,zero_rhs,&count)<0 && mk_etdrk4_step(&p,DBL_MAX,&v,zero_rhs,&count)<0
          && v==1, "step refuses missing plan, state, callback and unrepresentable time");
    double complex saved=v;
    int caught=0;
    for (int i=1; i<=4; ++i) {
        trial s={0}; s.reject=i;
        caught += mk_etdrk4_step(&p,0.25,&v,stage_rhs,&s)<0 && s.call==i && memcmp(&v,&saved,sizeof v)==0;
        v=saved;
    }
    trial s={0};
    rc=mk_etdrk4_step(&p,0.25,&v,stage_rhs,&s);
    CHECK(caught==4 && !rc && s.call==4, "explicit callback refuses at each stage with unchanged state, then retries: %d/4",caught);
    CHECK(s.call==4 && s.time[0]==0.25 && s.time[1]==0.5 && s.time[2]==0.5 && s.time[3]==0.75,
          "explicit callback times are start, midpoint, midpoint and end");
    int calls=0; v=saved;
    CHECK(mk_etdrk4_step(&p,0,&v,nonfinite_rhs,&calls)<0 && calls==3 && v==saved,
          "nonfinite third-stage derivative refused before changing state");
    v=NAN; s.call=0;
    CHECK(mk_etdrk4_step(&p,0,&v,stage_rhs,&s)<0 && isnan(creal(v)) && s.call==0,
          "nonfinite input refused before the first explicit callback");
    lambda=0; v=saved; calls=0;
    CHECK(!mk_etdrk4_plan(&p,1,&one,1,12,&lambda)
          && mk_etdrk4_step(&p,0,&v,large_last,&calls)<0 && calls==4 && v==saved,
          "finite fourth-stage derivative that overflows the accepted update leaves the state intact");
    mk_etdrk4_free(&p); mk_etdrk4_free(&p); mk_etdrk4_free(NULL);
}

/* Section 3, eq. (3.3): 512 Fourier points; no de-aliasing. Section 4,
   eq. (4.4) sets N = -1/2 times the Fourier derivative of the squared field;
   Fig. 7 explicitly sets the Nyquist wavenumber to zero. */
enum { KS_N=512 };
typedef struct { mk_fft fft; double complex work[KS_N]; double k[KS_N]; } ks_rhs;
static int ks_slope(double t,const double complex *u,double complex *du,void *ctx)
{
    (void)t;
    ks_rhs *ks=ctx;
    for (int j=0;j<KS_N;++j) ks->work[j]=creal(u[j])*creal(u[j]);
    mk_fft_c(&ks->fft,ks->work,0);
    for (int j=0;j<KS_N;++j) ks->work[j]*=(-0.5*ks->k[j])*unit_i;
    mk_fft_c(&ks->fft,ks->work,1);
    for (int j=0;j<KS_N;++j) du[j]=creal(ks->work[j])/KS_N;
    return 0;
}

static int ks_solve(int steps,double out[KS_N])
{
    int n=KS_N;
    const double h=30.0/steps;
    double complex lambda[KS_N], u[KS_N];
    ks_rhs ks={0};
    if (mk_fft_plan(&ks.fft,n)) return -1;
    for (int j=0;j<n;++j) {
        double phase=2*T_PI*(j+1)/n;
        u[j]=cos(phase)*(1+sin(phase));
        ks.k[j]=(j==n/2 ? 0 : j<n/2 ? j : j-n)/16.0;
        double q=ks.k[j]*ks.k[j]; lambda[j]=q-q*q;
    }
    mk_etdrk4 p={0};
    int rc=mk_etdrk4_plan(&p,1,&n,1,h,lambda);
    for (int j=0;j<steps && !rc;++j) rc=mk_etdrk4_step(&p,h*j,u,ks_slope,&ks);
    for (int j=0;j<n;++j) out[j]=creal(u[j]);
    mk_etdrk4_free(&p); mk_fft_free(&ks.fft);
    return rc;
}

static double ks_relative(const double u[KS_N],const double ref[KS_N])
{
    double peak=0, err=0;
    for (int j=0;j<KS_N;++j) {
        err=fmax(err,fabs(u[j]-ref[j]));
        peak=fmax(peak,fabs(ref[j]));
    }
    return err/peak;
}

static void paper_curve(void)
{
    /* First three black-diamond centers, Kassam and Trefethen Fig. 3 left,
       p. 1224. A stroke is 0.90 plot units, a decade 15.91. Allow 0.03
       log10(error), half the stroke width. A 1920-step reference for these
       three points differs by less than 0.002 decade from 3840 steps. */
    const int steps[3]={60,120,240};
    const double figure[3]={0.0013748,3.8157e-5,3.4542e-6};
    double ref[KS_N], u[KS_N], error[3]={0};
    int rc=ks_solve(1920,ref), matched=0;
    for (int i=0;i<3 && !rc;++i) {
        rc=ks_solve(steps[i],u);
        if (!rc) {
            error[i]=ks_relative(u,ref);
            matched+=fabs(log10(error[i]/figure[i]))<0.03;
        }
    }
    CHECK(!rc && matched==3, "512-point KS, t=30, Fig. 3 markers at 60/120/240 steps: %d/3, relative errors %.8g %.8g %.8g",
          matched,error[0],error[1],error[2]);
}

int main(void)
{
    contour();
    grid_modes();
    coupled_fields();
    nonlinear_order();
    refusals();
    failed_allocations();
    paper_curve();
    return wrong;
}
