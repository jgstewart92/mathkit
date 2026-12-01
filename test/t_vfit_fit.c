/* Independently evaluate generated partial fractions in long double. Each
   pole must match a different recovered pole before its residues are scored. */
#include "../include/mk_vfit_fit.h"
#include "t.h"

enum { max_order = 40, max_ns = 168, max_entries = 4 };

static double complex zpair(double a, double b) { return a+(double complex)I*b; }

static double complex reference(const mk_vfit_model *m, int h, double omega)
{
    long double complex s = (long double complex)I*(long double)omega;
    long double complex y = m->d ? (long double)m->d[h] : 0.0L;
    if (m->e) y += (long double)m->e[h]*s;
    for (int k = 0; k < m->order; ++k)
        y += (long double complex)m->residue[h*m->order+k]/(s-(long double complex)m->pole[k]);
    return (double complex)y;
}

static void family(mk_vfit_model *m)
{
    int n = m->order, pairs = (n-2)/2;
    m->pole[0] = -0.47*(1.0+0.25*t_rand());
    m->pole[1] = -3.7*(1.0+0.22*t_rand());
    for (int j = 0; j < pairs; ++j) {
        double f = 5.0+78.0*(j+0.5+0.19*t_rand())/pairs;
        double a = -(0.25+0.012*f)*(1.0+0.25*t_rand());
        m->pole[2+2*j] = zpair(a, f);
        m->pole[3+2*j] = conj(m->pole[2+2*j]);
    }
    for (int h = 0; h < m->nout*m->nin; ++h) {
        if (m->d) m->d[h] = 0.10*(0.5+t_rand());
        if (m->e) m->e[h] = 0.001*(0.5+t_rand());
        for (int k = 0; k < n; ++k) {
            double real = 0.8+0.65*t_rand();
            if ((h+k)%2) real = -real;
            double imag = cimag(m->pole[k]) ? t_rand() : 0.0;
            m->residue[h*n+k] = zpair(real, imag);
            if (cimag(m->pole[k])) {
                m->residue[h*n+k+1] = conj(m->residue[h*n+k]);
                ++k;
            }
        }
    }
}

static void initial(double complex *pole, int n)
{
    pole[0] = -0.25;
    pole[1] = -9.0;
    int pairs = (n-2)/2;
    for (int j = 0; j < pairs; ++j) {
        pole[2+2*j] = zpair(-1.75, 3.0+77.0*(j+0.82)/pairs);
        pole[3+2*j] = conj(pole[2+2*j]);
    }
}

static double frequency(int i, int ns)
{
    return i < 15 ? 0.25*i : 3.8+90.0*(i-15)/(ns-16);
}

static void compare_model(const mk_vfit_model *m, const mk_vfit_model *ref,
                          double *pole_err, double *res_err, double *poly_err)
{
    int used[max_order] = {0}, n = ref->order, channels = ref->nout*ref->nin;
    *pole_err = *res_err = *poly_err = 0.0;
    for (int k = 0; k < n; ++k) {
        int best = -1;
        double error = HUGE_VAL;
        for (int j = 0; j < n; ++j) {
            double d = cabs(m->pole[j]-ref->pole[k])/cabs(ref->pole[k]);
            if (!used[j] && d < error) { best = j; error = d; }
        }
        if (best < 0) { *pole_err = *res_err = HUGE_VAL; return; }
        used[best] = 1;
        *pole_err = fmax(*pole_err, error);
        for (int h = 0; h < channels; ++h) {
            double complex r = ref->residue[h*n+k];
            double e = cabs(m->residue[h*n+best]-r)/(r == 0.0 ? 1.0 : cabs(r));
            *res_err = fmax(*res_err, isfinite(e) ? e : HUGE_VAL);
        }
    }
    for (int h = 0; h < channels; ++h) {
        if (m->d) *poly_err = fmax(*poly_err, fabs(m->d[h]-ref->d[h]));
        if (m->e) *poly_err = fmax(*poly_err, fabs(m->e[h]-ref->e[h]));
    }
}

static void log_band(mk_vfit_model *m)
{
    int pairs = (m->order-2)/2;
    for (int j=0; j<pairs; ++j) {
        double f = exp(log(0.25)+(log(95.0)-log(0.25))*(j+0.45+0.18*t_rand())/pairs);
        double a = -f*(0.045+0.018*t_rand());
        int k = 2+2*j;
        m->pole[k] = zpair(a,f);
        m->pole[k+1] = conj(m->pole[k]);
        for (int h=0; h<m->nout*m->nin; ++h) {
            double complex *r = m->residue+h*m->order+k;
            r[0] *= f;
            r[1] = conj(r[0]);
        }
    }
}

static void exact_family(int n, int ns, int channels, int relaxed, int logarithmic)
{
    double complex tp[max_order], tr[max_order*max_entries];
    double complex fp[max_order], fr[max_order*max_entries], data[max_ns*max_entries];
    double td[max_entries], te[max_entries], fd[max_entries], fe[max_entries], omega[max_ns];
    int ni = channels == 4 ? 2 : 1;
    mk_vfit_model ref = {n, channels/ni, ni, tp, tr, td, te};
    mk_vfit_model fit = {n, channels/ni, ni, fp, fr, fd, fe};
    family(&ref);
    if (logarithmic) log_band(&ref);
    if (channels == 4) {
        /* No response alone sees every pole. Their union identifies the
           denominator and the missing residues have the exact value zero. */
        for (int h = 0; h < channels; ++h)
            for (int k = 0; k < n; ++k)
                if ((h < 2) == (k >= 2)) tr[h*n+k] = 0.0;
    }
    int status = 0;
    if (logarithmic) status = mk_vfit_seed(fp, n, 0.25, 95.0, 0.08);
    else initial(fp, n);
    for (int i = 0; i < ns; ++i) {
        if (logarithmic)
            omega[i] = i ? exp(log(0.035)+(log(160.0)-log(0.035))*(i-1)/(ns-2)) : 0.0;
        else omega[i] = frequency(ns-1-i, ns);
        for (int h = 0; h < channels; ++h) data[i*channels+h] = reference(&ref, h, omega[i]);
    }
    mk_vfit_work work = {0};
    if (!status) status = mk_vfit_work_init(&work, &fit, ns);
    if (!status) status = mk_vfit_fit(&fit, ns, omega, data, 2, relaxed, &work);
    double ep = HUGE_VAL, er = HUGE_VAL, e_poly = HUGE_VAL;
    if (!status && mk_vfit_valid(&fit)) compare_model(&fit, &ref, &ep, &er, &e_poly);
    const char *band = logarithmic ? "log" : "linear";
    CHECK(ep <= 1e-8, "exact order %d common poles, %s band, %d responses, relaxed=%d, max relative error %.9g <= 1e-8", n, band, channels, relaxed, ep);
    CHECK(er <= 1e-8, "exact order %d residues, %s band, %d responses, relaxed=%d, max relative error (absolute at zero) %.9g <= 1e-8", n, band, channels, relaxed, er);
    CHECK(e_poly <= 1e-10, "exact order %d %s band direct and slope max absolute error %.9g <= 1e-10", n, band, e_poly);
    mk_vfit_work_free(&work);
}

static void noisy(void)
{
    enum { n=8, ns=128, channels=4 };
    double complex tp[n], tr[n*channels], fp[n], fr[n*channels], data[ns*channels], noise[ns*channels];
    double td[channels], fd[channels], omega[ns], signal2=0.0, noise2=0.0;
    mk_vfit_model ref = {n, 2, 2, tp, tr, td, NULL}, fit = {n, 2, 2, fp, fr, fd, NULL};
    family(&ref);
    initial(fp, n);
    for (int i = 0; i < ns; ++i) {
        omega[i] = frequency(i, ns);
        for (int h = 0; h < channels; ++h) {
            int k = i*channels+h;
            double a = t_rand();
            double b = t_rand();
            data[k] = reference(&ref, h, omega[i]);
            noise[k] = zpair(a, b);
            signal2 += pow(cabs(data[k]), 2);
            noise2 += a*a+b*b;
        }
    }
    double amp = 1e-4*sqrt(signal2/noise2);
    for (int k = 0; k < channels*ns; ++k) data[k] += amp*noise[k];
    mk_vfit_work work = {0};
    int status = mk_vfit_work_init(&work, &fit, ns);
    if (!status) status = mk_vfit_fit(&fit, ns, omega, data, 3, 1, &work);
    double at_samples = HUGE_VAL, held_out = HUGE_VAL;
    if (!status && mk_vfit_valid(&fit)) {
        double train2=0.0, hold2=0.0, ref2=0.0;
        for (int i = 0; i < ns; ++i) {
            for (int h = 0; h < channels; ++h) {
                train2 += pow(cabs(reference(&fit, h, omega[i])-data[i*channels+h]), 2);
                if (i+1 < ns) {
                    double f = 0.5*(omega[i]+omega[i+1]);
                    double complex truth = reference(&ref, h, f);
                    hold2 += pow(cabs(reference(&fit, h, f)-truth), 2);
                    ref2 += pow(cabs(truth), 2);
                }
            }
        }
        at_samples = sqrt(train2/signal2);
        held_out = sqrt(hold2/ref2);
    }
    CHECK(at_samples <= 1e-4, "noisy two-port sample relative RMS %.9g <= 1e-4, injected relative RMS %.9g", at_samples, amp*sqrt(noise2/signal2));
    CHECK(held_out <= 1e-4, "noisy two-port unseen midpoint relative RMS vs clean response %.9g <= 1e-4", held_out);
    mk_vfit_work_free(&work);
}

static void one_step(void)
{
    double omega[] = {1.0, 3.0, 0.0, 5.0, 0.2};
    double complex y[] = {0.4+0.1*(double complex)I, -0.2, 0.83, 0.3*(double complex)I, 0.5};
    for (int relaxed = 0; relaxed <= 1; ++relaxed) {
        double complex p = -1.3, residue;
        mk_vfit_model m = {1,1,1,&p,&residue,NULL,NULL};
        double mean = 0.0;
        for (int j=0; j<5; ++j) mean += creal(1.0/(zpair(0.0,omega[j])-p))/5.0;
        if (!relaxed) mean = 0.0;
        double aa=0.0, ab=0.0, bb=0.0, ay=0.0, by=0.0;
        for (int j=0; j<5; ++j) {
            double complex a=1.0/(zpair(0.0,omega[j])-p), b=(mean-a)*y[j];
            aa+=creal(conj(a)*a); ab+=creal(conj(a)*b); bb+=creal(conj(b)*b);
            ay+=creal(conj(a)*y[j]); by+=creal(conj(b)*y[j]);
        }
        double c = (aa*by-ab*ay)/(aa*bb-ab*ab);
        double expected = -fabs(creal(p)-c/(1.0-mean*c));
        mk_vfit_work w={0};
        int status=mk_vfit_work_init(&w,&m,5);
        if (!status) status=mk_vfit_fit(&m,5,omega,y,1,relaxed,&w);
        double err=status ? HUGE_VAL : cabs(p-expected);
        CHECK(err < 2e-13, "one relocation, relaxed=%d, error to independently solved 2x2 system %.9g < 2e-13", relaxed, err);
        mk_vfit_work_free(&w);
    }
}

static void seeds_and_roots(void)
{
    double complex p[5];
    double err=HUGE_VAL;
    if (!mk_vfit_seed(p,5,1.0,81.0,0.25)) {
        err = fmax(cabs(p[0]-zpair(-0.75,3.0)), cabs(p[2]-zpair(-6.75,27.0)));
        err = fmax(err,cabs(p[4]+9.0));
        if (p[1] != conj(p[0]) || p[3] != conj(p[2])) err=HUGE_VAL;
    }
    CHECK(err < 3e-14, "band-center complex seeds and odd real seed max absolute error %.9g < 3e-14", err);
    double scale=0x1p-400, a[4]={0.25*scale,-2.0*scale,0.5*scale,0.25*scale}, scratch[2];
    err=mk_vfit_roots_(a,2,p,scratch) ? HUGE_VAL : cabs(p[0]/scale-zpair(0.25,1.0));
    CHECK(err < 1e-14, "small-scale real-matrix conjugate roots relative error %.9g < 1e-14",err);
}

static void fixed_and_errors(void)
{
    enum { ns=5 };
    double omega[ns]={0.0,0.2,0.6,1.0,2.0}, d=0.6, e=0.7;
    double complex p=0.6, r=-3.0, y[ns];
    for (int i=0; i<ns; ++i) y[i]=0.7*zpair(0.0,omega[i])-3.0/(zpair(0.0,omega[i])+0.6);
    mk_vfit_model m={1,1,1,&p,&r,NULL,&e};
    mk_vfit_work w={0};
    int status=mk_vfit_work_init(&w,&m,ns);
    if (!status) status=mk_vfit_fit(&m,ns,omega,y,0,1,&w);
    double err=status ? HUGE_VAL : fmax(cabs(p+0.6),fmax(cabs(r+3.0),fabs(e-0.7)));
    CHECK(err < 2e-13, "fixed reflected pole, slope without D: max coefficient error %.9g < 2e-13", err);
    p = -2.0;
    status=mk_vfit_fit(&m,ns,omega,y,1,1,&w);
    err=status ? HUGE_VAL : fmax(cabs(p+0.6),fmax(cabs(r+3.0),fabs(e-0.7)));
    CHECK(err < 2e-13, "relocated pole, slope without D: max coefficient error %.9g < 2e-13", err);
    m=(mk_vfit_model){0,1,1,NULL,NULL,&d,&e};
    for (int i=0; i<ns; ++i) y[i]=-0.4+0.2*zpair(0.0,omega[i]);
    status=mk_vfit_work_init(&w,&m,ns);
    if (!status) status=mk_vfit_fit(&m,ns,omega,y,4,1,&w);
    err=status ? HUGE_VAL : fmax(fabs(d+0.4),fabs(e-0.2));
    CHECK(err < 2e-13, "order-zero direct and slope max coefficient error %.9g < 2e-13", err);
    int missed=0;
    y[1]=(double)NAN;
    double before_d=d, before_e=e;
    missed += mk_vfit_fit(&m,ns,omega,y,0,0,&w)!=-1 || d!=before_d || e!=before_e;
    y[1]=0.0;
    missed += mk_vfit_fit(&m,ns+1,omega,y,0,0,&w)!=-1;
    missed += mk_vfit_work_init(&w,&m,INT_MAX)!=-1;
    for (int i=0; i<ns; ++i) omega[i]=0.0;
    missed += mk_vfit_fit(&m,ns,omega,y,0,0,&w)!=-1 || d!=before_d || e!=before_e;
    CHECK(missed==0, "invalid data, capacity, dimensions and rank: missed rejections or changed outputs %d <= 0",missed);
    mk_vfit_work_free(&w);
}

static void identifiability(void)
{
    double omega[] = {0.0,0.35,1.4,3.1,8.7};
    double complex p = -2.0, r = -3.0, data[5] = {0.0};
    double d = -4.0;
    mk_vfit_model m = {1,1,1,&p,&r,&d,NULL};
    mk_vfit_work w = {0};
    int status = mk_vfit_work_init(&w,&m,5);
    if (!status) status = mk_vfit_fit(&m,5,omega,data,3,1,&w);
    double err = status ? HUGE_VAL : fmax(cabs(p+2.0),fmax(cabs(r),fabs(d)));
    CHECK(err == 0.0, "identically zero response, retained pole and zero coefficients max error %.9g <= 0", err);
    p=-2.0; r=-3.0; d=-4.0;
    for (int i=0; i<5; ++i) data[i]=1.25;
    status = mk_vfit_fit(&m,5,omega,data,1,0,&w);
    int missed = status != -1 || p != -2.0 || r != -3.0 || d != -4.0;
    CHECK(!missed, "constant exact data with free D and unidentifiable pole: missed rejection or changed output %d <= 0",missed);
    for (int i=0; i<5; ++i) data[i]=1.0/(zpair(0.0,omega[i])-0.5);
    status = mk_vfit_fit(&m,5,omega,data,1,0,&w);
    err = status ? HUGE_VAL : cabs(p+0.5);
    CHECK(err < 1e-13, "right-half-plane root after relocation, reflected pole absolute error %.9g < 1e-13",err);
    mk_vfit_work_free(&w);
}

static void frequency_units(void)
{
    double err=0.0;
    for (int exp = -500; exp <= 500; exp += 1000) {
        double unit = scalbn(1.0,exp), gain=scalbn(1.0,exp/2);
        double omega[6];
        double complex p=-0.35*unit, r=0.0, data[6];
        mk_vfit_model m={1,1,1,&p,&r,NULL,NULL};
        for (int i=0; i<6; ++i) {
            double f=0.25*i;
            omega[i]=unit*f;
            data[i]=2.0*gain/(1.0+zpair(0.0,f));
        }
        mk_vfit_work w={0};
        int status=mk_vfit_work_init(&w,&m,6);
        if (!status) status=mk_vfit_fit(&m,6,omega,data,1,1,&w);
        err=status ? HUGE_VAL : fmax(err,fmax(cabs(p/unit+1.0),cabs(r/unit/gain-2.0)));
        mk_vfit_work_free(&w);
    }
    CHECK(err < 1e-13, "pole and residue scaling for frequency multipliers 2^-500 and 2^500, max normalized error %.9g < 1e-13",err);
}

int main(void)
{
    seeds_and_roots();
    one_step();
    fixed_and_errors();
    identifiability();
    frequency_units();
    exact_family(4,60,4,0,0);
    exact_family(12,85,2,1,0);
    exact_family(40,136,2,1,0);
    noisy();
    t_state=0xfb96379ac42d0d9bULL;
    exact_family(40,168,2,1,1);
    return wrong;
}
