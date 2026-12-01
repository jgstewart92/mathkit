#ifndef MK_TEST_FDTD_ADE_CHECKS_H
#define MK_TEST_FDTD_ADE_CHECKS_H

#include <complex.h>
#include <stdio.h>
#include <string.h>

#define ADE_PI_ 3.14159265358979323846
#define ADE_I_ ((double complex)_Complex_I)
#ifndef MK_TEST_FDTD_ADE_REFINEMENT
#define MK_TEST_FDTD_ADE_REFINEMENT 1
#endif

static double ade_max_error_(double current, double value)
{
    if (!isfinite(value)) return HUGE_VAL;
    return fmax(current,fabs(value));
}

/* One transverse cell between PEC plates, PMC side faces, E parallel to z. */
static int ade_line_(mk_fdtd *s, int nx, double dx, const double *epsilon, int left)
{
    double transverse = .032;
    double *axial = malloc((size_t)nx*sizeof *axial);
    if (!axial) return 0;
    for (int i = 0; i < nx; ++i) axial[i] = dx;
    mk_fdtd_config cfg = {.n={nx,1,1}, .spacing={axial,&transverse,&transverse},
        .face={left,MK_FDTD_PEC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PEC,MK_FDTD_PEC},
        .eps_r=epsilon,.courant=0.93};
    int ok = mk_fdtd_init(s,&cfg);
    free(axial);
    return ok;
}

static int ade_pulse_(mk_fdtd *s, int at, int hard, double t, double width)
{
    double q = t/width - 8.0;
    double v = exp(-0.5*q*q);
    mk_fdtd_excitation source[2] = {
        {.component=MK_FDTD_EZ,.at={at,0,0},.value=v,.hard=hard},
        {.component=MK_FDTD_EZ,.at={at,1,0},.value=v,.hard=hard}
    };
    return mk_fdtd_step_sources(s,NULL,0.0,source,2);
}

static double complex ade_spectrum_(const double *trace, int steps, double angle)
{
    double complex z = 0.0;
    for (int i = 0; i < steps; ++i)
        z += trace[i]*(cos((i+1)*angle)-ADE_I_*sin((i+1)*angle));
    return z;
}

static void ade_halfspace_(void)
{
    enum { r=MK_TEST_FDTD_ADE_REFINEMENT, ns=365*r, src=188*r, probe=210*r,
           start=238*r, nx=438*r, nf=11 };
    /* The shortest wall-return paths, in cells, exceed the number of steps. */
    const double dx=1e-3/r, lo=MK_FDTD_C0/.420;
    const double tau=1.0/(2.0*ADE_PI_*sqrt(10.0)*lo);
    double epsilon[nx], fraction[nx], incident[ns], reflected[ns];
    mk_fdtd_pole pole = {.kind=MK_FDTD_DEBYE,.tau=tau,.delta_eps=4.0,.fraction=fraction};
    mk_fdtd test={0}, reference={0};
    double error=HUGE_VAL;
    for (int i=0; i<nx; ++i) {
        fraction[i] = i >= start;
        epsilon[i] = i >= start ? 2.5 : 1.0;
    }
    if (!ade_line_(&test,nx,dx,epsilon,MK_FDTD_PEC) ||
        !ade_line_(&reference,nx,dx,NULL,MK_FDTD_PEC) ||
        !mk_fdtd_set_poles(&test,&pole,1)) goto done;
    for (int n=0; n<ns; ++n) {
        double t=(n+1)*test.dt, width=.007/MK_FDTD_C0;
        if (!ade_pulse_(&test,src,0,t,width) || !ade_pulse_(&reference,src,0,t,width)) goto done;
        incident[n] = mk_fdtd_point(&reference,MK_FDTD_EZ,probe,0,0);
        reflected[n] = mk_fdtd_point(&test,MK_FDTD_EZ,probe,0,0) - incident[n];
    }
    error=0.0;
    for (int n=0; n<nf; ++n) {
        double omega = 2.0*ADE_PI_*lo*pow(10.0,(double)n/(nf-1));
        double complex index = csqrt(2.5 + 4.0/(1.0+ADE_I_*(omega*tau)));
        double target = cabs((1.0-index)/(1.0+index));
        double den = cabs(ade_spectrum_(incident,ns,omega*test.dt));
        double num = cabs(ade_spectrum_(reflected,ns,omega*test.dt));
        error = ade_max_error_(error,20.0*log10(num/(den*target)));
#ifdef MK_TEST_FDTD_ADE_SPECTRA
        printf("DEBYE\t%d\t%.17g\t%.17g\t%.17g\n",r,omega/(2.0*ADE_PI_),
               20.0*log10(num/den),20.0*log10(target));
#endif
    }
done:
    disp_row("Debye half-space Fresnel, maximum dB error at 11 frequencies over a decade",error,0.2);
    mk_fdtd_free(&test);
    mk_fdtd_free(&reference);
}

static void ade_lorentz_wave_(void)
{
    enum { r=MK_TEST_FDTD_ADE_REFINEMENT, nx=298*r, ns=520*r, x1=10*r, x2=24*r };
    const double dx=1e-3/r, omega0=2.0*ADE_PI_*MK_FDTD_C0/.090;
    const double gamma=0.55*omega0, length=(x2-x1)*dx;
    const double band[]={0.45,0.60,0.75,0.90,1.0,1.10,1.25,1.45,1.65};
    double epsilon[nx], near_trace[ns], far_trace[ns];
    mk_fdtd_pole pole={.kind=MK_FDTD_LORENTZ,.omega=omega0,.gamma=gamma,.delta_eps=1.6};
    mk_fdtd s={0};
    double speed=HUGE_VAL, attenuation=HUGE_VAL;
    for (int i=0; i<nx; ++i) epsilon[i]=2.0;
    if (!ade_line_(&s,nx,dx,epsilon,MK_FDTD_PMC) || !mk_fdtd_set_poles(&s,&pole,1)) goto done;
    for (int n=0; n<ns; ++n) {
        if (!ade_pulse_(&s,0,1,(n+1)*s.dt,.007/MK_FDTD_C0)) goto done;
        near_trace[n]=mk_fdtd_point(&s,MK_FDTD_EZ,x1,0,0);
        far_trace[n]=mk_fdtd_point(&s,MK_FDTD_EZ,x2,0,0);
    }
    speed=attenuation=0.0;
    for (size_t n=0; n<sizeof band/sizeof *band; ++n) {
        double w=omega0*band[n];
        double complex epsilon_w=2.0+1.6/(1.0-band[n]*band[n]+ADE_I_*(gamma/omega0)*band[n]);
        double complex k=(w/MK_FDTD_C0)*csqrt(epsilon_w);
        double complex ratio=ade_spectrum_(far_trace,ns,w*s.dt)/ade_spectrum_(near_trace,ns,w*s.dt);
        double beta=-carg(ratio)/length, alpha=-log(cabs(ratio))/length;
        speed=ade_max_error_(speed,creal(k)/beta-1.0);
        attenuation=ade_max_error_(attenuation,alpha/(-cimag(k))-1.0);
#ifdef MK_TEST_FDTD_ADE_SPECTRA
        printf("LORENTZ\t%d\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n",r,w/(2.0*ADE_PI_),
               w/beta,w/creal(k),alpha,-cimag(k));
#endif
    }
done:
    disp_row("Lorentz phase velocity, maximum relative error across resonance",speed,0.015);
    disp_row("Lorentz attenuation, maximum relative error across resonance",attenuation,0.025);
    mk_fdtd_free(&s);
}

static void ade_energy_(void)
{
    enum { nx=4, ny=3, nz=2, sites=(nx+1)*(ny+1)*(nz+1), steps=4096 };
    const double h=.01, w0=0.8*MK_FDTD_C0/h, strength=1.7;
    double widths[nx]={h,h,h,h};
    mk_fdtd_config cfg={.n={nx,ny,nz},.spacing={widths,widths,widths},.courant=.86};
    mk_fdtd_pole pole={.kind=MK_FDTD_LORENTZ,.delta_eps=strength,.omega=w0};
    mk_fdtd s={0};
    double p[3][sites]={{0}}, v[3][sites]={{0}}, before[6][sites], volume[6][sites]={{0}};
    double initial=0.0, drift=HUGE_VAL;
    if (!mk_fdtd_init(&s,&cfg) || !mk_fdtd_set_poles(&s,&pole,1)) goto done;
    for (int c=0; c<6; ++c)
        for (int i=0; i<=nx; ++i) for (int j=0; j<=ny; ++j) for (int k=0; k<=nz; ++k) {
            int q[3]={i,j,k};
            if (!mk_fdtd_valid_(&s,c,q) || mk_fdtd_fixed_(&s,c,q)) continue;
            size_t u=mk_fdtd_index(&s,i,j,k);
            double vol=1.0;
            for (int a=0; a<3; ++a) {
                int midpoint=c<3 ? a==c : a!=c-3;
                vol *= midpoint ? s.d_[a][q[a]] : s.dual_[a][q[a]];
            }
            volume[c][u]=vol;
            if (c<3) {
                int b=(c+1)%3, d=(c+2)%3;
                s.field[c][u]=(c+1)*sin(ADE_PI_*q[b]/s.n[b])*sin(ADE_PI_*q[d]/s.n[d]);
            }
        }
    drift=0.0;
    for (int n=0; n<steps; ++n) {
        double twice_energy=0.0;
        for (int c=0; c<6; ++c) memcpy(before[c],s.field[c],sizeof before[c]);
        for (int a=0; a<3; ++a) for (size_t j=0; j<sites; ++j) {
            double e=before[a][j], vscaled=v[a][j]/w0;
            twice_energy+=MK_FDTD_EPS0*volume[a][j]*
                (e*e+(vscaled*vscaled+p[a][j]*p[a][j])/strength);
        }
        if (!mk_fdtd_step(&s,NULL,0.0)) { drift=HUGE_VAL; break; }
        for (int c=3; c<6; ++c) for (size_t j=0; j<sites; ++j)
            twice_energy+=MK_FDTD_MU0*volume[c][j]*before[c][j]*s.field[c][j];
        if (!n) initial=twice_energy;
        drift=ade_max_error_(drift,twice_energy/initial-1.0);
        for (int a=0; a<3; ++a) for (size_t j=0; j<sites; ++j) {
            double half=0.5*s.dt, mean=0.5*(before[a][j]+s.field[a][j]);
            double acceleration=w0*w0*(strength*mean-(p[a][j]+half*v[a][j]))/
                                (1.0+(half*w0)*(half*w0));
            p[a][j] += s.dt*(v[a][j]+half*acceleration);
            v[a][j] += s.dt*acceleration;
        }
    }
done:
    disp_row("closed lossless Lorentz box, maximum relative energy drift in 4096 steps",drift,3e-11);
    mk_fdtd_free(&s);
}

/* Nine ideal series ports impose a spatially uniform E without a magnetic
   field. Their currents measure the local material admittance after the hard
   field sources used for startup have gone away. */
static void ade_current_(int mixed)
{
    const double dx[]={.001,.003}, dy[]={.002,.001}, dz=.001, er=2.5, sigma=0.4;
    const double epsilon[]={er,er,er,er}, conductivity[]={sigma,sigma,sigma,sigma};
    const double xw[3][2]={{1,0},{.25,.75},{0,1}}, yw[3][2]={{1,0},{2.0/3.0,1.0/3.0},{0,1}};
    const double xdual[]={.0005,.002,.0015}, ydual[]={.001,.0015,.0005};
    const double fractions[3][4]={{1,.2,.4,.8},{0,.8,1,.4},{.6,.2,0,.9}};
    double fraction[3][4];
    memcpy(fraction,fractions,sizeof fraction);
    mk_fdtd_config cfg={.n={2,2,1},.spacing={dx,dy,&dz},.eps_r=epsilon,.sigma_e=conductivity,
        .face={MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PEC,MK_FDTD_PEC},.courant=.89};
    mk_fdtd s={0};
    mk_fdtd_terminal ports[9]={0};
    mk_fdtd_excitation sources[9];
    double error=HUGE_VAL, theta=2.0*ADE_PI_/32.0;
    if (!mk_fdtd_init(&s,&cfg)) goto done;
    double dt=s.dt, tau=3.0*dt, wr=.27/dt, gl=.18/dt, wp=.32/dt, gd=.13/dt;
    mk_fdtd_pole poles[3]={
        {.kind=MK_FDTD_DEBYE,.delta_eps=1.2,.tau=tau,.fraction=fraction[0]},
        {.kind=MK_FDTD_LORENTZ,.delta_eps=.9,.omega=wr,.gamma=gl,.fraction=fraction[1]},
        {.kind=MK_FDTD_DRUDE,.omega=wp,.gamma=gd,.fraction=mixed ? fraction[2] : NULL}
    };
    if (!mk_fdtd_set_poles(&s,mixed ? poles : poles+2,mixed ? 3u : 1u)) goto done;
    memset(fraction,0,sizeof fraction);
    memset(poles,0,sizeof poles);
    double w=(2.0/dt)*tan(0.5*theta);
    double complex chi[3]={
        1.2/(1.0+ADE_I_*w*tau),
        .9*wr*wr/(wr*wr-w*w+ADE_I_*w*gl),
        (wp/w)*(wp/(-w+ADE_I_*gd))
    };
    for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) {
        int u=3*i+j;
        sources[u]=(mk_fdtd_excitation){.component=MK_FDTD_EZ,.at={i,j,0},.hard=1};
        ports[u].port=(mk_fdtd_port){.axis=MK_FDTD_EZ,.start={i,j,0},.count=1};
    }
    enum { startup=512, measure=32 };
    for (int n=0; n<startup; ++n) {
        for (int j=0; j<9; ++j) sources[j].value=sin(theta*(n+1));
        if (!mk_fdtd_step_sources(&s,NULL,0.0,sources,9)) goto done;
    }
    error=0.0;
    for (int n=startup; n<startup+measure; ++n) {
        double phase=theta*(n+.5), vavg=dz*cos(theta*.5)*sin(phase);
        for (int j=0; j<9; ++j) ports[j].voltage=vavg;
        if (!mk_fdtd_step_ports(&s,ports,9,NULL,0)) { error=HUGE_VAL; break; }
        for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) {
            double complex susceptibility=0.0;
            for (int l=mixed ? 0 : 2; l<3; ++l) {
                double weight=1.0;
                if (mixed) {
                    weight=0.0;
                    for (int a=0; a<2; ++a) for (int b=0; b<2; ++b)
                        weight+=xw[i][a]*yw[j][b]*fractions[l][2*a+b];
                }
                susceptibility += weight*chi[l];
            }
            double complex y=sigma+ADE_I_*w*MK_FDTD_EPS0*(er+susceptibility);
            double want=cos(0.5*theta)*(creal(y)*sin(phase)+cimag(y)*cos(phase));
            double current_density=ports[3*i+j].current/(xdual[i]*ydual[j]);
            error=ade_max_error_(error,(current_density-want)/cabs(y));
        }
    }
done:
    disp_row(mixed ? "graded Debye, Lorentz and Drude mixture, port current phasor error" :
                     "Drude collision law, port current phasor error after driven startup",error,3e-11);
    mk_fdtd_free(&s);
}

static void ade_binding_(void)
{
    double h=.01;
    mk_fdtd_config cfg={.n={1,1,1},.spacing={&h,&h,&h},.courant=.85,
        .face={MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PEC,MK_FDTD_PEC}};
    mk_fdtd s={0};
    mk_fdtd_pole valid={.kind=MK_FDTD_DEBYE,.delta_eps=3.0,.tau=1e-10};
    double error=HUGE_VAL;
    if (!mk_fdtd_init(&s,&cfg)) goto done;
    double base=s.drive_[2][0];
    if (!mk_fdtd_set_poles(&s,&valid,1)) goto done;
    double loaded=s.drive_[2][0];
    int wrongs=!(loaded<base);
    double bad_fraction[]={1.25,-0.1,(double)NAN};
    mk_fdtd_pole bad[]={
        {.kind=-1}, {.kind=MK_FDTD_DEBYE,.tau=0.0,.delta_eps=1.0},
        {.kind=MK_FDTD_DEBYE,.tau=1e-10,.delta_eps=-1.0},
        {.kind=MK_FDTD_DEBYE,.tau=1e-10,.delta_eps=(double)NAN},
        {.kind=MK_FDTD_LORENTZ,.omega=0.0,.delta_eps=1.0},
        {.kind=MK_FDTD_LORENTZ,.omega=1e10,.gamma=-0.1,.delta_eps=1.0},
        {.kind=MK_FDTD_DRUDE,.omega=-1.0,.gamma=1e10},
        {.kind=MK_FDTD_DRUDE,.omega=1e10,.gamma=(double)NAN}
    };
    for (size_t j=0; j<sizeof bad/sizeof *bad; ++j) wrongs+=mk_fdtd_set_poles(&s,&bad[j],1);
    for (size_t j=0; j<sizeof bad_fraction/sizeof *bad_fraction; ++j) {
        mk_fdtd_pole p=valid;
        p.fraction=&bad_fraction[j];
        wrongs+=mk_fdtd_set_poles(&s,&p,1);
    }
    wrongs+=mk_fdtd_set_poles(&s,NULL,1) + mk_fdtd_set_poles(&s,&valid,SIZE_MAX);
    wrongs+=s.drive_[2][0]!=loaded;
    wrongs+=!mk_fdtd_set_poles(&s,NULL,0);
    wrongs+=s.drive_[2][0]!=base;
    double zero=0.0;
    mk_fdtd_pole p=valid;
    p.fraction=&zero;
    wrongs+=!mk_fdtd_set_poles(&s,&p,1);
    wrongs+=s.drive_[2][0]!=base;
    p=valid; p.delta_eps=0.0;
    wrongs+=!mk_fdtd_set_poles(&s,&p,1);
    wrongs+=s.drive_[2][0]!=base;
    wrongs+=!mk_fdtd_set_poles(&s,&valid,1);
    wrongs+=s.drive_[2][0]!=loaded;
    wrongs+=!mk_fdtd_step(&s,NULL,0.0);
    wrongs+=mk_fdtd_set_poles(&s,NULL,0);
    wrongs+=s.drive_[2][0]!=loaded;
    error=(double)wrongs;
done:
    disp_row("pole binding rejects invalid inputs and preserves or restores the edge response",error,0.0);
    mk_fdtd_free(&s);
}

static void ade_checks(void)
{
    ade_halfspace_();
    ade_lorentz_wave_();
    ade_energy_();
    ade_current_(0);
    ade_current_(1);
    ade_binding_();
}

#undef ADE_I_
#undef ADE_PI_
#endif
