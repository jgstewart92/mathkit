/* Frequency-domain material laws, coupled edge balances and full-wave tests. */
#include "../include/mk_fdtd_disp.h"
#include "t.h"
#include <float.h>
#include <string.h>

static void disp_row(const char *name, double error, double bound)
{
    CHECK(isfinite(error) && error >= 0.0 && error <= bound,
          "%s: %.12g (bound %.12g)", name, error, bound);
}

#include "fdtd_ade_checks.h"
#include "fdtd_sibc_checks.h"

static void ds_paper(double omega, double *real, double *loss)
{
    /* Djordjevic et al., p. 665, eq. (5) and the parameters printed for Fig. 4.
       Here loss excludes the independently specified DC conductivity. */
    const double scale = 0.14 / log(10.0);
    *real = 4.27 + scale * log(hypot(1e12,omega) / hypot(1e4,omega));
    *loss = scale * (atan2(omega,1e4) - atan2(omega,1e12));
}

static void ds_response(const mk_fdtd_pole *p, int count, double high, double omega,
                        double *real, double *loss)
{
    *real = high;
    *loss = 0.0;
    for (int i = 0; i < count; ++i) {
        double x = omega*p[i].tau;
        double y = p[i].delta_eps/(1.0 + x*x);
        *real += y;
        *loss += y*x;
    }
}

static void ds_checks(void)
{
    enum { coarse=64, fine=128 };
    const double ref = 1e8, wref = 2*T_PI*ref, sigma = 80e-12;
    double er, ei;
    ds_paper(wref,&er,&ei);
    double total = ei + sigma/(MK_FDTD_EPS0*wref);
    mk_fdtd_pole p[fine];
    for (int n = coarse; n <= fine; n *= 2) {
        double high, de = 0.0, dl = 0.0, anchor = 0.0;
        if (!mk_fdtd_ds_fit(1e4/(2*T_PI),1e12/(2*T_PI),ref,er,total/er,sigma,p,(size_t)n,&high)) {
            de = dl = anchor = HUGE_VAL;
        } else {
            for (int i = 0; i <= 100; ++i) {
                double omega = pow(10.0,3.0+i*0.1);
                double e, l, r, s;
                ds_paper(omega,&e,&l);
                ds_response(p,n,high,omega,&r,&s);
                de = fmax(de,fabs(e-r));
                dl = fmax(dl,fabs(s/l-1.0));
            }
            double r, s;
            ds_response(p,n,high,wref,&r,&s);
            anchor = fmax(fabs(r/er-1.0),fabs((s+sigma/(MK_FDTD_EPS0*wref))/total-1.0));
        }
        disp_row(n == coarse ? "64-pole dielectric absolute permittivity error" :
                                "128-pole dielectric absolute permittivity error",de,n == coarse ? 2e-4 : 5e-5);
        disp_row(n == coarse ? "64-pole dielectric relative relaxation loss error" :
                                "128-pole dielectric relative relaxation loss error",dl,n == coarse ? 0.004 : 0.001);
        disp_row(n == coarse ? "64-pole dielectric relative error at fit frequency" :
                                "128-pole dielectric relative error at fit frequency",anchor,2e-14);
    }
    mk_fdtd_pole held[2] = {{.kind=MK_FDTD_LORENTZ,.omega=19.0}, {.delta_eps=7.0}};
    mk_fdtd_pole saved[2];
    memcpy(saved,held,sizeof saved);
    double kept_high=77.0;
    double tiny = nextafter(0.0,1.0);
    const double cases[][6] = {
        {2,1,1.5,3,0.1,0}, {1,1,1,3,0.1,0}, {0,2,1,3,0.1,0}, {1,2,0,3,0.1,0},
        {1,2,1,-1,0.1,0}, {1,2,1,3,-0.1,0}, {1,2,1,3,0.1,-1}, {1,2,1,3,0.1,1},
        {1,2,1,1,10,0}, {tiny,4*tiny,1,3,0.1,0}, {1,2,1,DBL_MAX,DBL_MAX,0}
    };
    int invalid = 0;
    for (size_t i=0; i<sizeof cases/sizeof cases[0]; ++i) {
        const double *v=cases[i];
        invalid += mk_fdtd_ds_fit(v[0],v[1],v[2],v[3],v[4],v[5],held,2,&kept_high);
    }
    invalid += mk_fdtd_ds_fit(1,2,1,3,0.1,0,held,0,&kept_high);
    invalid += mk_fdtd_ds_fit(1,2,1,3,0.1,0,held,SIZE_MAX,&kept_high);
    invalid += mk_fdtd_ds_fit(1,2,1,3,0.1,0,NULL,2,&kept_high);
    invalid += mk_fdtd_ds_fit(1,2,1,3,0.1,0,held,2,NULL);
    invalid += memcmp(saved,held,sizeof held)!=0 || kept_high!=77.0;
    int ok = mk_fdtd_ds_fit(1.0,nextafter(1.0,2.0),1,3,0,0,held,1,&kept_high);
    invalid += !ok || kept_high!=3.0 || held[0].delta_eps!=0.0;
    ok = mk_fdtd_ds_fit(1e-250,1e250,1,3,0,0,held,2,&kept_high);
    invalid += !ok || kept_high!=3.0 || !(held[0].tau>held[1].tau);
    disp_row("invalid dielectric fits and limiting-band cases mishandled",(double)invalid,0.0);
}

static void mix_config(mk_fdtd_config *c)
{
    static const double width[] = {0.007,0.011};
    *c=(mk_fdtd_config){.n={2,2,2},.spacing={width,width,width},.courant=0.7};
    for (int f=0; f<6; ++f) c->face[f]=MK_FDTD_PMC;
}

static void bad_mass(const void *ctx, const mk_fdtd *s, double *mass)
{
    (void)ctx;
    mass[mk_fdtd_index(s,0,1,1)] = -0.01*MK_FDTD_EPS0;
}

static void count_release(void *ctx) { ++*(int *)ctx; }

/* Impose the same E samples on four grids. Their curls and base displacement
   currents agree, so the difference of terminal currents isolates each law. */
static double additive_current(const mk_fdtd_config *cfg, const mk_fdtd_pole *pole,
                               const mk_fdtd_sibc_config *wall)
{
    mk_fdtd s[4]={0};
    double result=HUGE_VAL, residual=0.0, peak=0.0, previous=0.0;
    for (int g=0; g<4; ++g) {
        if (!mk_fdtd_init(&s[g],cfg)) goto done;
        if ((g&1) && !mk_fdtd_set_poles(&s[g],pole,1)) goto done;
        if ((g&2) && !mk_fdtd_set_sibc(&s[g],wall)) goto done;
    }
    mk_fdtd_excitation drive[54];
    size_t count=0, driven=0;
    for (int c=0; c<3; ++c)
        for (int i=0; i<3-(c==0); ++i)
            for (int j=0; j<3-(c==1); ++j)
                for (int k=0; k<3-(c==2); ++k) {
                    if (c==0 && i==0 && j==0 && k==1) driven=count;
                    drive[count++]=(mk_fdtd_excitation){.component=c,.at={i,j,k},.hard=1};
                }
    for (int t=0; t<37; ++t) {
        double e=sin(0.37*t)+0.5*sin(0.91*t), current[4];
        drive[driven].value=e;
        for (int g=0; g<4; ++g) {
            mk_fdtd_terminal term={.port={.axis=0,.start={0,0,1},.count=1},
                                   .voltage=0.5*s[g].d_[0][0]*(e+previous)};
            if (!mk_fdtd_step_ports(&s[g],&term,1,drive,count)) goto done;
            current[g]=term.current;
            if (!isfinite(current[g])) goto done;
            peak=fmax(peak,fabs(current[g]));
        }
        residual=fmax(residual,fabs((current[3]-current[2])-(current[1]-current[0])));
        previous=e;
    }
    if (peak>0.0) result=residual/peak;
done:
    for (int g=0; g<4; ++g) mk_fdtd_free(&s[g]);
    return result;
}

static void coupled_checks(void)
{
    mk_fdtd s[4] = {0};
    mk_fdtd_config cfg;
    int released=0;
    mix_config(&cfg);
    for (int i=0; i<4; ++i)
        if (!mk_fdtd_init(&s[i],&cfg)) goto failed;
    mk_fdtd_sibc_config wall = {.f_min=1e7,.f_max=1e10,.poles=12,
                               .sigma={[2]=5.8e7},.mu_r={[2]=1.0}};
    size_t u = mk_fdtd_index(s,0,0,1);
    double base = s[0].drive_[0][u];
    if (!mk_fdtd_set_sibc(&s[1],&wall)) goto failed;
    double surface = s[1].drive_[0][u];
    double relative = base/surface - 1.0;
    /* Choose a synthetic Debye strength with loading comparable to this wall. */
    mk_fdtd_pole pole = {.kind=MK_FDTD_DEBYE,.delta_eps=5.0*relative,.tau=2*s[0].dt};
    if (!mk_fdtd_set_poles(&s[0],&pole,1)) goto failed;
    double bulk = s[0].drive_[0][u];
    if (!mk_fdtd_set_poles(&s[2],&pole,1) || !mk_fdtd_set_sibc(&s[2],&wall) ||
        !mk_fdtd_set_sibc(&s[3],&wall) || !mk_fdtd_set_poles(&s[3],&pole,1)) goto failed;
    double combined = 1.0/(1.0/bulk + 1.0/surface - 1.0/base);
    double joint = fmax(fabs(s[2].drive_[0][u]/combined-1.0),fabs(s[3].drive_[0][u]/combined-1.0));
    if (!(relative > 0 && bulk < base)) joint=HUGE_VAL;
    if (!mk_fdtd_set_sibc(&s[3],NULL) || !mk_fdtd_set_poles(&s[3],NULL,0)) goto failed;
    joint=fmax(joint,fabs(s[3].drive_[0][u]/base-1.0));
    if (!mk_fdtd_set_sibc(&s[3],&wall) || !mk_fdtd_set_poles(&s[3],&pole,1)) goto failed;
    double order=0.0;
    double dx=s[2].d_[0][0], area=s[2].dual_[1][0]*s[2].dual_[2][1];
    double resistance=0.5*dx*combined/area, port_error=0.0;
    for (int i=0; i<20; ++i) {
        for (int g=2; g<=3; ++g) {
            mk_fdtd_terminal t={.port={.axis=0,.start={0,0,1},.count=1,.resistance=resistance},
                                .voltage=i==0 ? 1.0 : 0.0};
            if (!mk_fdtd_step_ports(&s[g],&t,1,NULL,0)) goto failed;
            if (!i) {
                double current=1.0/(resistance+0.5*dx*combined/area);
                port_error=fmax(port_error,fabs(t.current/current-1.0));
                port_error=fmax(port_error,fabs(s[g].field[0][u]/(current*combined/area)-1.0));
            }
        }
        for (int c=0; c<6; ++c)
            if (memcmp(s[2].field[c],s[3].field[c],s[2].sites*sizeof(double))) order=1.0;
    }
    disp_row("bulk and surface contributions to one edge and its port",fmax(joint,port_error),3e-14);
    disp_row("fields after reversing bulk and wall attachment order",fmax(order,joint),3e-14);
    disp_row("bulk and surface history currents add on a driven edge",additive_current(&cfg,&pole,&wall),3e-13);
    {
        const double old=s[1].drive_[0][u];
        mk_fdtd_effect_ invalid={.ctx=&released,.release=count_release,.load=bad_mass};
        int bad=mk_fdtd_bind_(&s[1],&s[1].material_,invalid);
        int damaged = bad || s[1].drive_[0][u]!=old || released;
        mk_fdtd_free(&s[1]);  /* any accepted test callback still has a live owner */
        if (!mk_fdtd_init(&s[1],&cfg)) goto failed;
        mk_fdtd_effect_ owner={.ctx=&released,.release=count_release};
        released=0;
        if (!mk_fdtd_bind_(&s[1],&s[1].material_,owner) || !mk_fdtd_bind_(&s[1],&s[1].wall_,owner)) goto failed;
        cfg.courant=0.0;
        damaged += mk_fdtd_init(&s[1],&cfg) || released;
        cfg.courant=0.7;
        damaged += !mk_fdtd_init(&s[1],&cfg) || released!=2;
        disp_row("load rollback and grid replacement ownership errors",(double)damaged,0.0);
    }
    goto done;
failed:
    disp_row("coupled edge setup or update errors",1.0,0.0);
done:
    for (int i=0; i<4; ++i) mk_fdtd_free(&s[i]);
}

int main(void)
{
    ds_checks();
    ade_checks();
    sibc_checks();
    coupled_checks();
    return wrong;
}
