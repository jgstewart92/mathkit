/* Copper parallel plates. A broadband launch supplies all frequencies from
   one Yee run. Three axial voltage probes separate propagation from end
   reflections without assuming a matched port. */
#ifndef MK_TEST_FDTD_SIBC_CHECKS_H
#define MK_TEST_FDTD_SIBC_CHECKS_H
#include <complex.h>

enum { SIBC_NF = 13 };
typedef struct {
    double hz[SIBC_NF], alpha[SIBC_NF], exact[SIBC_NF];
    int steps;
} sibc_spectrum;

static int sibc_line(int ppw, int nz, int poles, double window, double decay,
                     int copper, sibc_spectrum *out)
{
    const double pi = 3.14159265358979323846, lo = 1e9, hi = 1e10;
    const double sigma = 5.8e7, gap = 0.003, width = 0.009;
    int nx = 3*ppw, center = nx/2 + 2, ok = 0, offset[SIBC_NF];
    double dx[256], dz[8];
    if (nx > 256 || nz < 1 || nz > 8 || ppw < 8) return 0;
    mk_fdtd s = {0};
    mk_fdtd_config grid = {.n={nx,1,nz},.courant=0.92,.spacing={dx,&width,dz}};
    grid.face[2] = grid.face[3] = MK_FDTD_PMC;
    if (copper) grid.face[4] = grid.face[5] = MK_FDTD_PMC;
    for (int i = 0; i < nx; ++i) dx[i] = MK_FDTD_C0/(hi*ppw);
    for (int k = 0; k < nz; ++k) dz[k] = gap/nz;
    if (!mk_fdtd_init(&s,&grid)) return 0;
    if (copper) {
        mk_fdtd_sibc_config w = {.f_min=lo,.f_max=hi,.poles=poles};
        w.sigma[4] = w.sigma[5] = sigma;
        w.mu_r[4] = w.mu_r[5] = 1.0;
        if (!mk_fdtd_set_sibc(&s,&w)) goto done;
    }
    for (int j = 0; j <= 1; ++j)
        for (int k = 0; k < nz; ++k)
            if (!mk_fdtd_source(&s,MK_FDTD_EZ,nx/12,j,k,1.0,1)) goto done;
    double complex factor[2][SIBC_NF], power[2][SIBC_NF], v[2][SIBC_NF][3] = {{{0.0}}};
    double delta = 2.0*pi*lo*window;
    for (int f = 0; f < SIBC_NF; ++f) {
        double hz = lo*pow(hi/lo,(double)f/(SIBC_NF-1));
        out->hz[f] = hz;
        out->exact[f] = sqrt(pi*hz*MK_FDTD_MU0/sigma)/(gap*sqrt(MK_FDTD_MU0/MK_FDTD_EPS0));
        int d = (int)lround(MK_FDTD_C0/(8.0*hz*dx[0]));
        offset[f] = d < nx/4 ? d : nx/4;
        for (int a = 0; a < 2; ++a) {
            double complex z = (a+1)*delta + (double complex)I*(2.0*pi*hz);
            factor[a][f] = cexp(-s.dt*z);
            power[a][f] = 1.0;
        }
    }
    out->steps = (int)ceil(decay/(s.dt*delta));
    for (int n = 0; n < out->steps; ++n) {
        if (!mk_fdtd_step(&s,NULL,0.0)) goto done;
        for (int f = 0; f < SIBC_NF; ++f) {
            double value[3];
            for (int p = 0; p < 3; ++p) {
                int x = center + (p-1)*offset[f];
                value[p] = mk_fdtd_voltage(&s,MK_FDTD_EZ,x,0,0,nz);
                if (!isfinite(value[p])) goto done;
            }
            for (int a = 0; a < 2; ++a) {
                power[a][f] *= factor[a][f];
                for (int p = 0; p < 3; ++p) v[a][f][p] += power[a][f]*value[p];
            }
        }
    }
    for (int f = 0; f < SIBC_NF; ++f) {
        double excess[2];
        for (int a = 0; a < 2; ++a) {
            double complex z = (a+1)*delta + (double complex)I*(2.0*pi*out->hz[f]);
            double complex ratio = (v[a][f][0]+v[a][f][2])/(2.0*v[a][f][1]);
            double measured = creal(cacosh(ratio))/(dx[0]*offset[f]);
            double vacuum = 2.0*creal(casinh((dx[0]/(MK_FDTD_C0*s.dt))*csinh(0.5*s.dt*z)))/dx[0];
            excess[a] = measured-vacuum;
        }
        out->alpha[f] = 2.0*excess[0]-excess[1];
        if (!isfinite(out->alpha[f])) goto done;
    }
    ok = 1;
done:
    mk_fdtd_free(&s);
    return ok;
}

/* One zero-rate pole has q' = sqrt(omega0)*E. A uniform driven E makes
   the first two magnetic curls exactly zero, also on a graded grid. */
static double sibc_edge_balance(void)
{
    const double pi = 3.14159265358979323846;
    double dx[3] = {0.0011,0.0009,0.0014}, dy[2] = {0.0018,0.0012}, dz[2] = {0.0007,0.0014};
    mk_fdtd_config g = {.n={3,2,2},.spacing={dx,dy,dz},.courant=0.82};
    mk_fdtd_sibc_config w = {.f_min=2e9,.f_max=7e9,.poles=1};
    for (int f = 0; f < 6; ++f) {
        g.face[f] = MK_FDTD_PMC;
        w.sigma[f] = 240.0*(1+f);
        w.mu_r[f] = 0.8+f*0.7;
    }
    mk_fdtd s = {0};
    mk_fdtd_excitation drives[90];
    size_t count = 0;
    double worst = HUGE_VAL;
    if (!mk_fdtd_init(&s,&g) || !mk_fdtd_set_sibc(&s,&w)) goto done;
    for (int c = 0; c < 3; ++c)
        for (int i = 0; i <= s.n[0]-(c==0); ++i)
            for (int j = 0; j <= s.n[1]-(c==1); ++j)
                for (int k = 0; k <= s.n[2]-(c==2); ++k) {
                    if (count >= sizeof drives/sizeof *drives || !mk_fdtd_source(&s,c,i,j,k,1.0,1))
                        goto done;
                    drives[count++] = (mk_fdtd_excitation){c,{i,j,k},0.25,1};
                }
    if (!mk_fdtd_step_sources(&s,NULL,0.0,drives,count) || !mk_fdtd_step(&s,NULL,0.0)) goto done;
    double omega = 2.0*pi*sqrt(w.f_min*w.f_max);
    worst = 0.0;
    for (size_t e = 0; e < count; ++e) {
        const mk_fdtd_excitation *src = drives+e;
        double coeff = 0.0;
        for (int a = 0; a < 3; ++a) {
            int q = src->at[a];
            if (a == src->component || (q != 0 && q != g.n[a])) continue;
            int face = 2*a+(q != 0);
            double dual = 0.5*g.spacing[a][q == 0 ? 0 : q-1];
            coeff += sqrt(omega*w.sigma[face]/(MK_FDTD_MU0*w.mu_r[face]))/dual;
        }
        double k = 0.25*s.dt*s.dt*coeff;
        double expected = ((MK_FDTD_EPS0-k)*0.25 - 2.0*k*(1.0+0.25))/(MK_FDTD_EPS0+k);
        double found = mk_fdtd_point(&s,src->component,src->at[0],src->at[1],src->at[2]);
        if (!isfinite(found)) { worst=HUGE_VAL; break; }
        worst = fmax(worst,fabs(expected-found));
    }
done:
    mk_fdtd_free(&s);
    return worst;
}

static double sibc_boundary_inputs(void)
{
    double d[2] = {0.001,0.001};
    mk_fdtd_config g = {.n={2,2,2},.spacing={d,d,d},.courant=0.8};
    g.face[4] = MK_FDTD_PMC;
    mk_fdtd_sibc_config w = {.f_min=1e9,.f_max=1e10,.poles=8};
    w.sigma[4] = 5.8e7; w.mu_r[4] = 1.0;
    mk_fdtd s = {0};
    double error = 1.0;
    if (!mk_fdtd_init(&s,&g) || !mk_fdtd_set_sibc(&s,&w)) goto done;
    void *old = s.wall_.ctx;
    mk_fdtd_sibc_config bad = w;
    bad.sigma[0] = 1e6; bad.mu_r[0] = 1.0;
    if (mk_fdtd_set_sibc(&s,&bad) || s.wall_.ctx != old) goto done;
    bad = w; bad.f_max = bad.f_min;
    if (mk_fdtd_set_sibc(&s,&bad) || s.wall_.ctx != old) goto done;
    bad = w; bad.mu_r[4] = 0.0;
    if (mk_fdtd_set_sibc(&s,&bad) || s.wall_.ctx != old) goto done;
    bad = w; bad.sigma[4] = (double)NAN;
    if (mk_fdtd_set_sibc(&s,&bad) || s.wall_.ctx != old) goto done;
    bad = w; bad.poles = 0;
    if (mk_fdtd_set_sibc(&s,&bad) || s.wall_.ctx != old) goto done;
    if (!mk_fdtd_set_sibc(&s,NULL) || s.wall_.ctx || !mk_fdtd_set_sibc(&s,&w)) goto done;
    bad = (mk_fdtd_sibc_config){0};
    if (!mk_fdtd_set_sibc(&s,&bad) || s.wall_.ctx) goto done;
    error = 0.0;
done:
    mk_fdtd_free(&s);
    return error;
}

/* Four identical terminals impose a spatially uniform E on a single cell.
   Faraday's circulation vanishes. After the displacement current is removed
   from a terminal, its remaining current per wall width is the sheet K. */
static double sibc_surface_response(void)
{
    const double pi = 3.14159265358979323846, side = 0.001, sigma = 5.8e7;
    mk_fdtd_config g = {.n={1,1,1},.spacing={&side,&side,&side},.courant=0.85};
    for (int f = 0; f < 6; ++f) g.face[f] = MK_FDTD_PMC;
    mk_fdtd_sibc_config w = {.f_min=1e9,.f_max=1e10,.poles=8};
    w.sigma[4] = w.sigma[5] = sigma;
    w.mu_r[4] = w.mu_r[5] = 1.0;
    mk_fdtd s = {0};
    double worst = HUGE_VAL;
    if (!mk_fdtd_init(&s,&g) || !mk_fdtd_set_sibc(&s,&w)) goto done;
    mk_fdtd_terminal port[4] = {0};
    for (int j = 0; j < 2; ++j)
        for (int k = 0; k < 2; ++k)
            port[2*j+k].port = (mk_fdtd_port){MK_FDTD_EX,{0,j,k},1,0.0};
    double complex unit[SIBC_NF], phase[SIBC_NF], ehat[SIBC_NF] = {0.0}, khat[SIBC_NF] = {0.0};
    double hz[SIBC_NF];
    for (int f = 0; f < SIBC_NF; ++f) {
        hz[f] = w.f_min*pow(w.f_max/w.f_min,(double)f/(SIBC_NF-1));
        unit[f] = cexp(-(double complex)I*(2.0*pi*hz[f]*s.dt));
        phase[f] = 1.0;
    }
    double tau = tan(pi/(2*w.poles-1));
    double slowest = 2.0*pi*sqrt(w.f_min*w.f_max)*tau*tau;
    int samples = (int)ceil(35.0/(slowest*s.dt));
    for (int n = 0; n < samples; ++n) {
        double mid = n == 0 ? 0.5 : n == 2 ? -0.5 : 0.0;
        double old = mk_fdtd_point(&s,MK_FDTD_EX,0,0,0);
        for (int p = 0; p < 4; ++p) port[p].voltage = side*mid;
        if (!mk_fdtd_step_ports(&s,port,4,NULL,0)) goto done;
        double now = mk_fdtd_point(&s,MK_FDTD_EX,0,0,0);
        double density = port[0].current/(0.25*side*side);
        double sheet = (density - MK_FDTD_EPS0*(now-old)/s.dt)*(0.5*side);
        for (int f = 0; f < SIBC_NF; ++f) {
            ehat[f] += phase[f]*(0.5*(old+now));
            khat[f] += phase[f]*sheet;
            phase[f] *= unit[f];
        }
    }
    worst = 0.0;
    for (int f = 0; f < SIBC_NF; ++f) {
        double omega = 2.0*tan(pi*hz[f]*s.dt)/s.dt;
        double complex exact = sqrt(sigma/MK_FDTD_MU0)/csqrt((double complex)I*omega);
        double err = cabs((khat[f]/ehat[f])/exact-1.0);
        if (!isfinite(err)) { worst=HUGE_VAL; break; }
        worst = fmax(worst,err);
    }
done:
    mk_fdtd_free(&s);
    return worst;
}

static void sibc_checks(void)
{
    disp_row("SIBC graded faces and corners, driven midpoint balance",sibc_edge_balance(),3e-13);
    disp_row("SIBC boundary inputs and replacement",sibc_boundary_inputs(),0.0);
    disp_row("SIBC terminal sheet admittance, complex relative error",sibc_surface_response(),0.001);
    sibc_spectrum result;
    double worst = HUGE_VAL;
    if (sibc_line(32,1,8,0.07,27.0,1,&result)) {
        worst = 0.0;
        for (int f = 0; f < SIBC_NF; ++f)
            worst = fmax(worst,fabs(result.alpha[f]/result.exact[f]-1.0));
    }
    disp_row("parallel plates, 1 to 10 GHz conductor attenuation, relative error",worst,0.02);
}
#endif
