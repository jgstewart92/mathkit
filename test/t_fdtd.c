/* Closed-box modes and energy, pulse reflection in a guide, a dielectric
   half-space, and a lumped parallel-plate termination. Use --bad for the
   physical negative controls and --spectra for each measured frequency. */
#include "../include/mk_fdtd.h"
#include "t.h"
#include "fdtd_checks.h"
#include <string.h>

static const double cell = 0.001;
static const double courant = 0.90;
enum fixture { CAVITY, NORMAL, OBLIQUE, DIELECTRIC, PLATES };

static int uniform_grid(mk_fdtd *s, const int n[3], double width_y,
                        enum fixture kind, int end_wall, int dielectric_from,
                        double epsilon, double conductivity)
{
    mk_fdtd_config cfg = {0};
    double *width[3] = {NULL, NULL, NULL}, *eps = NULL, *sig = NULL;
    size_t cells = (size_t)n[0] * (size_t)n[1] * (size_t)n[2];
    int ok = 0;
    cfg.courant = courant;
    for (int d = 0; d < 3; ++d) {
        cfg.n[d] = n[d];
        width[d] = malloc((size_t)n[d] * sizeof *width[d]);
        if (!width[d]) goto done;
        for (int q = 0; q < n[d]; ++q) width[d][q] = d == 1 ? width_y : cell;
        cfg.spacing[d] = width[d];
    }
    if (kind != CAVITY && kind != OBLIQUE) cfg.face[2] = cfg.face[3] = MK_FDTD_PMC;
    cfg.face[1] = end_wall;
    if (end_wall == MK_FDTD_CPML) {
        const int depth = 16;
        const double eta = sqrt(MK_FDTD_MU0 / MK_FDTD_EPS0);
        cfg.pml[1] = (mk_fdtd_pml){depth, 3.0, -4.0 * log(1e-5) / (eta * depth * cell),
                                   3.0, 0.02 * MK_FDTD_C0 * MK_FDTD_EPS0 / cell};
    }
    if (epsilon != 1.0) {
        eps = malloc(cells * sizeof *eps);
        if (!eps) goto done;
        for (int i = 0; i < n[0]; ++i)
            for (int j = 0; j < n[1]; ++j)
                for (int k = 0; k < n[2]; ++k)
                    eps[((size_t)i * n[1] + j) * n[2] + k] = i >= dielectric_from ? epsilon : 1.0;
        cfg.eps_r = eps;
    }
    if (conductivity != 0.0) {
        sig = malloc(cells * sizeof *sig);
        if (!sig) goto done;
        for (size_t p = 0; p < cells; ++p) sig[p] = conductivity;
        cfg.sigma_e = sig;
    }
    ok = mk_fdtd_init(s, &cfg);
done:
    for (int d = 0; d < 3; ++d) free(width[d]);
    free(eps);
    free(sig);
    return ok;
}

/* A field parallel to axis a, constant in that direction, has zero discrete
   divergence. Sinusoids on the node coordinates of the other axes obey PEC. */
static void cavity_mode(mk_fdtd *s, int a, int mb, int md, double amplitude)
{
    int b = (a+1)%3, d = (a+2)%3;
    int q[3];
    for (q[a] = 0; q[a] < s->n[a]; ++q[a])
        for (q[b] = 1; q[b] < s->n[b]; ++q[b])
            for (q[d] = 1; q[d] < s->n[d]; ++q[d]) {
                size_t u = mk_fdtd_index(s,q[0],q[1],q[2]);
                s->field[a][u] += amplitude * sin(T_PI*mb*q[b]/s->n[b]) *
                                             sin(T_PI*md*q[d]/s->n[d]);
            }
}

static void cavity_frequency(int a, int mb, int md, int bad)
{
    const int n[3] = {8,7,6};
    int b = (a+1)%3, d = (a+2)%3;
    mk_fdtd s = {0};
    double err = HUGE_VAL, measured = (double)NAN, exact = (double)NAN;
    if (uniform_grid(&s,n,cell,CAVITY,0,0,bad ? 1.44 : 1.0,0.0)) {
        double sb = sin(T_PI*mb/(2*n[b])), sd = sin(T_PI*md/(2*n[d]));
        exact = asin(MK_FDTD_C0*s.dt/cell*hypot(sb,sd)) / (T_PI*s.dt);
        cavity_mode(&s,a,mb,md,1.0);
        size_t p = mk_fdtd_index(&s,1,1,1);
        double previous = s.field[a][p], first = (double)NAN, last = (double)NAN;
        int crossings = 0;
        for (int it = 1; it <= 1000; ++it) {
            if (!mk_fdtd_step(&s,NULL,0.0)) break;
            double now = s.field[a][p];
            if (previous <= 0.0 && now > 0.0) {
                last = it-1 - previous/(now-previous);
                if (crossings++ == 0) first = last;
            }
            previous = now;
        }
        if (crossings > 2) {
            measured = (crossings-1)/((last-first)*s.dt);
            err = fabs(measured / exact - 1.0);
        }
    }
    CHECK(err < 5e-4,"PEC E%c mode (%d,%d), %.9g Hz vs %.9g Hz, relative error %.3g < 0.0005",
          "xyz"[a], mb, md, measured, exact, err);
    mk_fdtd_free(&s);
}

typedef struct { double *field, mass, before; } energy_term;

static void cavity_energy(int bad)
{
    const int n[3] = {2,3,2};
    mk_fdtd s = {0};
    energy_term terms[216];
    int ne = 0, nt = 0, steps = 0;
    double first = 0.0, peak = 0.0, drift = HUGE_VAL, lo = HUGE_VAL, hi = 0.0;
    double sig = bad ? 1e-3 * MK_FDTD_C0 * MK_FDTD_EPS0 / cell : 0.0;
    if (uniform_grid(&s,n,cell,CAVITY,0,0,1.0,sig)) {
        cavity_mode(&s,0,2,1,0.7);
        cavity_mode(&s,2,1,1,1.0);
        for (int c = 0; c < 6; ++c) {
            int a = c%3, mid[3];
            for (int d = 0; d < 3; ++d) mid[d] = c < 3 ? d == a : d != a;
            for (int i = 0; i <= n[0]-mid[0]; ++i)
                for (int j = 0; j <= n[1]-mid[1]; ++j)
                    for (int k = 0; k <= n[2]-mid[2]; ++k) {
                        int q[3] = {i,j,k};
                        double mass = (c < 3 ? MK_FDTD_EPS0 : MK_FDTD_MU0) * cell*cell*cell;
                        for (int d = 0; d < 3; ++d)
                            if (!mid[d] && (q[d] == 0 || q[d] == n[d])) mass *= 0.5;
                        terms[nt++] = (energy_term){&s.field[c][mk_fdtd_index(&s,i,j,k)],mass,0.0};
                    }
            if (c == 2) ne = nt;
        }
        for (int t = 0; t < 100000; ++t) {
            double invariant = 0.0, positive = 0.0;
            for (int q = 0; q < ne; ++q) terms[q].before = *terms[q].field;
            if (!mk_fdtd_step(&s,NULL,0.0)) break;
            for (int q = 0; q < nt; ++q) {
                double v = *terms[q].field;
                double u = q < ne ? terms[q].before : v;
                invariant += terms[q].mass*u*v;
                positive += terms[q].mass*(0.5*(u+v))*(0.5*(u+v));
            }
            if (t == 0) first = invariant;
            if (!(first > 0.0 && isfinite(invariant) && isfinite(positive))) break;
            drift = invariant/first - 1.0;
            peak = fmax(peak,fabs(drift));
            lo = fmin(lo,positive/first);
            hi = fmax(hi,positive/first);
            ++steps;
        }
    }
    CHECK(steps == 100000 && peak < 1e-9 && lo > 1.0-1e-9 &&
          hi <= 1.0/(1.0-courant*courant)+1e-9,
          "PEC energy over %d/100000 steps, peak invariant departure %.3g < 1e-9, "
          "end drift %+.3g; synchronized energy range [%.9g, %.9g] within [1, %.9g]",
          steps,peak,drift,lo,hi,1.0/(1.0-courant*courant));
    mk_fdtd_free(&s);
}

enum { projections = 4, transverse_cells = 48, source_x = 2 };
typedef struct { double re, im; } spectrum;

static double pulse(double t)
{
    double u = t/6.5 - 5.0;
    return (1.0 - 2.0*u*u) * exp(-u*u);
}

/* The PEC transverse modes resolve the angular spectrum of a single sheet
   pulse. For a fixed mode and temporal frequency the two propagation angles
   follow from discrete dispersion, independent of the source amplitude. */
static int collect(mk_fdtd *s, enum fixture kind, int source, int monitor, int steps,
                   double *trace, const mk_fdtd_port *load)
{
    int angular = kind == OBLIQUE, ny = s->n[1], nm = angular ? projections : 1;
    double basis[projections][transverse_cells+1] = {{0}};
    double sheet[transverse_cells+1] = {0};
    for (int j = 0; j <= ny; ++j) {
        for (int m = 0; m < nm; ++m) {
            double ymode = angular ? sin(T_PI*(m+2)*j/ny) : 1.0;
            sheet[j] += ymode;
            basis[m][j] = angular ? (2.0/ny)*ymode : (j == 0 || j == ny ? 0.5 : 1.0)/ny;
        }
    }
    for (int t = 0; t < steps; ++t) {
        if (!mk_fdtd_step(s,load,0.0)) return 0;
        double drive = pulse((t+1)*s->dt*MK_FDTD_C0/cell);
        for (int j = angular; j <= ny-angular; ++j) {
            for (int k = 0; k < s->n[2]; ++k)
                if (!mk_fdtd_source(s,MK_FDTD_EZ,source,j,k,sheet[j]*drive,0)) return 0;
            double v = mk_fdtd_voltage(s,2,monitor,j,0,s->n[2]);
            for (int m = 0; m < nm; ++m)
                trace[(size_t)m*steps+t] += basis[m][j]*v;
        }
    }
    return 1;
}

static spectrum transform(const double *v, const double *subtract, int n, double phase_step)
{
    spectrum result = {0.0,0.0};
    for (int t = 0; t < n; ++t) {
        double w = t*4 <= 3*n ? 1.0 : 0.5*(1.0+cos(T_PI*(4.0*t/n-3.0)));
        double a = w*(v[t] - (subtract ? subtract[t] : 0.0));
        result.re += a*cos(phase_step*t);
        result.im -= a*sin(phase_step*t);
    }
    return result;
}

static double angle_frequency(int mode, double dt)
{
    double spatial = sqrt(2.0)*sin(T_PI*mode/(2*transverse_cells));
    return asin(MK_FDTD_C0*dt/cell*spatial)/(T_PI*dt);
}

static void reflection(enum fixture kind, int bad, int spectra)
{
    const char *name = kind == NORMAL ? "CPML normal" : kind == OBLIQUE ? "CPML 45 deg" :
                       kind == PLATES ? "parallel-plate S11" : "dielectric Fresnel";
    int angular = kind == OBLIQUE, cpml = angular || kind == NORMAL;
    int monitor = cpml ? 24 : kind == PLATES ? 52 : 50;
    int n[3] = {cpml ? 66 : 92,angular ? transverse_cells : 1,kind == PLATES ? 2 : 1};
    double width_y = kind == PLATES ? 0.25*cell : cell;
    double stop = angular ? 440.0 : cpml ? 220.0 : kind == PLATES ? 245.0 : 217.0;
    int nf = angular ? projections : kind == NORMAL ? 17 : kind == PLATES ? 65 : 1;
    int nm = angular ? projections : 1;
    double time_step = courant/(MK_FDTD_C0*sqrt(2.0/(cell*cell)+1.0/(width_y*width_y)));
    int steps = (int)ceil(stop*cell/(MK_FDTD_C0*time_step));
    int left_pad = steps/2+3;
    int source = left_pad+source_x, interface = left_pad+80;
    n[0] += left_pad;
    monitor += left_pad;
    int wide_n[3] = {(steps+monitor+source)/2+4,n[1],n[2]};
    if (kind == DIELECTRIC) n[0] = wide_n[0];
    mk_fdtd test = {0}, ref = {0};
    double *tr = NULL, *rr = NULL, worst = -HUGE_VAL, worst_f = (double)NAN;
    double min_incident = HUGE_VAL, real_gamma = (double)NAN, imag_gamma = (double)NAN;
    int valid = 0;
    mk_fdtd_port port = {.axis=2,.start={n[0],0,0},.count=n[2],
                         .resistance=sqrt(MK_FDTD_MU0/MK_FDTD_EPS0)*n[2]*cell/width_y};
    if (bad) port.resistance *= 2.0;
    int end_wall = cpml && !bad ? MK_FDTD_CPML : kind == PLATES ? MK_FDTD_PMC : MK_FDTD_PEC;
    if (!uniform_grid(&test,n,width_y,kind,end_wall,interface,
                      kind == DIELECTRIC && !bad ? 4.0 : 1.0,0.0) ||
        !uniform_grid(&ref,wide_n,width_y,kind,0,0,1.0,0.0)) goto done;
    if (test.dt != ref.dt || source+monitor <= steps || 2*wide_n[0]-source-monitor <= steps) goto done;
    size_t samples = (size_t)nm * (size_t)steps;
    tr = calloc(samples,sizeof *tr);
    rr = calloc(samples,sizeof *rr);
    if (!tr || !rr) goto done;
    if (!collect(&test,kind,source,monitor,steps,tr,kind == PLATES ? &port : NULL) ||
        !collect(&ref,kind,source,monitor,steps,rr,NULL)) goto done;
    for (int f = 0; f < nf; ++f) {
        double u = nf > 1 ? (double)f/(nf-1) : 0.0, hz;
        if (angular) hz = angle_frequency(f+2,test.dt);
        else if (kind == NORMAL) hz = (1.0-u)*angle_frequency(2,test.dt)+u*angle_frequency(5,test.dt);
        else if (kind == PLATES) hz = MK_FDTD_C0/cell * ((1.0-u)/60.0+u/24.0);
        else hz = MK_FDTD_C0/(40.0*cell);
        size_t k = angular ? (size_t)f*steps : 0;
        double dphase = 2.0*T_PI*hz*test.dt;
        spectrum inc = transform(rr+k,NULL,steps,dphase);
        spectrum echo = transform(tr+k,rr+k,steps,dphase);
        double in_amp = hypot(inc.re,inc.im);
        double inc_scale = in_amp*test.dt*MK_FDTD_C0/(cell*cell*n[2]);
        if (!(inc_scale > 0.1 && isfinite(inc_scale))) goto done;
        min_incident = fmin(min_incident,inc_scale);
        double ratio = hypot(echo.re,echo.im)/in_amp;
        if (!isfinite(ratio)) goto done;
        double db = ratio == 0.0 ? -HUGE_VAL : 20.0*log10(ratio);
        if (f == 0 || db > worst) { worst = db; worst_f = hz; }
        if (kind == DIELECTRIC) {
            double kd = 2.0*asin(sin(dphase*0.5)*cell/(MK_FDTD_C0*test.dt));
            double phase = 2.0*kd*(interface-monitor);
            double re = (echo.re*inc.re+echo.im*inc.im)/(in_amp*in_amp);
            double im = (echo.im*inc.re-echo.re*inc.im)/(in_amp*in_amp);
            real_gamma = re*cos(phase) - im*sin(phase);
            imag_gamma = re*sin(phase) + im*cos(phase);
        }
        if (spectra) printf("DATA %s %.12g Hz, |R| %.12g, %.9g dB, incident %.9g\n",
                            name,hz,ratio,db,inc_scale);
        ++valid;
    }
done:
    if (kind == DIELECTRIC) {
        double target = 20.0*log10(1.0/3.0);
        CHECK(valid == nf && real_gamma < 0.0 && fabs(worst-target) < 0.2,
              "%s at 20 cells/dielectric wavelength, %.6f dB vs %.6f dB, error %.4g < 0.2 dB, "
              "interface R %+.6g %+.3gi, real part < 0",name,worst,target,fabs(worst-target),
              real_gamma,imag_gamma);
    } else {
        double bound = kind == PLATES ? -30.0 : -40.0;
        CHECK(valid == nf && worst < bound,"%s worst %.6f dB < %.0f dB at %.9g Hz, "
              "%d/%d frequencies, weakest normalized incident %.4g > 0.1",
              name,worst,bound,worst_f,valid,nf,min_incident);
    }
    free(tr);
    free(rr);
    mk_fdtd_free(&test);
    mk_fdtd_free(&ref);
}

int main(int argc, char **argv)
{
    if (argc == 3 && strcmp(argv[1],"--dump-state") == 0) {
        FILE *out = fopen(argv[2],"wb");
        if (!out) return 1;
        int status = fd_slabs(out);
        if (fclose(out) != 0) return 1;
        return status;
    }
    int bad = 0, spectra = 0;
    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i],"--bad") == 0) bad = 1;
        else if (strcmp(argv[i],"--spectra") == 0) spectra = 1;
        else return 2;
    }
    cavity_frequency(2,2,1,bad);
    cavity_frequency(0,1,2,bad);
    cavity_energy(bad);
    reflection(NORMAL,bad,spectra);
    reflection(OBLIQUE,bad,spectra);
    reflection(DIELECTRIC,bad,spectra);
    reflection(PLATES,bad,spectra);
    return wrong + fdtd_checks();
}
