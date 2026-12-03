/* A pulse-fed finite rectangular patch. Run with --study for the physical
   refinement series, or --pass FACTOR [bare] to retain one complete spectrum. */
#include "../include/mk_fdtd_auto.h"
#include "t.h"
#include <string.h>

enum { nfreq = 121 };
static const double band_low = 4.3e9, band_high = 7.3e9, carrier = 5.8e9;
static const double decay_db = 50.0, s_tolerance = 0.075, f_tolerance = 0.01;

typedef struct {
    double freq[nfreq], re[nfreq], im[nfreq];
    double resonance, minimum, incident_ratio;
    double ring_db, balance, peak, dt;
    int steps;
    size_t cells;
} patch_result;

static mk_fdtd_auto_scene patch_scene(int bare)
{
    /* Polygon coordinates in millimeters. Substrate extends beyond the
       ground. The ideal sheets meet the vertical port on their broad faces. */
    static const mk_poly2_i ground[] = {{-14,-14},{14,-14},{14,14},{-14,14}};
    static const mk_poly2_i copper[] = {{-6,-8},{6,-8},{6,8},{-6,8}};
    static const size_t ends[] = {4};
    static const mk_fdtd_auto_material material[] = {
        {.eps_r=1,.mu_r=1},
        {.eps_r=4.4,.sigma=2.0*T_PI*5.8e9*MK_FDTD_EPS0*4.4*0.02,.mu_r=1}
    };
    static const mk_fdtd_auto_shape shape[] = {
        {.kind=MK_FDTD_AUTO_BOX,.material=1,.priority=1,
         .lo={-0.015,-0.015,0},.hi={0.015,0.015,0.0015}},
        {.kind=MK_FDTD_AUTO_SHEET,.material=0,.priority=2,.lo={0,0,0},.hi={0,0,0},
         .polygon={ground,4,ends,1},.unit=0.001},
        {.kind=MK_FDTD_AUTO_SHEET,.material=0,.priority=3,.lo={0,0,0.0015},.hi={0,0,0.0015},
         .polygon={copper,4,ends,1},.unit=0.001}
    };
    static const mk_fdtd_auto_line port = {.start={-0.003,0,0},.end={-0.003,0,0.0015},.resistance=50};
    return (mk_fdtd_auto_scene){.materials=material,.nmaterials=2,.shapes=shape,
        .nshapes=bare ? 2 : 3,.ports=&port,.nports=1,.fmin=band_low,.fmax=band_high,.phase_error=0.018};
}
static const char *patch_build(mk_fdtd_auto *plan,double refine,int bare)
{
    mk_fdtd_auto_scene scene=patch_scene(bare);
    return mk_fdtd_auto_build(plan,&scene,refine);
}

static double pulse(double time)
{
    const double tau = 0.1e-9, u = time/tau-5.0;
    return fabs(u) < 5.0 ? exp(-u*u)*sin(2.0*T_PI*carrier*tau*u) : 0.0;
}

static int reflection(double ar, double ai, double br, double bi, double *sr, double *si)
{
    const double den = ar*ar+ai*ai;
    if (!(den > 0.0) || !isfinite(den)) return 0;
    *sr = (br*ar+bi*ai)/den;
    *si = (bi*ar-br*ai)/den;
    return isfinite(*sr) && isfinite(*si);
}

static double square_magnitude(const patch_result *r, int j)
{
    return r->re[j]*r->re[j]+r->im[j]*r->im[j];
}

/* Interpolate |S|^2 only within the measured minimum's two neighbors. Both
   ends must rise distinctly above it. A nearly perfect open cannot qualify. */
static int find_dip(patch_result *r)
{
    int k = 0;
    for (int j=0;j<nfreq;++j) {
        if (!isfinite(r->re[j]) || !isfinite(r->im[j])) return 0;
        if (square_magnitude(r,j) < square_magnitude(r,k)) k=j;
    }
    double y = square_magnitude(r,k);
    r->minimum = sqrt(y);
    r->resonance = r->freq[k];
    if (!k || k == nfreq-1) return 0;
    const double a = square_magnitude(r,k-1), b = square_magnitude(r,k+1);
    const double curv = (a-y)+(b-y);
    if (!(curv > 0.0)) return 0;
    r->resonance = r->freq[k]+0.5*(a-b)/curv*(r->freq[k+1]-r->freq[k]);
    return r->minimum < 0.80 && fmin(square_magnitude(r,0),square_magnitude(r,nfreq-1)) > y+0.10;
}

static double curve_delta(const patch_result *a, const patch_result *b)
{
    double biggest = 0.0;
    for (int j=0;j<nfreq;++j)
        biggest=fmax(biggest,hypot(a->re[j]-b->re[j],a->im[j]-b->im[j]));
    return biggest;
}

static void instrument(void)
{
    double re=0, im=0;
    int ok = reflection(1,-2,1,0.5,&re,&im);
    CHECK(ok && fabs(re) < 1e-15 && fabs(im-0.5) < 1e-15,
          "complex port ratio for (1+0.5i)/(1-2i), error %.9g < 1e-15",hypot(re,im-0.5));
    patch_result a={0}, b={0};
    for (int i=0;i<nfreq;++i) {
        a.freq[i]=band_low+(band_high-band_low)*(double)i/(nfreq-1);
        a.re[i]=((double)i-0.37*(nfreq-1))/(nfreq-1);
    }
    b=a;
    b.im[2]=0.10;
    double d=curve_delta(&a,&b);
    CHECK(d > s_tolerance && find_dip(&a) && fabs(a.resonance/(band_low+0.37*(band_high-band_low))-1.0)<1e-14,
          "interior parabolic power dip error %.9g < 1e-14, one changed complex bin %.5g > %.5g",
          fabs(a.resonance/(band_low+0.37*(band_high-band_low))-1.0),d,s_tolerance);
    for (int i=0;i<nfreq;++i) b.re[i]=1.0;
    CHECK(!find_dip(&b),"open-circuit spectrum, accepted %d = 0",(int)find_dip(&b));
}

static int simulate(patch_result *r, double refine, int bare, int maxsteps, int verbose)
{
    mk_fdtd_auto grid = {0};
    mk_fdtd em = {0};
    const char *error = patch_build(&grid,refine,bare);
    if (error || !mk_fdtd_auto_init(&em,&grid)) {
        fprintf(stderr,"patch setup failed (%s)\n",error ? error : "solver initialization");
        mk_fdtd_auto_free(&grid);
        return 0;
    }
    mk_fdtd_terminal term = {.port=grid.ports[0]};
    const mk_fdtd_port *port = &term.port;
    double ar[nfreq]={0}, ai[nfreq]={0}, br[nfreq]={0}, bi[nfreq]={0};
    for (int j=0;j<nfreq;++j)
        r->freq[j]=band_low+(band_high-band_low)*(double)j/(nfreq-1);
    r->dt=em.dt;
    r->cells=(size_t)em.n[0]*(size_t)em.n[1]*(size_t)em.n[2];
    if (verbose) {
        printf("GRID %.10g %d %d %d %zu %.13g\n",refine,em.n[0],em.n[1],em.n[2],r->cells,em.dt);
        for (int a=0;a<3;++a) {
            const int n=em.n[a], low=grid.cfg.pml[2*a].cells, high=grid.cfg.pml[2*a+1].cells;
            printf("EXTENT %d %.10g %.10g %.10g %.10g %d %d\n",a,grid.axis[a][0],
                grid.axis[a][low],grid.axis[a][n-high],grid.axis[a][n],low,high);
        }
        fflush(stdout);
    }
    double previous=0.0, scale=0.0, residual=0.0, energy=0.0;
    mk_fdtd_auto_decay decay={0};
    int done=0, ok=1;
    for (int n=0;n<maxsteps && (double)n*em.dt<16e-9;++n) {
        const double t=((double)n+0.5)*em.dt;
        term.voltage=pulse(t);
        if (!mk_fdtd_step_ports(&em,&term,1,NULL,0)) { ok=0; break; }
        const double now=mk_fdtd_voltage(&em,port->axis,port->start[0],port->start[1],port->start[2],port->count);
        const double v=0.5*(previous+now), ri=port->resistance*term.current;
        previous=now;
        residual=fmax(residual,fabs(v+ri-term.voltage));
        scale=fmax(scale,fabs(term.voltage));
        if (!mk_fdtd_dft(r->freq,nfreq,t,em.dt,0.5*(v+ri),ar,ai) ||
            !mk_fdtd_dft(r->freq,nfreq,t,em.dt,0.5*(v-ri),br,bi)) { ok=0; break; }
        r->steps=n+1;
        if (r->steps%16==0 || r->steps==maxsteps) {
            energy=mk_fdtd_auto_field_energy(&em,&grid);
            done=mk_fdtd_auto_ringdown(&decay,energy,decay_db,t>=1e-9);
            if (done<0) { ok=0; break; }
            if (verbose && r->steps%512==0) {
                printf("ENERGY %d %.12g %.12g %.12g\n",r->steps,r->steps*em.dt,energy,decay.peak);
                fflush(stdout);
            }
            if (done) break;
        }
    }
    r->peak=decay.peak;
    r->ring_db=energy>0 && decay.peak>0 ? 10.0*log10(energy/decay.peak) : HUGE_VAL;
    r->balance=scale>0 ? residual/scale : HUGE_VAL;
    /* A very short record exercises the actual source, port, geometry and
       observer. Full records alone are eligible to locate a resonance. */
    if (maxsteps < 128) ok=ok && r->steps==maxsteps && r->peak>0 && r->balance<1e-12;
    else {
        double low=HUGE_VAL, high=0;
        for (int j=0;j<nfreq;++j) {
            const double incident=hypot(ar[j],ai[j]);
            low=fmin(low,incident); high=fmax(high,incident);
            if (!reflection(ar[j],ai[j],br[j],bi[j],&r->re[j],&r->im[j])) ok=0;
            if (verbose) printf("BAND %.10g %.10g %.12g %.12g %.12g\n",
                                refine,r->freq[j],r->re[j],r->im[j],incident);
        }
        r->incident_ratio=high>0 ? low/high : 0;
        ok=ok && done==1 && r->incident_ratio>0.20 && r->balance<1e-12;
    }
    mk_fdtd_free(&em);
    mk_fdtd_auto_free(&grid);
    return ok;
}

static int full_pass(patch_result *r, double refine, int bare)
{
    const int ok=simulate(r,refine,bare,1000000,1);
    CHECK(ok,"patch pulse and ring-down, %.5g dB <= -%.0f, incident min/max %.5g > 0.2, port balance %.3g < 1e-12",
          r->ring_db,decay_db,r->incident_ratio,r->balance);
    int dip=ok && find_dip(r);
    CHECK(dip,"patch interior dip %.8g GHz, |S11| %.6f < 0.8, both endpoint powers exceed minimum by > 0.1",
          r->resonance*1e-9,r->minimum);
    printf("RECORD %.10g %zu %d %.12g %.12g %.12g %.12g %.12g\n",
            refine,r->cells,r->steps,r->dt,r->peak,r->ring_db,r->resonance,r->minimum);
    return dip;
}

typedef struct {
    patch_result previous;
    double ds,df;
    int observed,finer_pairs;
} patch_study;

static void inspect_pass(void *context,const mk_fdtd_auto_pass *pass,const mk_fdtd_auto *p,
                         const double *re,const double *im,size_t count)
{
    patch_study *study=context;
    patch_result r={0};
    if (count!=nfreq) {
        CHECK(0,"patch frequency count %zu = %d",count,nfreq);
        return;
    }
    double ar[nfreq]={0},ai[nfreq]={0},amax=0,amin=HUGE_VAL;
    const double tau=0.5/band_high,center=0.5*(band_low+band_high),dt=pass->run.dt;
    for (int j=0;j<nfreq;++j) {
        r.freq[j]=band_low+(band_high-band_low)*(double)j/(nfreq-1);
        r.re[j]=re[j]; r.im[j]=im[j];
    }
    for (uint64_t k=0;k<pass->run.steps;++k) {
        double t=((double)k+0.5)*dt,z=t/tau-6.0;
        if (z>=6.0) break;
        double a=0.5*sin(2.0*T_PI*(center*tau)*z)*exp(-z*z);
        if (!mk_fdtd_dft(r.freq,nfreq,t,dt,a,ar,ai)) {
            CHECK(0,"finite incident-wave transform, source step %llu",(unsigned long long)k);
            return;
        }
    }
    printf("GRID %.10g %d %d %d %zu %.13g\n",pass->refinement,p->cfg.n[0],p->cfg.n[1],
           p->cfg.n[2],p->cells,dt);
    for (int j=0;j<nfreq;++j) {
        double a=hypot(ar[j],ai[j]);
        amin=fmin(amin,a); amax=fmax(amax,a);
        printf("BAND %.10g %.10g %.12g %.12g %.12g\n",pass->refinement,r.freq[j],re[j],im[j],a);
    }
    r.ring_db=10.0*log10(pass->run.worst_final_power_ratio);
    r.cells=p->cells;
    int dip=find_dip(&r);
    CHECK(dip,"patch interior dip %.8g GHz, |S11| %.6f < 0.8, each endpoint power > minimum + 0.1",
          r.resonance*1e-9,r.minimum);
    CHECK(amin>0.2*amax && r.ring_db<=-decay_db,"band illumination min/max %.6g > 0.2, ring %.5g dB <= -%.0f",
          amin/amax,r.ring_db,decay_db);
    printf("RECORD %.10g %zu %llu %.12g nan %.12g %.12g %.12g\n",pass->refinement,
           r.cells,(unsigned long long)pass->run.steps,dt,r.ring_db,r.resonance,r.minimum);
    if (study->observed) {
        study->ds=curve_delta(&r,&study->previous);
        study->df=fabs(r.resonance-study->previous.resonance)/r.resonance;
        study->finer_pairs=r.cells>study->previous.cells ? study->finer_pairs+1 : 0;
        CHECK(fabs(study->ds-pass->max_change)<1e-12,"independent maximum complex S11 discrepancy %.3g < 1e-12",
              fabs(study->ds-pass->max_change));
        printf("CHANGE %zu %.10g %.10g\n",pass->pass,study->ds,study->df);
    }
    study->previous=r;
    ++study->observed;
}

int main(int argc, char **argv)
{
    if (argc == 1) {
        instrument();
        patch_result r={0};
        int ok=simulate(&r,1,0,32,0);
        CHECK(ok,"32 patch steps, %d = 32, peak %.6g J > 0, midpoint terminal residual %.6g < 1e-12",
              r.steps,r.peak,r.balance);
    } else if (argc>=3 && argc<=4 && !strcmp(argv[1],"--pass")) {
        char *end=NULL;
        double refine=strtod(argv[2],&end);
        if (*end || !(refine>=1 && refine<=16) || (argc==4 && strcmp(argv[3],"bare"))) return 2;
        patch_result r={0};
        (void)full_pass(&r,refine,argc==4);
    } else if (argc==2 && !strcmp(argv[1],"--study")) {
        mk_fdtd_auto_scene scene=patch_scene(0);
        double freq[nfreq];
        for (int j=0;j<nfreq;++j) freq[j]=band_low+(band_high-band_low)*(double)j/(nfreq-1);
        patch_study study={.ds=HUGE_VAL,.df=HUGE_VAL};
        const char *why=mk_fdtd_auto_converge(&scene,freq,nfreq,(mk_fdtd_auto_stop){1000000,decay_db},
                                              1.35,s_tolerance,7,inspect_pass,&study);
        if (why) fprintf(stderr,"patch refinement: %s\n",why);
        CHECK(!why && study.finer_pairs>=2 && study.ds<s_tolerance && study.df<f_tolerance,
              "%d refined pairs >= 2, max complex S11 change %.5g < %.5g, dip frequency change %.5g < %.5g",
              study.finer_pairs,study.ds,s_tolerance,study.df,f_tolerance);
    } else return 2;
    return wrong;
}
