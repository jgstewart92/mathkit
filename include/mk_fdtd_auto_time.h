/* Energy monitor and band refinement for mk_fdtd_auto. Integrate squared
   staggered fields with their material and dual volumes. E and H samples
   are half a time step apart. The value monitors field ring-down; it excludes
   reservoir energies of dispersive materials and artificial CPML histories.
   Power waves use the terminal midpoint voltage/current and positive real
   port reference resistances. Every source pulse is integrated over its full
   specified support before a ring-down is accepted. */
#ifndef MK_FDTD_AUTO_TIME_H
#define MK_FDTD_AUTO_TIME_H
#include "mk_fdtd_auto.h"

typedef struct { double peak; } mk_fdtd_auto_decay;

static inline double mk_fdtd_auto_field_energy(const mk_fdtd *s,const mk_fdtd_auto *p)
{
    if (!s || !s->storage_ || !p || !p->cfg.eps_r || !p->cfg.mu_r ||
        memcmp(s->n,p->cfg.n,sizeof s->n)!=0) return nan("");
    double energy=0.0;
    for (int i=0;i<s->n[0];++i) for (int j=0;j<s->n[1];++j) for (int k=0;k<s->n[2];++k) {
        size_t u=mk_fdtd_index(s,i,j,k);
        size_t cell=((size_t)i*(size_t)s->n[1]+(size_t)j)*(size_t)s->n[2]+(size_t)k;
        double ee=0.0,hh=0.0;
        for (int a=0;a<3;++a) {
            size_t b=s->stride[(a+1)%3],c=s->stride[(a+2)%3];
            const double *e=s->field[a]+u,*h=s->field[a+3]+u;
            ee+=0.25*(e[0]*e[0]+e[b]*e[b]+e[c]*e[c]+e[b+c]*e[b+c]);
            hh+=0.5*(h[0]*h[0]+h[s->stride[a]]*h[s->stride[a]]);
        }
#if defined(MK_MUTATE) && MK_MUTATE == 3034
        hh=0.0;
#endif
        double density=MK_FDTD_EPS0*p->cfg.eps_r[cell]*ee+MK_FDTD_MU0*p->cfg.mu_r[cell]*hh;
        energy+=0.5*(s->d_[0][i]*s->d_[1][j]*s->d_[2][k])*density;
    }
    return energy;
}

static inline int mk_fdtd_auto_ringdown(mk_fdtd_auto_decay *d,double energy,double drop_db,int source_finished)
{
    if (!d || !mk_fdtd_passive_(energy) || !mk_fdtd_passive_(d->peak) || !mk_fdtd_positive_(drop_db)) return -1;
    d->peak=fmax(d->peak,energy);
    if (!source_finished || d->peak==0.0) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3035
    return energy/d->peak<=pow(10.0,-drop_db/20.0);
#else
    return energy/d->peak<=pow(10.0,-drop_db/10.0);
#endif
}

typedef struct { uint64_t max_steps; double energy_db; } mk_fdtd_auto_stop;
typedef struct { uint64_t steps; double dt, worst_final_power_ratio; } mk_fdtd_auto_record;

/* Preserve the discretization and cold-start each independent launch.
   The auto initializer binds electric poles only; CPML and their histories
   are separate from the six fields. The first PRE_E overwrites edge scratch. */
static inline void mk_fdtd_auto_reset_(mk_fdtd *s)
{
    memset(s->storage_,0,6*s->sites*sizeof(double));
    for (int c=0;c<6;++c) for (int j=0;j<2;++j) {
        int d=(c%3+1+j)%3;
        if (s->memory_[c][j]) memset(s->memory_[c][j],0,s->layer_[c/3][d].size*sizeof(double));
    }
    mk_fdtd_ade_ *ade=s->material_.ctx;
    if (ade) for (size_t i=0;i<ade->terms;++i) {
        ade->term[i].p=0.0; ade->term[i].u=0.0;
    }
#if !defined(MK_MUTATE) || MK_MUTATE != 3046
    s->steps=0;
#endif
}

/* Driven-port-major, receiving-port-next, frequency-fast complex S. Set a
   finite step budget per drive. An incomplete ring-down returns a diagnostic.
   A successful call writes all entries. On failure discard the scratch output. */
static inline const char *mk_fdtd_auto_scatter(const mk_fdtd_auto *p,const double *freq,size_t nf,
                                               double fmin_,double fmax_,mk_fdtd_auto_stop stop,
                                               double *real,double *imag,mk_fdtd_auto_record *record)
{
    if (!p || !p->nports || !freq || !nf || !real || !imag || real==imag || !record ||
        !mk_fdtd_positive_(fmin_) || !mk_fdtd_positive_(fmax_) || fmax_<=fmin_ ||
        !stop.max_steps || !mk_fdtd_positive_(stop.energy_db) || nf>SIZE_MAX/(4*sizeof(double)) ||
        p->nports>SIZE_MAX/nf/p->nports || p->nports*p->nports*nf>SIZE_MAX/sizeof(double))
        return "invalid scattering request or output size";
    for (size_t i=0;i<nf;++i)
        if (!(freq[i]>=fmin_ && freq[i]<=fmax_) || (i && freq[i]<=freq[i-1])) return "frequencies must increase within the band";
    for (size_t i=0;i<p->nports;++i)
        if (!mk_fdtd_positive_(p->ports[i].resistance)) return "scattering requires positive reference resistances";
    mk_fdtd_terminal *term=calloc(p->nports,sizeof *term);
    double *work=calloc(4*nf,sizeof(double));
    const char *error="scattering workspace allocation failed";
    mk_fdtd state={0}; mk_fdtd_auto_record result={0};
    if (!term || !work) goto finish;
    double *ar=work,*ai=ar+nf,*cosine=ai+nf,*sine=cosine+nf;
    double center=0.5*fmin_+0.5*fmax_,tau=0.5/fmax_,end_time=12.0*tau;
    const double twopi=6.2831853071795864769;
    if (!mk_fdtd_auto_init(&state,p)) { error="solver initialization failed"; goto finish; }
    for (size_t driven=0;driven<p->nports;++driven) {
        /* Each driven port is an independent initial-value problem. */
        if (driven) mk_fdtd_auto_reset_(&state);
        for (size_t j=0;j<p->nports;++j) term[j]=(mk_fdtd_terminal){.port=p->ports[j]};
        size_t start=driven*p->nports*nf;
        memset(real+start,0,p->nports*nf*sizeof(double)); memset(imag+start,0,p->nports*nf*sizeof(double));
        memset(ar,0,2*nf*sizeof(double));
        mk_fdtd_auto_decay decay={0}; double below_since=-1.0,ratio=1.0;
        int finished=0;
        for (uint64_t k=0;k<stop.max_steps;++k) {
            double t=((double)k+0.5)*state.dt, z=t/tau-6.0;
            double source=fabs(z)<6.0?sin(twopi*(center*tau)*z)*exp(-z*z):0.0;
            term[driven].voltage=source;
            if (!mk_fdtd_step_ports(&state,term,p->nports,NULL,0)) { error="invalid terminal path"; goto finish; }
            for (size_t f=0;f<nf;++f) {
                double angle=mk_fdtd_angle_(freq[f],t);
                cosine[f]=cos(angle); sine[f]=-sin(angle);
                ar[f]+=source*cosine[f]; ai[f]+=source*sine[f];
            }
            for (size_t j=0;j<p->nports;++j) {
                double outgoing=term[j].voltage-2.0*p->ports[j].resistance*term[j].current;
#if defined(MK_MUTATE) && MK_MUTATE == 3036
                outgoing=term[j].voltage;
#endif
                for (size_t f=0;f<nf;++f) {
                    real[start+j*nf+f]+=outgoing*cosine[f]; imag[start+j*nf+f]+=outgoing*sine[f];
                }
            }
            /* Bound work while sampling at least eight times per shortest
               specified period. The last step is always measured. */
            double stride=fmin(32.0,fmax(1.0,floor(0.125/(fmax_*state.dt))));
            if (state.steps%(uint64_t)stride==0 || k==stop.max_steps-1) {
                double energy=mk_fdtd_auto_field_energy(&state,p);
                int below=mk_fdtd_auto_ringdown(&decay,energy,stop.energy_db,t>=end_time);
                if (below<0) { error="nonfinite field energy"; goto finish; }
                if (below) {
                    if (below_since<0.0) below_since=t;
                    if (t-below_since>=1.0/fmin_) { ratio=energy/decay.peak; finished=1; break; }
                } else below_since=-1.0;
            }
        }
        if (!finished) { error="step budget reached before the requested field ring-down"; goto finish; }
        double strongest=0.0;
        for (size_t f=0;f<nf;++f) strongest=fmax(strongest,hypot(ar[f],ai[f]));
        for (size_t j=0;j<p->nports;++j) for (size_t f=0;f<nf;++f) {
            double a=hypot(ar[f],ai[f]);
            if (!(a>64.0*DBL_EPSILON*strongest && isfinite(a))) { error="incident spectrum unresolved"; goto finish; }
            size_t id=start+j*nf+f;
            double b=real[id],c=imag[id],norm=(sqrt(p->ports[driven].resistance)/sqrt(p->ports[j].resistance))/a;
#if defined(MK_MUTATE) && MK_MUTATE == 3045
            norm=1.0/a;
#endif
            real[id]=(b*(ar[f]/a)+c*(ai[f]/a))*norm;
            imag[id]=(c*(ar[f]/a)-b*(ai[f]/a))*norm;
            if (!isfinite(real[id]) || !isfinite(imag[id])) { error="nonfinite scattering coefficient"; goto finish; }
        }
        if (state.steps>result.steps) result.steps=state.steps;
        result.dt=state.dt; result.worst_final_power_ratio=fmax(result.worst_final_power_ratio,ratio);
    }
    *record=result; error=NULL;
finish:
    mk_fdtd_free(&state); free(term); free(work); return error;
}

typedef struct {
    size_t pass,cells; double refinement, max_change;
    mk_fdtd_auto_record run;
} mk_fdtd_auto_pass;
typedef void (*mk_fdtd_auto_observer)(void *,const mk_fdtd_auto_pass *,const mk_fdtd_auto *,
                                      const double *,const double *,size_t);

/* S on one fixed frequency vector, including phase. On the first pass
   max_change is NaN. observe receives every completed pass and its spectrum
   while the plan is valid. Return NULL only for an actual qualifying pair. */
static inline const char *mk_fdtd_auto_converge(const mk_fdtd_auto_scene *s,const double *freq,size_t nf,
                                                mk_fdtd_auto_stop stop,double factor,double tolerance,
                                                size_t max_passes,mk_fdtd_auto_observer observe,void *ctx)
{
    if (!s || !s->nports || !freq || !nf || !(factor>1.0 && isfinite(factor)) ||
        !mk_fdtd_positive_(tolerance) || max_passes<2 || s->nports>SIZE_MAX/nf/s->nports)
        return "invalid refinement study";
    size_t count=nf*s->nports*s->nports;
    if (count>SIZE_MAX/(4*sizeof(double))) return "spectrum size overflow";
    double *storage=malloc(4*count*sizeof(double));
    if (!storage) return "spectrum allocation failed";
    double *current=storage,*previous=current+2*count,refine=1.0;
    const char *err=NULL;
    mk_fdtd_auto p={0}; double *last_axis[3]={NULL,NULL,NULL}; int last_n[3]={0,0,0}; size_t last_cells=0;
    for (size_t pass=0;pass<max_passes;++pass) {
        err=mk_fdtd_auto_build(&p,s,refine);
        if (err) break;
        if (pass) {
            int distinct=0;
            for (int a=0;a<3;++a)
                if (p.cfg.n[a]!=last_n[a] || memcmp(last_axis[a],p.axis[a],((size_t)last_n[a]+1)*sizeof(double))!=0)
                    distinct=1;
            if (!distinct) { err="refinement produced an identical grid"; break; }
        }
        mk_fdtd_auto_pass report={.pass=pass+1,.cells=p.cells,.refinement=refine,.max_change=nan("")};
        err=mk_fdtd_auto_scatter(&p,freq,nf,s->fmin,s->fmax,stop,current,current+count,&report.run);
        if (err) break;
        if (pass) {
            report.max_change=0.0;
            for (size_t k=0;k<count;++k) {
                double change=hypot(current[k]-previous[k],current[count+k]-previous[count+k]);
#if defined(MK_MUTATE) && MK_MUTATE == 3037
                change=fabs(current[k]-previous[k]);
#endif
                report.max_change=fmax(report.max_change,change);
            }
        }
        if (observe) observe(ctx,&report,&p,current,current+count,count);
        if (pass && p.cells>last_cells && report.max_change<tolerance) break;
        last_cells=p.cells;
        err="refinement limit reached before the band converged";
        double *temp=previous; previous=current; current=temp;
        for (int a=0;a<3;++a) {
            free(last_axis[a]); last_axis[a]=p.axis[a]; p.axis[a]=NULL; last_n[a]=p.cfg.n[a];
        }
        mk_fdtd_auto_free(&p);
        refine*=factor;
    }
    for (int a=0;a<3;++a) free(last_axis[a]);
    mk_fdtd_auto_free(&p); free(storage); return err;
}
#endif
