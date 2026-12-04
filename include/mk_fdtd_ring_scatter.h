/* Band scattering with annular ports on an automatically generated mesh.
   The same pulse, field-energy stop and Fourier sums serve line and ring ports.
   Each independent launch starts with empty field, material and sheet histories. */
#ifndef MK_FDTD_RING_SCATTER_H
#define MK_FDTD_RING_SCATTER_H
#include "mk_fdtd_ring.h"

typedef struct {
    const mk_xsec *section;
    int net,axis;
    double plane,signal[2],ground[2];    /* m, in mk_fdtd_auto_ring coordinates */
    double length;                       /* m of matched feed removed; positive is into the device */
    const double complex *gamma;         /* per frequency, 1/m; NULL uses i*2*pi*f*section delay */
} mk_fdtd_ring_spec;

/* Optional cold initializer, called once per launch. It initializes state
   from plan and installs the material and shield laws selected by its caller. */
typedef int (*mk_fdtd_ring_start)(mk_fdtd *state,const mk_fdtd_auto *plan,void *context);

static inline int mk_fdtd_ring_trial_step_(mk_fdtd *s,mk_fdtd_terminal *term,size_t n,void *ctx)
{
    mk_fdtd_ring_terminal *rings=ctx;
    for (size_t j=0;j<n;++j) rings[j].source=term[j].voltage;
    if (!mk_fdtd_ring_step(s,rings,n)) return 0;
    for (size_t j=0;j<n;++j) term[j].current=rings[j].current;
    return 1;
}

/* Result order is driven port, receiving port, frequency (fastest). Reference
   resistance is the physical mk_xsec impedance of each port. The sections used
   for plane shifts must be uniform and matched to these real references. On a
   diagnostic, both the output spectrum and the record retain their old values. */
static inline const char *mk_fdtd_auto_ring_scatter(const mk_fdtd_auto *plan,const mk_fdtd_ring_spec *spec,size_t n,
        const double *freq,size_t nf,double fmin_,double fmax_,mk_fdtd_auto_stop stop,
        mk_fdtd_ring_start start,void *ctx,double complex *out,mk_fdtd_auto_record *record)
{
    if (!plan || !spec || !n || !freq || !nf || !out || !record || !stop.max_steps ||
        !mk_fdtd_positive_(fmin_) || !mk_fdtd_positive_(fmax_) || fmax_<=fmin_ ||
        !mk_fdtd_positive_(stop.energy_db) || nf>SIZE_MAX/(4*sizeof(double)) ||
        n>SIZE_MAX/n/nf/sizeof(double complex) || n>SIZE_MAX/sizeof(mk_fdtd_ring)) return "invalid ring scattering request";
    for (size_t f=0;f<nf;++f) if (!(freq[f]>=fmin_ && freq[f]<=fmax_) || (f && freq[f]<=freq[f-1]))
        return "frequencies must increase within the band";
    for (size_t j=0;j<n;++j) {
        if (!isfinite(spec[j].length)) return "invalid reference-plane distance";
        if (spec[j].gamma) for (size_t f=0;f<nf;++f)
            if (!isfinite(creal(spec[j].gamma[f])) || !isfinite(cimag(spec[j].gamma[f]))) return "invalid propagation constant";
    }
    size_t column=n*nf,count=n*column;
    mk_fdtd_ring *rings=calloc(n,sizeof *rings);
    mk_fdtd_ring_terminal *ports=calloc(n,sizeof *ports);
    mk_fdtd_terminal *terms=calloc(n,sizeof *terms);
    double *sums=calloc(4*nf,sizeof *sums),*pair=calloc(column,2*sizeof *pair);
    double complex *result=malloc(count*sizeof *result);
    mk_fdtd_auto_record rec={0}; mk_fdtd s={0};
    const char *err="scattering workspace allocation failed";
    if (!rings || !ports || !terms || !sums || !pair || !result) goto done;
    for (size_t drive=0;drive<n;++drive) {
        if (!(start?start(&s,plan,ctx):mk_fdtd_auto_init(&s,plan)) || s.steps!=0) { err="cold ring grid initialization failed"; goto done; }
        for (size_t j=0;j<n;++j) {
            const mk_fdtd_ring_spec *r=spec+j;
            if (!mk_fdtd_auto_ring(rings+j,&s,plan,r->axis,r->plane,r->signal,r->ground,r->section,r->net)) {
                err="unresolved signal, enclosing return or cross section on the ring plane"; goto done;
            }
            ports[j]=(mk_fdtd_ring_terminal){.port=rings+j,.resistance=rings[j].section.z.v};
            terms[j]=(mk_fdtd_terminal){.port={.resistance=ports[j].resistance}};
        }
        err=mk_fdtd_auto_launch_(&s,plan,terms,n,drive,freq,nf,fmin_,fmax_,stop,sums,pair,pair+column,
                                   &rec,mk_fdtd_ring_trial_step_,ports,NULL);
        if (err) {
#if defined(MK_MUTATE) && MK_MUTATE == 3869
            out[0]=0.0;
#endif
            goto done;
        }
        for (size_t j=0;j<n;++j) for (size_t f=0;f<nf;++f) {
            size_t i=j*nf+f; double omega=2.0*MK_TLINE_PI_*freq[f];
            const double complex unit_i=(double complex)I;
            double complex gd=spec[drive].gamma?spec[drive].gamma[f]:unit_i*(omega*rings[drive].section.delay.v);
            double complex gr=spec[j].gamma?spec[j].gamma[f]:unit_i*(omega*rings[j].section.delay.v);
            double complex z=mk_fdtd_ring_shift_(pair[i]+unit_i*pair[column+i],gd*spec[drive].length+gr*spec[j].length);
            if (!isfinite(creal(z)) || !isfinite(cimag(z))) { err="reference-plane shift overflow"; goto done; }
            result[drive*column+i]=z;
        }
        mk_fdtd_free(&s);
    }
    memcpy(out,result,count*sizeof *out); *record=rec; err=NULL;
done:
    if (rings) for (size_t j=0;j<n;++j) mk_fdtd_ring_free(rings+j);
    mk_fdtd_free(&s); free(rings); free(ports); free(terms); free(sums); free(pair); free(result);
    return err;
}
#endif
