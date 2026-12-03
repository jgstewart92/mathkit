/* Scene to Yee solver. Start both plan and solver with {0}. Build owns its
   vertices, reasons, cell labels, materials, PEC edge masks, spatial pole
   fractions, resolved probes and line ports. It returns NULL on success and
   preserves an existing plan on failure. A backend consumes cfg PLUS pec and
   poles: an ordinary cell-centered material cannot represent a zero-thickness
   conductor. mk_fdtd_auto_init applies all three to the CPU solver.
   Coordinates are in meters, positive-axis line ports in ohms. For slab
   interfaces the frozen Ampere update already weights the tangential
   permittivity by the adjoining portions of the dual face. Refine the
   staircase to assess oblique geometry. Manually imposed electric fields
   and point sources must also respect the exported internal PEC mask. See
   mk_fdtd_auto_grid.h for the homogeneous phase bound; this bound alone
   cannot qualify a device. */
#ifndef MK_FDTD_AUTO_H
#define MK_FDTD_AUTO_H
#include "mk_fdtd_auto_grid.h"
#include <stdio.h>

/* One tab-separated row per vertex including both endpoints. A successful
   return includes flushing the report. The caller retains the stream. */
static inline int mk_fdtd_auto_write_axes(const mk_fdtd_auto *p,FILE *stream)
{
    static const char *const label[]={"boundary","fixed","metal","wavelength","ratio"};
    if (!p || !stream || !p->cells) return 0;
    if (fputs("axis\tvertex\tcoordinate_m\treason\n",stream)==EOF) return 0;
    for (int a=0;a<3;++a) {
        int end=p->cfg.n[a];
#if defined(MK_MUTATE) && MK_MUTATE == 3047
        --end;
#endif
        for (int j=0;j<=end;++j) {
            unsigned int why=p->reason[a][j];
            if (why>=sizeof label/sizeof *label ||
                fprintf(stream,"%c\t%d\t%.17g\t%s\n","xyz"[a],j,p->axis[a][j],label[why])<0) return 0;
        }
    }
    return fflush(stream)==0;
}

static inline int mk_fdtd_auto_vertex_(const double *x,int n,double value)
{
    int lo=0,hi=n;
    while (lo<hi) { int m=lo+(hi-lo)/2; if (x[m]<value) lo=m+1; else hi=m; }
    return x[lo]==value?lo:-1;
}

static inline const char *mk_fdtd_auto_connect_(mk_fdtd_auto *p,const mk_fdtd_auto_scene *s)
{
    for (size_t i=0;i<s->nports;++i) {
        const mk_fdtd_auto_line *line=&s->ports[i]; mk_fdtd_port port={0};
        port.resistance=line->resistance;
        if (!mk_fdtd_passive_(port.resistance)) return "invalid port resistance";
        int changes=0;
        for (int a=0;a<3;++a) {
            int n=p->cfg.n[a];
            port.start[a]=mk_fdtd_auto_vertex_(p->axis[a],n,line->start[a]);
            int end=mk_fdtd_auto_vertex_(p->axis[a],n,line->end[a]);
            if (port.start[a]<0 || end<port.start[a]) return "port endpoints must follow positive Cartesian edges";
            if (end!=port.start[a]) { ++changes; port.axis=a; port.count=end-port.start[a]; }
        }
        if (changes!=1) return "port needs a nonzero, axis-aligned path";
        int a=port.axis,b=(a+1)%3,c=(a+2)%3;
        for (int t=1;t<=2;++t) {
            int d=(a+t)%3,q=port.start[d];
            if ((q==0 && p->cfg.face[2*d]!=MK_FDTD_PMC) ||
                (q==p->cfg.n[d] && p->cfg.face[2*d+1]!=MK_FDTD_PMC))
                return "port lies along a fixed outer wall";
        }
#if !defined(MK_MUTATE) || MK_MUTATE != 3043
        for (size_t j=0;j<i;++j) {
            const mk_fdtd_port *other=p->ports+j;
            if (other->axis==a && other->start[b]==port.start[b] && other->start[c]==port.start[c] &&
                other->start[a]<port.start[a]+port.count && port.start[a]<other->start[a]+other->count)
                return "line ports share electric edges";
        }
#else
        (void)b; (void)c;
#endif
#if !defined(MK_MUTATE) || MK_MUTATE != 3044
        if (p->pec) {
            int q[3]; memcpy(q,port.start,sizeof q);
            for (int j=0;j<port.count;++j,++q[a]) {
                size_t u=((size_t)q[0]*(p->cfg.n[1]+(size_t)1)+(size_t)q[1])*(p->cfg.n[2]+(size_t)1)+(size_t)q[2];
                if (p->pec[u]&(1<<a)) return "port crosses a fixed tangential sheet edge";
            }
        }
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3029
        port.count=1;
#endif
        p->ports[i]=port;
    }
    for (size_t i=0;i<s->nprobes;++i) {
        int c=s->probes[i].component;
        if (c<0 || c>=6) return "invalid Yee probe component";
        p->probes[i].component=c;
        for (int a=0;a<3;++a) {
            double v=s->probes[i].at[a], *x=p->axis[a];
            int n=p->cfg.n[a],mid=c<3?a==c:a!=c-3,lo=0,hi=n-mid;
            if (!(v>=x[0] && v<=x[n])) return "probe outside the computational domain";
            while (lo<hi) {
                int j=lo+(hi-lo)/2;
                double pt=mid?x[j]+0.5*(x[j+1]-x[j]):x[j];
                if (pt<v) lo=j+1; else hi=j;
            }
            double pt=mid?x[lo]+0.5*(x[lo+1]-x[lo]):x[lo];
            if (lo>0) {
                double prev=mid?x[lo-1]+0.5*(x[lo]-x[lo-1]):x[lo-1];
                if (fabs(v-prev)<=fabs(pt-v)) { --lo; pt=prev; }
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3030
            pt=x[lo];
#endif
            p->probes[i].index[a]=lo; p->probes[i].at[a]=pt;
        }
    }
    return NULL;
}

static inline const char *mk_fdtd_auto_fill_(mk_fdtd_auto *p,const mk_fdtd_auto_scene *s,
                                            const mk_fdtd_auto_geom *g,size_t sheet_count)
{
    p->cells=1; p->sites=1;
    for (int a=0;a<3;++a) {
        size_t n=(size_t)p->cfg.n[a];
        if (p->sites>SIZE_MAX/(n+1)) return "grid dimensions overflow";
        p->sites*=n+1; p->cells*=n;
    }
    if (p->sites>SIZE_MAX/(18*sizeof(double))) return "grid exceeds solver address space";
    p->properties_=malloc(3*p->cells*sizeof(double));
    p->material=malloc(p->cells*sizeof(int));
    if (sheet_count) p->pec=calloc(p->sites,sizeof *p->pec);
    if (!p->properties_ || !p->material || (sheet_count && !p->pec)) return "cell material allocation failed";
    double *eps=p->properties_, *mu=eps+p->cells, *sigma=mu+p->cells;
    p->cfg.eps_r=eps; p->cfg.mu_r=mu; p->cfg.sigma_e=sigma;
    size_t id=0;
    int *n=p->cfg.n;
    for (int i=0;i<n[0];++i) for (int j=0;j<n[1];++j) for (int k=0;k<n[2];++k,++id) {
        double point[3]={p->axis[0][i]+0.5*p->width_[0][i],p->axis[1][j]+0.5*p->width_[1][j],
                         p->axis[2][k]+0.5*p->width_[2][k]};
        int label=mk_fdtd_auto_material_at(g,point,0);
#if defined(MK_MUTATE) && MK_MUTATE == 3031
        label=0;
#endif
        p->material[id]=label; eps[id]=s->materials[label].eps_r;
        mu[id]=s->materials[label].mu_r; sigma[id]=s->materials[label].sigma;
    }
    if (p->pec) {
        size_t u=0;
        for (int i=0;i<=n[0];++i) for (int j=0;j<=n[1];++j) for (int k=0;k<=n[2];++k,++u) {
            int q[3]={i,j,k};
            for (int a=0;a<2;++a) if (q[a]<n[a]) {
                double pt[3]={p->axis[0][i],p->axis[1][j],p->axis[2][k]};
                pt[a]+=0.5*p->width_[a][q[a]];
                if (mk_fdtd_auto_pec_at(g,a,pt)) p->pec[u]|=(unsigned char)(1u<<a);
            }
        }
    }
    size_t nm=0;
    for (size_t m=0;m<s->nmaterials;++m) if (s->materials[m].npoles) ++nm;
    if (nm) {
        if (p->cells>SIZE_MAX/sizeof(double)/nm) return "pole fraction storage overflow";
        p->fractions_=malloc(nm*p->cells*sizeof(double)); p->poles=malloc(p->npoles*sizeof *p->poles);
        if (!p->fractions_ || !p->poles) return "pole allocation failed";
        size_t next=0,medium=0;
        for (size_t m=0;m<s->nmaterials;++m) if (s->materials[m].npoles) {
            double *fraction=p->fractions_+medium++*p->cells;
            for (size_t j=0;j<p->cells;++j)
#if defined(MK_MUTATE) && MK_MUTATE == 3040
                fraction[j]=1.0;
#else
                fraction[j]=p->material[j]==(int)m?1.0:0.0;
#endif
            for (size_t j=0;j<s->materials[m].npoles;++j) {
                p->poles[next]=s->materials[m].poles[j]; p->poles[next++].fraction=fraction;
            }
        }
    }
    p->nports=s->nports; p->nprobes=s->nprobes;
    if (p->nports) p->ports=malloc(p->nports*sizeof *p->ports);
    if (p->nprobes) p->probes=malloc(p->nprobes*sizeof *p->probes);
    if ((p->nports && !p->ports) || (p->nprobes && !p->probes)) return "port or probe allocation failed";
    return mk_fdtd_auto_connect_(p,s);
}

static inline const char *mk_fdtd_auto_fit_(mk_fdtd_auto_partition_ part[3],double ratio,double *pitch)
{
    for (;;) {
        int fits=1;
        for (int a=0;a<3;++a) {
            int n=mk_fdtd_auto_layout_(part[a].span,part[a].ns,part[a].edges,*pitch,ratio,NULL,NULL);
            if (n==-2) { fits=0; break; }
            if (n<2) return "unrepresentable axis or excessive vertex count";
            part[a].n=n;
        }
        if (fits) return NULL;
        /* Sample 32 candidate pitches per octave. A whole octave can skip a
           compatible pitch at a nearby sheet and unnecessarily shrink CFL dt. */
        double prior=*pitch; *pitch*=0.97857206208770013;
        if (!(*pitch<prior) || !mk_fdtd_positive_(*pitch)) return "required coordinates cannot be resolved";
    }
}

static inline const char *mk_fdtd_auto_build_growth_(mk_fdtd_auto *out,const mk_fdtd_auto_scene *s,double refinement,double base_ratio)
{
    if (!out || !s || !s->materials || !s->nmaterials || s->nmaterials>INT_MAX ||
        s->nshapes>(size_t)INT_MAX/4 || (s->nshapes && !s->shapes) ||
        s->nports>(size_t)INT_MAX/4 || (s->nports && !s->ports) ||
        s->nprobes>SIZE_MAX/sizeof(mk_fdtd_auto_probe) || (s->nprobes && !s->probes) ||
        !mk_fdtd_positive_(s->fmin) || !mk_fdtd_positive_(s->fmax) || !(s->fmax>s->fmin) ||
        !(s->phase_error>0.0 && s->phase_error<1.0) || !(refinement>=1.0 && isfinite(refinement)) ||
        (s->bounded!=0 && s->bounded!=1)) return "invalid scene, frequency band or quality";
    mk_fdtd_auto p={0}; mk_fdtd_auto_geom g={0};
    mk_fdtd_auto_partition_ part[3]={{0}}; mk_fdtd_auto_key_ *key=NULL;
    p.cells_per_wave=mk_fdtd_auto_cells_per_wave(s->phase_error);
    p.growth=1.0+(base_ratio-1.0)/refinement; p.cfg.courant=0.99;
    size_t sheets=0,capacity=2+2*s->nports;
    double feature=HUGE_VAL,max_eps=s->materials[0].eps_r,max_mu=s->materials[0].mu_r;
    int simple_cavity=!s->materials[0].npoles && s->materials[0].sigma==0.0;
    double *index=malloc(s->nmaterials*sizeof *index);
    const char *err="material workspace allocation failed";
    if (!index) goto finish;
    for (size_t i=0;i<s->nmaterials;++i) {
        index[i]=mk_fdtd_auto_index_(s->materials+i,s->fmin,s->fmax);
        if (!mk_fdtd_positive_(index[i])) { err="invalid material or unbounded in-band pole"; goto finish; }
        if (s->materials[i].npoles>SIZE_MAX/sizeof(mk_fdtd_pole)-p.npoles) { err="pole count overflow"; goto finish; }
        p.npoles+=s->materials[i].npoles;
    }
    err=mk_fdtd_auto_geom_init(&g,s->shapes,s->nshapes);
    if (err) goto finish;
    for (int a=0;a<3;++a) { p.interior_lo[a]=HUGE_VAL; p.interior_hi[a]=-HUGE_VAL; }
    for (size_t i=0;i<s->nshapes;++i) {
        const mk_fdtd_auto_shape *sh=s->shapes+i;
        if (sh->kind==MK_FDTD_AUTO_SHEET) ++sheets;
        else {
            if (sh->material<0 || (size_t)sh->material>=s->nmaterials) { err="shape material index out of range"; goto finish; }
            const mk_fdtd_auto_material *m=s->materials+sh->material;
            max_eps=fmax(max_eps,m->eps_r); max_mu=fmax(max_mu,m->mu_r);
            if (m->sigma>0.0 || m->npoles) simple_cavity=0;
        }
        size_t add=2;
        if (sh->kind==MK_FDTD_AUTO_MESH) add+=(size_t)sh->nv;
        if (sh->kind==MK_FDTD_AUTO_SHEET || sh->kind==MK_FDTD_AUTO_EXTRUSION) {
            if (sh->polygon.n>INT_MAX-2) { err="too many polygon coordinates"; goto finish; }
            add+=sh->polygon.n;
        }
        if (add>INT_MAX-1-capacity) { err="too many required vertices"; goto finish; }
        capacity+=add;
        for (int a=0;a<3;++a) {
            double lo=g.item[i].lo[a],hi=g.item[i].hi[a];
            if (hi>lo && !(s->bounded && lo==s->lo[a] && hi==s->hi[a])) feature=fmin(feature,hi-lo);
            p.interior_lo[a]=fmin(lo,p.interior_lo[a]); p.interior_hi[a]=fmax(hi,p.interior_hi[a]);
        }
    }
    for (size_t i=0;i<s->nports;++i) for (int a=0;a<3;++a) {
        double start=s->ports[i].start[a],end=s->ports[i].end[a];
        if (!(isfinite(start) && isfinite(end) && start<=end)) { err="invalid port coordinates"; goto finish; }
        if (end>start) feature=fmin(feature,end-start);
        p.interior_lo[a]=fmin(start,p.interior_lo[a]); p.interior_hi[a]=fmax(end,p.interior_hi[a]);
    }
    double margin=(-log(s->phase_error)/(12.566370614359172954*s->fmin))*(MK_FDTD_C0/index[0]);
#if defined(MK_MUTATE) && MK_MUTATE == 3039
    margin*=0.5;
#endif
    double longest=0.0;
    int closed=1;
    for (int a=0;a<3;++a) {
        for (int d=2*a;d<2*a+2;++d) {
            p.cfg.face[d]=s->bounded?s->face[d]:MK_FDTD_CPML;
            if (p.cfg.face[d]<MK_FDTD_PEC || p.cfg.face[d]>MK_FDTD_CPML) { err="invalid outer boundary"; goto finish; }
            if (p.cfg.face[d]!=MK_FDTD_PEC) closed=0;
        }
        if (s->bounded) { p.interior_lo[a]=s->lo[a]; p.interior_hi[a]=s->hi[a]; }
        else {
            for (size_t i=0;i<s->nprobes;++i) {
                double v=s->probes[i].at[a]; p.interior_lo[a]=fmin(p.interior_lo[a],v); p.interior_hi[a]=fmax(p.interior_hi[a],v);
            }
            p.interior_lo[a]-=margin; p.interior_hi[a]+=margin;
        }
        double length=p.interior_hi[a]-p.interior_lo[a];
        if (!mk_fdtd_positive_(length)) { err="invalid or empty spatial domain"; goto finish; }
        longest=fmax(longest,length);
    }
#if !defined(MK_MUTATE) || MK_MUTATE != 3032
    if (closed && simple_cavity && !sheets && !s->nports && longest<0.5*(MK_FDTD_C0/s->fmax)/sqrt(max_eps)/sqrt(max_mu)) {
        err="closed dielectric box cannot hold a half wavelength anywhere in the band"; goto finish;
    }
#else
    (void)closed; (void)longest; (void)max_eps; (void)max_mu; (void)simple_cavity;
#endif
    double pitch=feature;
    key=malloc(capacity*sizeof *key);
    if (!key) { err="axis key allocation failed"; goto finish; }
    for (int a=0;a<3;++a) {
        err=mk_fdtd_auto_partition_axis_(&part[a],&p,s,&g,index,a,&pitch,capacity,key);
        if (err) goto finish;
    }
    /* Refine the pitch the physical scene can actually accommodate. If the
       initial target was infeasible, dividing that target alone can produce
       several nominal refinements at essentially the same resolution. */
    err=mk_fdtd_auto_fit_(part,base_ratio,&pitch);
    if (err) goto finish;
    if (refinement>1.0) {
        pitch/=refinement;
        p.cells_per_wave*=refinement;
        if (!mk_fdtd_positive_(pitch) || !mk_fdtd_positive_(p.cells_per_wave)) { err="refinement exceeds floating-point range"; goto finish; }
        for (int a=0;a<3;++a) for (int j=0;j<part[a].ns;++j) part[a].span[j].maxstep/=refinement;
        err=mk_fdtd_auto_fit_(part,p.growth,&pitch);
        if (err) goto finish;
    }
    for (int a=0;a<3;++a) {
        err=mk_fdtd_auto_axis_(&p,s,&part[a],index[0],a,pitch);
        if (err) goto finish;
    }
    err=mk_fdtd_auto_fill_(&p,s,&g,sheets);
    if (!err) { mk_fdtd_auto_free(out); *out=p; p=(mk_fdtd_auto){0}; }
finish:
    for (int a=0;a<3;++a) { free(part[a].span); free(part[a].edges); }
    free(key); mk_fdtd_auto_geom_free(&g); free(index); mk_fdtd_auto_free(&p); return err;
}

static inline const char *mk_fdtd_auto_build(mk_fdtd_auto *out,const mk_fdtd_auto_scene *s,double refinement)
{
    return mk_fdtd_auto_build_growth_(out,s,refinement,1.5);
}

static inline int mk_fdtd_auto_init(mk_fdtd *state,const mk_fdtd_auto *p)
{
    mk_fdtd s={0};
    if (!state || !p || !mk_fdtd_init(&s,&p->cfg)) return 0;
    if (p->pec)
        for (size_t u=0;u<s.sites;++u) for (int a=0;a<2;++a) if (p->pec[u]&(1<<a)) {
#if defined(MK_MUTATE) && MK_MUTATE == 3033
            if (a==0) continue;
#endif
            s.keep_[a][u]=0.0; s.drive_[a][u]=0.0;
        }
    if (p->npoles && !mk_fdtd_set_poles(&s,p->poles,p->npoles)) { mk_fdtd_free(&s); return 0; }
    mk_fdtd_free(state); *state=s; return 1;
}
#include "mk_fdtd_auto_time.h"
#endif
