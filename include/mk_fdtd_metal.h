/* A good conductor occupies whole cells of the graded Yee mesh. Its tangential
   sheet current is subtracted in Ampere's law on every face touching the
   dielectric; the skin is excluded. Maloney and Smith (1992), pp. 39–41,
   eqs. (7)–(11), doi:10.1109/8.123351. The half-space, negligible displacement
   current approximation gives Y(s) = sqrt(sigma/(mu*s)); mk_fdtd_sibc.h
   supplies the same passive midpoint currents used on the outer walls.

   A dual electric face keeps only the adjoining dielectric quarters. A dual
   magnetic path stops at the conductor face. Curves have a cell-center
   staircase; the local planar law assumes metal thick against the skin depth. */
#ifndef MK_FDTD_METAL_H
#define MK_FDTD_METAL_H

#include "mk_fdtd_auto.h"
#include "mk_fdtd_sibc.h"

/* A cell label selects one medium. Zero sigma keeps the volume law in cfg,
   positive finite sigma [S/m] and mu_r select surface diffusion, +infinity
   is a perfect conductor. The last and first cases ignore mu_r. */
typedef struct { double sigma,mu_r; } mk_fdtd_metal_medium;

typedef struct {
    size_t site;
    int axis;
    double fraction,saved;
} mk_fdtd_metal_face_;

typedef struct {
    mk_fdtd_sibc_ *boundary;
    mk_fdtd_metal_face_ *face;
    double *area;
    size_t faces;
} mk_fdtd_metal_;

static inline void mk_fdtd_metal_free_(void *context)
{
    mk_fdtd_metal_ *m=context;
    if (m->boundary) mk_fdtd_sibc_free_(m->boundary);
    free(m->area); free(m->face); free(m);
}

static inline void mk_fdtd_metal_load_(const void *context,const mk_fdtd *s,double *mass)
{
    const mk_fdtd_metal_ *m=context;
    mk_fdtd_sibc_load_(m->boundary,s,mass);
}

/* On a box wall there is just one transverse half-cell in its normal
   direction. Its exposed length fraction therefore equals its area fraction. */
static inline double mk_fdtd_metal_area_(const void *context,int a,size_t u)
{
    const mk_fdtd_metal_ *m=context;
    const mk_fdtd_sibc_ *w=m->boundary;
    size_t lo=0,hi=w->count;
    while (lo<hi) {
        size_t mid=lo+(hi-lo)/2;
        const mk_fdtd_sibc_edge_ *e=w->edge+mid;
        if (e->site<u || (e->site==u && e->component<a)) lo=mid+1;
        else hi=mid;
    }
    return lo<w->count && w->edge[lo].site==u && w->edge[lo].component==a?m->area[lo]:1.0;
}

static inline void mk_fdtd_metal_step_(void *context,mk_fdtd *s,int phase)
{
    mk_fdtd_metal_ *m=context;
    /* Surround just the electric curl, including its absorbing-layer memory.
       Voltage/current probes, sources and all other laws see physical H. */
    if (phase==MK_FDTD_PRE_E_ || phase==MK_FDTD_POST_E_)
        for (size_t j=0;j<m->faces;++j) {
            mk_fdtd_metal_face_ *f=m->face+j;
            double *h=s->field[3+f->axis]+f->site;
            if (phase==MK_FDTD_PRE_E_) {
                f->saved=*h;
#if !defined(MK_MUTATE) || MK_MUTATE != 3871
                *h*=f->fraction;
#endif
            } else *h=f->saved;
        }
    mk_fdtd_sibc_step_(m->boundary,s,phase);
}

typedef struct {
    const mk_fdtd_config *cfg;
    const int *labels;
    const double *strength;
} mk_fdtd_metal_grid_;

static inline size_t mk_fdtd_metal_cell_(const int n[3],const int q[3])
{
    return ((size_t)q[0]*(size_t)n[1]+(size_t)q[1])*(size_t)n[2]+(size_t)q[2];
}

/* For E the masses are per full dual area; for H they are per exterior length. */
static inline int mk_fdtd_metal_coeff_(mk_fdtd *s,int c,size_t u,double mass,double sigma)
{
    double loss=0.5*s->dt*sigma,total=mass+loss;
    if (!mk_fdtd_positive_(mass) || !mk_fdtd_positive_(total)) return 0;
    s->keep_[c][u]=(mass-loss)/total;
    s->drive_[c][u]=s->dt/total;
    return mk_fdtd_positive_(s->drive_[c][u]);
}

/* A magnetic sample between two dielectric cells keeps the original law. */
static inline int mk_fdtd_metal_h_(mk_fdtd_metal_ *m,mk_fdtd *s,const mk_fdtd_metal_grid_ *g,
                                   int a,const int q[3],size_t u)
{
    int open=0,metal=0,side=0;
    size_t exterior=0;
    for (int i=q[a]-1;i<=q[a];++i) {
        if (i<0 || i==s->n[a]) continue;
        int z[3]={q[0],q[1],q[2]}; z[a]=i;
        size_t cell=mk_fdtd_metal_cell_(s->n,z);
        double w=g->strength[g->labels[cell]];
        if (w==0.0) { ++open; exterior=cell; side=i; }
        else metal=isinf(w)?2:1;
    }
    if (!metal) return 1;
    if (!open || metal==2) {
#if !defined(MK_MUTATE) || MK_MUTATE != 3874
        s->keep_[3+a][u]=s->drive_[3+a][u]=0.0;
#endif
        return 1;
    }
    double f=(0.5*s->d_[a][side])/s->dual_[a][q[a]];
    m->face[m->faces++]=(mk_fdtd_metal_face_){u,a,f,0.0};
    double mu=g->cfg->mu_r?g->cfg->mu_r[exterior]:1.0;
    double sigma=g->cfg->sigma_m?g->cfg->sigma_m[exterior]:0.0;
    return mk_fdtd_positive_(f) && mk_fdtd_metal_coeff_(s,3+a,u,MK_FDTD_MU0*mu,sigma);
}

static inline int mk_fdtd_metal_e_(mk_fdtd_metal_ *m,mk_fdtd *s,const mk_fdtd_metal_grid_ *g,
                                   int a,const int q[3],size_t u)
{
    int b=(a+1)%3,d=(a+2)%3,metal=0;
    double wb[2]={0},wd[2]={0},k[2][2]={{-1,-1},{-1,-1}};
    double eps=0.0,conductivity=0.0,area=0.0;
    for (int t=0;t<2;++t) {
        int i=q[b]-1+t,j=q[d]-1+t;
        if (i>=0 && i<s->n[b]) wb[t]=0.5*s->d_[b][i]/s->dual_[b][q[b]];
        if (j>=0 && j<s->n[d]) wd[t]=0.5*s->d_[d][j]/s->dual_[d][q[d]];
    }
    for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
        if (wb[i]==0.0 || wd[j]==0.0) continue;
        int z[3]={q[0],q[1],q[2]}; z[b]+=i-1; z[d]+=j-1;
        size_t cell=mk_fdtd_metal_cell_(s->n,z);
        k[i][j]=g->strength[g->labels[cell]];
        if (isinf(k[i][j])) { s->keep_[a][u]=s->drive_[a][u]=0.0; return 1; }
        if (k[i][j]>0.0) { ++metal; continue; }
        double part=wb[i]*wd[j];
        area+=part;
        eps+=part*(g->cfg->eps_r?g->cfg->eps_r[cell]:1.0);
        if (g->cfg->sigma_e) conductivity+=part*g->cfg->sigma_e[cell];
    }
    if (!metal) return 1;
    if (area==0.0) { s->keep_[a][u]=s->drive_[a][u]=0.0; return 1; }
#if defined(MK_MUTATE) && MK_MUTATE == 3872
    eps/=area; conductivity/=area;
#endif
    if (!mk_fdtd_metal_coeff_(s,a,u,MK_FDTD_EPS0*eps,conductivity)) return 0;
    double weight=0.0;
    for (int i=0;i<2;++i) for (int j=0;j<2;++j) if (k[i][j]==0.0) {
        /* A shared face contributes its half-width along the dual edge.
           A missing quadrant at a box wall has negative k and contributes none. */
        if (k[1-i][j]>0.0) weight+=k[1-i][j]*(wd[j]/s->dual_[b][q[b]]);
#if !defined(MK_MUTATE) || MK_MUTATE != 3873
        if (k[i][1-j]>0.0) weight+=k[i][1-j]*(wb[i]/s->dual_[d][q[d]]);
#endif
    }
    if (weight>0.0) {
#if defined(MK_MUTATE) && MK_MUTATE == 3870
        weight*=0.5;
#endif
        mk_fdtd_sibc_ *w=m->boundary;
        if (!mk_fdtd_positive_(weight*w->mass)) return 0;
        m->area[w->count]=area;
        w->edge[w->count++]=(mk_fdtd_sibc_edge_){u,a,weight,0.0};
    }
    return 1;
}

/* Replace a zero-initialized or owned state. labels are z-fast cell IDs,
   optional pec_edges are z-fast padded site bits for additional perfect sheets.
   Place sources in the exterior. To attach bulk poles directly afterwards,
   give them zero cell fraction in the excluded conductors.
   All inputs may be freed upon return. Invalid inputs or allocation failures
   leave out untouched. The fitting band is in Hz. */
static inline int mk_fdtd_metal_init(mk_fdtd *out,const mk_fdtd_config *cfg,const int *labels,
                                     const mk_fdtd_metal_medium *media,size_t nmedia,
                                     const unsigned char *pec_edges,double fmin_,double fmax_,int poles)
{
    if (!out || !cfg || !labels || !media || !nmedia || nmedia>SIZE_MAX/sizeof(double) ||
        !mk_fdtd_positive_(fmin_) || !mk_fdtd_positive_(fmax_) || poles<1 ||
#if defined(MK_MUTATE) && MK_MUTATE == 3878
        fmax_<fmin_
#else
        fmax_<=fmin_
#endif
       ) return 0;
    mk_fdtd s={0};
    if (!mk_fdtd_init(&s,cfg)) return 0;
    double *strength=malloc(nmedia*sizeof *strength);
    mk_fdtd_metal_ *m=calloc(1,sizeof *m);
    if (!strength || !m) goto fail;
    m->boundary=calloc(1,sizeof *m->boundary);
    if (!m->boundary) goto fail;
    for (size_t j=0;j<nmedia;++j) {
        double sigma=media[j].sigma;
        if (!(sigma>=0.0)) goto fail;
        strength[j]=sigma;
        if (sigma==0.0 || isinf(sigma)) continue;
        if (!mk_fdtd_positive_(media[j].mu_r)) goto fail;
        strength[j]=(sqrt(sigma)/sqrt(MK_FDTD_MU0))/sqrt(media[j].mu_r);
#if defined(MK_MUTATE) && MK_MUTATE == 3875
        strength[j]*=sqrt(media[j].mu_r);
#endif
        if (!mk_fdtd_positive_(strength[j])) goto fail;
    }
    size_t step[3]={(size_t)s.n[1]*(size_t)s.n[2],(size_t)s.n[2],1};
    size_t cells=(size_t)s.n[0]*step[0],faces=0,open=0;
    for (size_t u=0;u<cells;++u) {
        if (labels[u]<0 || (size_t)labels[u]>=nmedia) goto fail;
        open+=strength[labels[u]]==0.0;
    }
    if (!open) goto fail;
    for (int i=0;i<s.n[0];++i) for (int j=0;j<s.n[1];++j) for (int k=0;k<s.n[2];++k) {
        int q[3]={i,j,k}; size_t u=mk_fdtd_metal_cell_(s.n,q);
        double here=strength[labels[u]];
        for (int a=0;a<3;++a) if (q[a]+1<s.n[a]) {
            double next=strength[labels[u+step[a]]];
            faces+=(here==0.0 && next>0.0 && isfinite(next)) || (next==0.0 && here>0.0 && isfinite(here));
        }
    }
    mk_fdtd_sibc_ *w=m->boundary;
    mk_fdtd_sibc_config band={.f_min=fmin_,.f_max=fmax_,.poles=poles};
    if (!mk_fdtd_sibc_poles_(w,s.dt,&band)) goto fail;
    if (faces) {
        size_t edges=faces*4;
        if (edges>3*s.sites) edges=3*s.sites;
        if (faces>SIZE_MAX/sizeof *m->face || edges>SIZE_MAX/sizeof *w->edge) goto fail;
        m->face=malloc(faces*sizeof *m->face); w->edge=malloc(edges*sizeof *w->edge);
        m->area=malloc(edges*sizeof *m->area);
        if (!m->face || !w->edge || !m->area) goto fail;
    }
    mk_fdtd_metal_grid_ g={cfg,labels,strength};
    for (int i=0;i<=s.n[0];++i) for (int j=0;j<=s.n[1];++j) for (int k=0;k<=s.n[2];++k) {
        int q[3]={i,j,k}; size_t u=mk_fdtd_index(&s,i,j,k);
        for (int a=0;a<3;++a) {
            if (s.drive_[3+a][u]!=0.0 && !mk_fdtd_metal_h_(m,&s,&g,a,q,u)) goto fail;
            if (s.drive_[a][u]==0.0) continue;
            if (pec_edges && (pec_edges[u]&(1<<a))) s.keep_[a][u]=s.drive_[a][u]=0.0;
            else if (!mk_fdtd_metal_e_(m,&s,&g,a,q,u)) goto fail;
        }
    }
    if (w->count) {
        if ((size_t)poles>SIZE_MAX/sizeof *w->current/w->count) goto fail;
        w->current=calloc(w->count*(size_t)poles,sizeof *w->current);
        if (!w->current) goto fail;
    }
    if (!mk_fdtd_bind_(&s,&s.metal_,(mk_fdtd_effect_){.ctx=m,.release=mk_fdtd_metal_free_,
            .step=mk_fdtd_metal_step_,.load=w->count?mk_fdtd_metal_load_:NULL,
            .area=mk_fdtd_metal_area_})) goto fail;
    free(strength); mk_fdtd_free(out); *out=s; return 1;
fail:
    if (m) mk_fdtd_metal_free_(m);
    free(strength); mk_fdtd_free(&s); return 0;
}

/* Use the same scene used to build p. Explicit perfect conductors remain
   perfect, automatically classified good conductors use their material sigma
   and mu_r. Dispersive volume fractions stop at the excluded metal. */
static inline int mk_fdtd_auto_metal_init(mk_fdtd *out,const mk_fdtd_auto *p,
                                          const mk_fdtd_auto_scene *scene,int poles)
{
    if (!out || !p || !p->material || !scene || !scene->materials || !scene->nmaterials ||
        p->nparts!=scene->nshapes || (scene->nshapes && !scene->shapes) ||
        scene->nmaterials>SIZE_MAX/sizeof(mk_fdtd_metal_medium) || poles<1) return 0;
    size_t cells=1,sites=1;
    for (int a=0;a<3;++a) {
        int n=p->cfg.n[a];
        if (n<1 || n==INT_MAX || !p->axis[a] || !p->width_[a] || (size_t)n+1>SIZE_MAX/sites) return 0;
        cells*=(size_t)n; sites*=(size_t)n+1;
    }
    if (cells!=p->cells || sites!=p->sites || (p->npoles && !p->poles)) return 0;
    mk_fdtd_metal_medium *media=calloc(scene->nmaterials,sizeof *media);
    unsigned char *sheet=NULL;
    mk_fdtd_pole *terms=NULL;
    double *fraction=NULL;
    mk_fdtd_auto_geom geometry={0};
    mk_fdtd s={0};
    int ok=0,has_sheet=0;
    if (!media) goto done;
    for (size_t j=0;j<scene->nmaterials;++j) {
        const mk_fdtd_auto_material *v=scene->materials+j;
        if (v->conductor>0) media[j].sigma=HUGE_VAL;
        else if (!v->npoles && mk_fdtd_auto_good_(v,scene->fmax,scene->phase_error)) {
            media[j]=(mk_fdtd_metal_medium){v->sigma,v->mu_r};
#if defined(MK_MUTATE) && MK_MUTATE == 3876
            media[j].sigma=HUGE_VAL;
#endif
        }
    }
    for (size_t j=0;j<scene->nshapes;++j) has_sheet|=scene->shapes[j].kind==MK_FDTD_AUTO_SHEET;
    if (has_sheet) {
        if (mk_fdtd_auto_geom_init_(&geometry,scene->shapes,scene->nshapes,0)) goto done;
        sheet=calloc(p->sites,1);
        if (!sheet) goto done;
#if !defined(MK_MUTATE) || MK_MUTATE != 3877
        mk_fdtd_auto_sheets_(p,&geometry,sheet);
#endif
    }
    if (!mk_fdtd_metal_init(&s,&p->cfg,p->material,media,scene->nmaterials,sheet,
                            scene->fmin,scene->fmax,poles)) goto done;
    if (p->npoles) {
        if (p->npoles>SIZE_MAX/sizeof *terms) goto done;
        size_t groups=1;
        for (size_t j=1;j<p->npoles;++j) groups+=p->poles[j].fraction!=p->poles[j-1].fraction;
        if (groups>SIZE_MAX/sizeof *fraction/p->cells) goto done;
        terms=malloc(p->npoles*sizeof *terms); fraction=malloc(groups*p->cells*sizeof *fraction);
        if (!terms || !fraction) goto done;
        double *f=fraction;
        for (size_t j=0;j<p->npoles;++j) {
            if (!j || p->poles[j].fraction!=p->poles[j-1].fraction) {
                if (j) f+=p->cells;
                for (size_t u=0;u<p->cells;++u)
                    f[u]=media[p->material[u]].sigma!=0.0?0.0:p->poles[j].fraction?p->poles[j].fraction[u]:1.0;
            }
            terms[j]=p->poles[j]; terms[j].fraction=f;
        }
        if (!mk_fdtd_set_poles(&s,terms,p->npoles)) goto done;
    }
    mk_fdtd_free(out); *out=s; s=(mk_fdtd){0}; ok=1;
done:
    mk_fdtd_free(&s); mk_fdtd_auto_geom_free(&geometry);
    free(media); free(sheet); free(terms); free(fraction);
    return ok;
}

#endif
