/* Automatic rectilinear Yee grids, SI. For the largest cell width h and
   wavelength lambda, the axial, vanishing-time-step phase lag bounds the
   homogeneous Yee symbol in every direction: asin(x)/x - 1, x=pi*h/lambda.
   The width cap changes at material projections. All intervals share the
   feature pitch, including across projection boundaries. mk_rgrid constructs
   the graded spans and positions aligned sheet edges at its half-plane offset.
   A scene with a mesh takes its axes from mk_fdtd_auto_size.h instead. */
#ifndef MK_FDTD_AUTO_GRID_H
#define MK_FDTD_AUTO_GRID_H
#include "mk_fdtd_auto_geom.h"
#include "mk_fdtd_disp.h"
#include "mk_rgrid.h"
#include <string.h>

typedef struct {
    double eps_r, sigma, mu_r; /* high-frequency eps for ADE; conductivity in S/m */
    const mk_fdtd_pole *poles; /* fractions supplied by this scene's cell labels */
    size_t npoles;
    /* 1: a perfect conductor, its other values unread. 0: taken for one when sigma makes it a good conductor over the
       band (mk_fdtd_auto_good_). -1: never; its cells then follow its skin depth. */
    int conductor;
} mk_fdtd_auto_material;

typedef struct {
    double start[3], end[3], resistance;
    int open; /* both ends touch a conductor on the grid or the scene is refused, but for an end allowed here: 1 the start, 2 the end */
} mk_fdtd_auto_line;
/* Transverse reach in meters from the port's line along -axis and +axis.
   Both zero select the original wire. A half model can extend from its
   symmetry plane in just one direction. A branch on an outer face that is
   not MK_FDTD_PMC (an aperture within half a cell of a conducting side
   wall) is refused: "port lies along a fixed outer wall". */
typedef struct { int axis; double minus,plus; } mk_fdtd_auto_width;
typedef struct { int component; double at[3]; } mk_fdtd_auto_pick;
typedef struct { int component, index[3]; double at[3]; } mk_fdtd_auto_probe;
typedef struct {
    const mk_fdtd_auto_material *materials; size_t nmaterials; /* background index 0 */
    const mk_fdtd_auto_shape *shapes; size_t nshapes;
    const mk_fdtd_auto_line *ports; size_t nports;
    const mk_fdtd_auto_pick *probes; size_t nprobes;
    double fmin, fmax, phase_error; /* Hz; fractional phase error per wavelength */
    int bounded, face[6]; /* zero: derive six open faces. One: supplied physical interior. */
    double lo[3], hi[3]; /* CPML, if selected, is appended outside this interior */
    /* Zero is the default in all that follows. The sizes are read in scenes with a mesh (mk_fdtd_auto_size.h). */
    double cells_part;  /* cells across a part's thickness: 1 */
    double cells_gap;   /* across a gap between separate conductors a port joins, and along a port: as many as a wavelength takes */
    double cells_slot;  /* across every other gap between conductors, the domain's conducting walls among them: 1; negative asks for none */
    double min_cell[3]; /* m: sizes by axis are not set below this; fixed planes may still lie closer */
    double max_cells, max_bytes; /* of the plan with its solver: refused above, before the cells are allocated */
    int accept_missed;  /* take a grid on which a part holds no cell center, or is thinner than a cell */
    double max_moved;   /* the greatest share of the gap or the part behind it a flat face may move by (mk_fdtd_auto_move): 0.05 */
    int disjoint;       /* the caller knows that shapes of equal priority do not overlap: not checked */
    int plain_edges;    /* 1: the cells at a solid conductor's square edges keep their material's values (mk_fdtd_auto_rims_) */
    const mk_fdtd_auto_width *port_widths; /* optional, nports entries */
} mk_fdtd_auto_scene;

/* One a shape. Sizes in m, 0 where there is none or none was measured; a small share of the part is thinner (mk_fdtd_auto_size.h). */
typedef struct {
    double thickness; /* through the part */
    double gap,slot;  /* to the conductors a port joins it to, and to the other separate ones */
    double across;             /* the fewest cells on a grid line through the thickness; below 1 it may have holes */
    double cells;              /* cells whose center it holds; mk_fdtd_auto_count stops at the first */
    int conductor;             /* 1 by its flag, 2 by its sigma, 0 not */
} mk_fdtd_auto_part;

/* A flat face of a mesh, normal to an axis and with a twentieth of the surface at least, that no grid plane holds: another
   plane lies too near. On the grid it is at the nearest plane. */
typedef struct {
    int shape,axis;
    double at,to;      /* m: where it is, and on the grid */
    double room,share; /* m: what it moves in, and |to-at| over it. A conductor's gap to the next one or to a conducting wall, else the thickness behind the face */
} mk_fdtd_auto_move;

typedef struct {
    mk_fdtd_config cfg;
    double *axis[3], *width_[3]; unsigned char *reason[3];
    double interior_lo[3], interior_hi[3], cells_per_wave, growth;
    size_t cells, sites, nports, nprobes, npoles;
    int *material; /* z-fast cell labels */
    unsigned char *pec; /* z-fast padded site; bit a fixes tangential E component a */
    mk_fdtd_port *ports;
    mk_fdtd_auto_probe *probes;
    mk_fdtd_pole *poles; /* spatial fractions owned here */
    double *properties_, *fractions_;
    mk_fdtd_auto_part *parts; size_t nparts; /* by shape */
    mk_fdtd_auto_move *moves; size_t nmoves; /* the greatest share first */
    size_t nrims;  /* cells with values scaled for a conductor's edge */
    /* With a width requested, the branches of logical port j occupy
       paths[path_offset[j]..path_offset[j+1]). Apply the same open-circuit
       voltage to them and sum their midpoint currents. ports[j] keeps the
       reference resistance of the whole aperture. */
    mk_fdtd_port *paths;
    size_t *path_offset;
} mk_fdtd_auto;

/* Why a cell is as narrow as it is. */
enum {
    MK_FDTD_AUTO_BY_WAVELENGTH, MK_FDTD_AUTO_BY_PART, MK_FDTD_AUTO_BY_GAP, MK_FDTD_AUTO_BY_SLOT,
    MK_FDTD_AUTO_BY_PLANES, /* between two fixed planes */
    MK_FDTD_AUTO_BY_PITCH   /* the one pitch of a scene without meshes: its shortest extent, port or tightest fit */
};
/* Reasons of a vertex after mk_rgrid's own. */
enum { MK_FDTD_AUTO_REASON_PART=MK_RGRID_RATIO+1, MK_FDTD_AUTO_REASON_GAP };

static inline void mk_fdtd_auto_free(mk_fdtd_auto *p)
{
    if (!p) return;
    for (int a=0;a<3;++a) { free(p->axis[a]); free(p->width_[a]); free(p->reason[a]); }
    free(p->material); free(p->pec); free(p->properties_); free(p->fractions_);
    free(p->ports); free(p->probes); free(p->poles); free(p->parts); free(p->moves);
    free(p->paths); free(p->path_offset);
    *p=(mk_fdtd_auto){0};
}

static inline double mk_fdtd_auto_cells_per_wave(double error)
{
    if (!(error>0.0 && error<1.0)) return nan("");
    const double pi=3.14159265358979323846;
    double low=0.0, high=1.0;
    for (int it=0;it<60;++it) {
        double x=0.5*(low+high);
        /* The series avoids subtracting one for a tightly specified tolerance. */
        double e=x<0.001 ? x*x*(1.0/6.0+x*x*(3.0/40.0+x*x*5.0/112.0)) : asin(x)/x-1.0;
        if (e<=error) low=x; else high=x;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3025
    return 0.5*pi/low;
#else
    return pi/low;
#endif
}

static inline double mk_fdtd_auto_index_(const mk_fdtd_auto_material *m, double fmin_, double fmax_)
{
    if (!mk_fdtd_positive_(m->eps_r) || !mk_fdtd_positive_(m->mu_r) ||
        !mk_fdtd_passive_(m->sigma) || (m->npoles && !m->poles) || m->npoles>SIZE_MAX/sizeof(mk_fdtd_pole)) return nan("");
    double wmin=6.2831853071795864769*fmin_, wmax=6.2831853071795864769*fmax_;
    if (!mk_fdtd_positive_(wmin) || !mk_fdtd_positive_(wmax)) return nan("");
    double eps=m->eps_r+m->sigma/(wmin*MK_FDTD_EPS0);
    for (size_t i=0;i<m->npoles;++i) {
        const mk_fdtd_pole *p=m->poles+i;
        mk_fdtd_ade_coeff_ check;
        if (p->fraction || !mk_fdtd_ade_coeff_make_(&check,p,1.0/wmax)) return nan("");
        if (p->kind==MK_FDTD_DEBYE) eps+=p->delta_eps/hypot(1.0,wmin*p->tau);
        else if (p->kind==MK_FDTD_DRUDE) eps+=(p->omega/wmin)*(p->omega/hypot(wmin,p->gamma));
        else if (p->delta_eps>0.0) {
            /* |1-u^2+i g u| has its minimum at u^2=1-g^2/2, clipped to the band. */
            double g=p->gamma/p->omega, u=sqrt(fmax(0.0,1.0-0.5*g*g));
#if defined(MK_MUTATE) && MK_MUTATE == 3042
            u=wmin/p->omega;
#else
            u=fmin(wmax/p->omega,fmax(wmin/p->omega,u));
#endif
            eps+=p->delta_eps/hypot((1.0-u)*(1.0+u),g*u);
        }
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3026
    eps=m->eps_r;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3041
    return sqrt(eps);
#else
    return sqrt(eps)*sqrt(m->mu_r);
#endif
}

/* In a good conductor the fields fall as exp(-(1+j) z/depth), and curl H =
   sigma E gives E/H = (1+j)/(sigma depth) at its surface, of magnitude
   sqrt(w mu / sigma). Below error times free space's impedance at the top of
   the band it passes for a perfect one within that error. */
static inline int mk_fdtd_auto_good_(const mk_fdtd_auto_material *m, double fmax_, double error)
{
    double w=6.2831853071795864769*fmax_;
    if (m->conductor) return m->conductor>0;
#if defined(MK_MUTATE) && MK_MUTATE == 3052
    return 0; /* a metal given by its conductivity asks for cells of its skin depth */
#endif
    return m->sigma>0.0 && isfinite(m->sigma) && m->mu_r>0.0 && sqrt(w*MK_FDTD_EPS0/m->sigma)*sqrt(m->mu_r)<=error;
}

/* A plate with the current on one side has the impedance Z coth((1+j) t/depth);
   coth is within error of 1 from the thickness returned, at the band's bottom. */
static inline double mk_fdtd_auto_skin_(const mk_fdtd_auto_material *m, double fmin_, double error)
{
    double depth=1.0/sqrt(3.14159265358979323846*fmin_*MK_FDTD_MU0*m->mu_r*m->sigma);
    return 0.5*depth*log(2.0/error);
}

typedef struct { double x; int side; } mk_fdtd_auto_key_;
static inline int mk_fdtd_auto_sort_(const void *pa, const void *pb)
{
    const mk_fdtd_auto_key_ *a=pa,*b=pb;
    return (a->x>b->x)-(a->x<b->x);
}

/* Fixed endpoints take precedence if a line port or an interface and a
   displaced sheet edge need the same coordinate on the tensor-product grid. */
static inline size_t mk_fdtd_auto_keys_(const mk_fdtd_auto_scene *s, const mk_fdtd_auto_geom *g,
                                        int a, double low, double high, mk_fdtd_auto_key_ *key)
{
    size_t n=0;
    key[n++]=(mk_fdtd_auto_key_){low,0}; key[n++]=(mk_fdtd_auto_key_){high,0};
    for (size_t i=0;i<s->nshapes;++i) {
        const mk_fdtd_auto_shape *sh=s->shapes+i;
        if (sh->kind==MK_FDTD_AUTO_MESH) continue;
        if (sh->kind==MK_FDTD_AUTO_BOX || a==2) {
            key[n++]=(mk_fdtd_auto_key_){g->item[i].lo[a],0};
            key[n++]=(mk_fdtd_auto_key_){g->item[i].hi[a],0};
        }
        if (a==2 || (sh->kind!=MK_FDTD_AUTO_SHEET && sh->kind!=MK_FDTD_AUTO_EXTRUSION)) continue;
        size_t begin=0;
        for (size_t ring=0;ring<sh->polygon.nr;++ring) {
            size_t end=sh->polygon.end[ring];
            for (size_t j=begin;j<end;++j) {
                mk_poly2_i v=sh->polygon.p[j], w=sh->polygon.p[j+1==end?begin:j+1];
                double x=(double)(a?v.y:v.x)*sh->unit;
                if (sh->kind==MK_FDTD_AUTO_SHEET) {
                    int64_t c=a?v.y:v.x, d=a?w.y:w.x;
                    if (c!=d) {
                        mk_poly2_i prev=sh->polygon.p[j==begin?end-1:j-1];
                        if (c!=(a?prev.y:prev.x)) key[n++]=(mk_fdtd_auto_key_){x,0};
                        continue;
                    }
                    double middle=0.5*((double)(a?v.x:v.y)*sh->unit)+0.5*((double)(a?w.x:w.y)*sh->unit);
                    /* Beside 0 the next number is too small for the polygon test: a rounding step of the sheet's size. */
#if defined(MK_MUTATE) && MK_MUTATE == 3058
                    double off=0.0;
#else
                    double off=x==0.0?DBL_EPSILON*fmax(fabs(g->item[i].lo[a]),fabs(g->item[i].hi[a])):0.0;
#endif
                    double right=nextafter(x+off,HUGE_VAL), left=nextafter(x-off,-HUGE_VAL);
                    int plus=mk_fdtd_auto_inside_xy_(sh,a?middle:right,a?right:middle);
                    int minus=mk_fdtd_auto_inside_xy_(sh,a?middle:left,a?left:middle);
#if defined(MK_MUTATE) && MK_MUTATE == 3038
                    key[n++]=(mk_fdtd_auto_key_){x, minus-plus};
#else
                    key[n++]=(mk_fdtd_auto_key_){x, plus-minus};
#endif
                } else key[n++]=(mk_fdtd_auto_key_){x,0};
            }
            begin=end;
        }

    }
    for (size_t i=0;i<s->nports;++i) {
        key[n++]=(mk_fdtd_auto_key_){s->ports[i].start[a],0};
        key[n++]=(mk_fdtd_auto_key_){s->ports[i].end[a],0};
    }
    qsort(key,n,sizeof *key,mk_fdtd_auto_sort_);
    size_t unique=0;
    for (size_t j=0;j<n;++j) {
        if (unique && key[unique-1].x==key[j].x) {
            if (key[unique-1].side!=key[j].side) key[unique-1].side=0;
        } else key[unique++]=key[j];
    }
    return unique;
}

typedef struct { double lo,hi,maxstep; int begin,edges; } mk_fdtd_auto_span_;
/* End coordinates, counts and widths come from the same rgrid operation.
   A common reduction at a tight clearance keeps the ratio across joins. */
static inline int mk_fdtd_auto_layout_(const mk_fdtd_auto_span_ *span, int ns,
                                      const mk_rgrid_edge *edges,double pitch,double ratio,
                                      double *x,unsigned char *why)
{
    int offset=0;
    for (int j=0;j<ns;++j) {
        int n=mk_rgrid_layout_(span[j].lo,span[j].hi,edges+span[j].begin,span[j].edges,
                               pitch,span[j].maxstep,sqrt(ratio),mk_rgrid_edge_fraction(),
                               x?x+offset:NULL,why?why+offset:NULL,INT_MAX-1-offset);
        if (n<0) return n;
        if (j && why) why[offset]=MK_RGRID_FIXED;
        offset+=n-1;
    }
    return offset+1;
}

static inline int mk_fdtd_auto_layer_(double face,double step,int sign,double target,double cap,
                                      double ratio,int minimum,double *x,unsigned char *why)
{
    double distance=0.0;
    int n=0;
    cap=fmax(cap,step/ratio);
    while (distance<target || n<minimum) {
        if (n>=INT_MAX-2) return -1;
        step=fmin(cap,step*sqrt(ratio));
        double next=distance+step;
        if (!(next>distance && isfinite(next))) return -1;
        distance=next;
        ++n;
        if (x) { x[sign*n]=face+sign*distance; why[sign*n]=step>=cap?MK_RGRID_WAVELENGTH:MK_RGRID_RATIO; }
    }
    return n;
}

/* Variable material wavelength across the Cartesian slabs. Each projected
   shape bounds the index wherever its bounding box crosses the slab. */
typedef struct { mk_rgrid_edge *edges; mk_fdtd_auto_span_ *span; int ns,n; } mk_fdtd_auto_partition_;
static inline const char *mk_fdtd_auto_partition_axis_(mk_fdtd_auto_partition_ *part,
                const mk_fdtd_auto *p,const mk_fdtd_auto_scene *s,const mk_fdtd_auto_geom *g,
                const unsigned char *conductor,const double *index,int a,double *pitch,size_t capacity,mk_fdtd_auto_key_ *key)
{
    mk_rgrid_edge *edges=part->edges=malloc(capacity*sizeof *edges);
    mk_fdtd_auto_span_ *span=part->span=malloc(capacity*sizeof *span);
    if (!edges || !span) return "axis workspace allocation failed";
    double lo=p->interior_lo[a],hi=p->interior_hi[a];
    size_t nk=mk_fdtd_auto_keys_(s,g,a,lo,hi,key);
    if (nk<2 || key[0].x!=lo || key[nk-1].x!=hi) return "shape or port outside the supplied domain";
    int ns=0,ne=0,begin=0;
    double base_step=(MK_FDTD_C0/s->fmax)/p->cells_per_wave;
    for (size_t k=1;k<nk;++k) {
        if (key[k].side && k+1<nk) { edges[ne++]=(mk_rgrid_edge){key[k].x,key[k].side}; continue; }
        double x=key[k].x, left=ns?span[ns-1].hi:lo, largest=index[0];
        for (size_t i=0;i<s->nshapes;++i)
            if (s->shapes[i].kind!=MK_FDTD_AUTO_SHEET && !conductor[i] && g->item[i].lo[a]<x && g->item[i].hi[a]>left)
                largest=fmax(largest,index[s->shapes[i].material]);
#if defined(MK_MUTATE) && MK_MUTATE == 3027
        largest=index[0];
#endif
        span[ns++]=(mk_fdtd_auto_span_){left,x,base_step/largest,begin,ne-begin};
        begin=ne;
        *pitch=fmin(*pitch,base_step/largest);
    }
    part->ns=ns;
    return NULL;
}

/* The plan's axis from the interior's n vertices and their reasons: absorbing layers outside, widths, the ratio checked. */
static inline const char *mk_fdtd_auto_axis_(mk_fdtd_auto *p,const mk_fdtd_auto_scene *s,const double *interior,
                              const unsigned char *reason,int n,double background,int a)
{
    double lo=p->interior_lo[a],hi=p->interior_hi[a],base_step=(MK_FDTD_C0/s->fmax)/p->cells_per_wave;
    /* Integral of sigma(x) with cubic grading fixes the continuum round-trip
       attenuation. Bound maximum one-cell attenuation by one neper. */
    int layer[2]={0,0};
    double min_cells=ceil(-2.0*log(s->phase_error)), target=0.25*MK_FDTD_C0/(s->fmax*background);
    double cap=fmin(base_step/background,target/fmax(1.0,min_cells));
    for (int side=0;side<2;++side) if (p->cfg.face[2*a+side]==MK_FDTD_CPML) {
        double step=side?interior[n-1]-interior[n-2]:interior[1]-interior[0];
        layer[side]=mk_fdtd_auto_layer_(side?hi:lo,step,side?1:-1,target,cap,p->growth,(int)min_cells,NULL,NULL);
        if (layer[side]<1) return "unrepresentable absorbing layer";
    }
    if (layer[0]>INT_MAX-n-layer[1]) return "axis vertex count overflow";
    int total=n+layer[0]+layer[1];
    p->axis[a]=malloc((size_t)total*sizeof(double)); p->reason[a]=malloc((size_t)total);
    p->width_[a]=malloc((size_t)(total-1)*sizeof(double));
    if (!p->axis[a] || !p->reason[a] || !p->width_[a]) return "axis allocation failed";
    double *x=p->axis[a]+layer[0];
    unsigned char *why=p->reason[a]+layer[0];
    memcpy(x,interior,(size_t)n*sizeof *x); memcpy(why,reason,(size_t)n);
    for (int side=0;side<2;++side) if (layer[side]) {
        int j=side?n-1:0,dir=side?1:-1;
        double step=dir*(x[j]-x[j-dir]);
        mk_fdtd_auto_layer_(x[j],step,dir,target,cap,p->growth,(int)min_cells,x+j,why+j);
        why[j]=MK_RGRID_FIXED; why[j+dir*layer[side]]=MK_RGRID_BOUNDARY;
        double thick=dir*(x[j+dir*layer[side]]-x[j]);
        double sigma=-2.0*log(s->phase_error)*MK_FDTD_EPS0*(MK_FDTD_C0/background)/thick;
#if defined(MK_MUTATE) && MK_MUTATE == 3028
        sigma*=0.01;
#endif
        p->cfg.pml[2*a+side]=(mk_fdtd_pml){layer[side],3.0,sigma,1.0,0.0};
    }
    p->cfg.n[a]=total-1; p->cfg.spacing[a]=p->width_[a];
    /* A width is a difference of two rounded coordinates: away from the origin it carries an ulp of them. */
#if defined(MK_MUTATE) && MK_MUTATE == 3048
    double previous=0.0,ulp=0.0;
#else
    double previous=0.0,ulp=DBL_EPSILON*fmax(fabs(p->axis[a][0]),fabs(p->axis[a][total-1]));
#endif
    for (int j=0;j+1<total;++j) {
        double d=p->axis[a][j+1]-p->axis[a][j];
        if (!mk_fdtd_positive_(d) || (j && fmax(d,previous)>p->growth*fmin(d,previous)*(1.0+64.0*DBL_EPSILON)+(1.0+p->growth)*ulp)) {
            return "coordinates cannot represent the requested adjacent-cell ratio";
        }
        p->width_[a][j]=d; previous=d;
    }
    return NULL;
}
#endif
