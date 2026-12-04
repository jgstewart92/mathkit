/* Tetrahedra for a negative-inside field on a body-centered cubic lattice, and binary
   cuts of labelled tetrahedra. Header only. Coordinates, spacing and signed distances
   use one length unit. Supply a padded box, with the solid at least one spacing inside.
   Callbacks must be finite, deterministic and safe to call concurrently.
   Initialize owning outputs with {0}. A successful replacement releases the old storage.
   A negative return leaves the mesh and report intact. Free owned outputs with
   mk_tet_mesh_free or mk_tet_labels_free. Indices are zero-based, four per tetrahedron.
   The default uses minimum-index diagonals. Use mk_tet_stuff_bounded for the uniform paper stencils.
   mk_tet_check_angles measures the actual mesh against an inclusive interval in degrees.
   Cutoffs scale with the box (stuffing) or the mesh (cleaving, repair) by powers of two: mk_tet_scale_. */
#ifndef MK_TET_H
#define MK_TET_H
#include "mk_sdf.h"
#include "mk_vec.h"
#include <float.h>
#include <limits.h>
#include <math.h>
#include <setjmp.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef mk_v3 mk_tet_point;
typedef double (*mk_tet_field)(const void *, mk_tet_point);
typedef struct {
    int nv;
    long nt;
    double *x;                 /* xyz triples */
    int *t;                    /* quadruples, positive signed volume */
    long nwarp, ncut;
} mk_tet_mesh;

typedef struct {
    double min_dihedral, max_dihedral, min_vol, volume;
    long nonpositive, below10, hist[18]; /* minimum angles by 5 degrees, last bin >=85 */
    int nv;
    long nt, nwarp, ncut;
    double field_volume, volume_error;   /* mesh minus supplied reference, NaN if absent */
} mk_tet_stats;

/* INVALID: invalid argument or mesh index. MEMORY: allocation failed. RANGE: capacity
   or coordinate arithmetic exceeded its representation. ANGLE: a required cell-quality
   check failed. FIELD: a nonfinite field value or invalid sizing callback result. */
enum { MK_TET_INVALID = -1, MK_TET_MEMORY = -2, MK_TET_RANGE = -3,
       MK_TET_ANGLE = -4, MK_TET_FIELD = -5 };

static inline void mk_tet_mesh_free(mk_tet_mesh *m)
{
    if (m) { free(m->x); free(m->t); *m = (mk_tet_mesh){0}; }
}

#define mk_tet_point_ mk_v3_make
#define mk_tet_add_ mk_v3_add
#define mk_tet_sub_ mk_v3_sub
#define mk_tet_mul_ mk_v3_scale
#define mk_tet_mad_ mk_v3_mad
#define mk_tet_dot_ mk_v3_dot
#define mk_tet_cross_ mk_v3_cross

/* Keep the original operation order at cuts and in acceptance comparisons. */
static inline double mk_tet_len_(mk_v3 v) { return sqrt(mk_v3_dot(v, v)); }
static inline mk_v3 mk_tet_norm_(mk_v3 v)
{
    double l = mk_tet_len_(v);
    return l > 0 ? mk_v3_scale(v, 1.0 / l) : v;
}
static inline mk_v3 mk_tet_lerp_(mk_v3 a, mk_v3 b, double t)
{
    return mk_v3_mad(a, mk_v3_sub(b, a), t);
}
static inline double mk_tet_vol_(mk_v3 a, mk_v3 b, mk_v3 c, mk_v3 d)
{
    return mk_v3_dot(mk_v3_sub(b, a), mk_v3_cross(mk_v3_sub(c, a), mk_v3_sub(d, a))) / 6;
}
static inline int mk_tet_finite_(mk_v3 v) { return isfinite(v.x) && isfinite(v.y) && isfinite(v.z); }
static inline mk_v3 mk_tet_at_(const double *x, long i)
{
    return mk_v3_make(x[3*i], x[3*i+1], x[3*i+2]);
}
static inline int mk_tet_valid_(const mk_tet_mesh *m)
{
    if (!m || m->nt < 0 || m->nv < 0 || (m->nt && !m->t) || (m->nv && !m->x))
        return MK_TET_INVALID;
    if (m->nt > PTRDIFF_MAX / (long)sizeof(int[4])) return MK_TET_RANGE;
    for (long i = 0; i < m->nv; ++i) if (!mk_tet_finite_(mk_tet_at_(m->x, i))) return MK_TET_FIELD;
    for (long i = 0; i < 4*m->nt; ++i) if ((unsigned)m->t[i] >= (unsigned)m->nv) return MK_TET_INVALID;
    return 0;
}

/* Per-call ownership of work arrays. All allocation and unwinding happens on the
   caller's thread. Detaching a successful output leaves an ordinary malloc pointer.
   The jump target and ownership list outlive the automatic variables in the worker. */
typedef struct mk_tet_block_ {
    void *p;
    struct mk_tet_block_ *next;
} mk_tet_block_;
typedef struct {
    jmp_buf jump;
    int error;
    mk_tet_block_ *blocks;
} mk_tet_mem_;

static inline mk_tet_mem_ *mk_tet_begin_(void) { return (mk_tet_mem_ *)calloc(1, sizeof(mk_tet_mem_)); }
static inline void mk_tet_fail_(mk_tet_mem_ *m, int error)
{
    m->error = error;
    longjmp(m->jump, 1);
}
static inline size_t mk_tet_bytes_(mk_tet_mem_ *m, size_t n, size_t width)
{
    if (!width || n > (size_t)PTRDIFF_MAX / width) mk_tet_fail_(m, MK_TET_RANGE);
    return n ? n * width : 1;
}
static inline void *mk_tet_alloc_(mk_tet_mem_ *m, size_t n, size_t width)
{
    size_t size = mk_tet_bytes_(m, n, width);
    mk_tet_block_ *b = (mk_tet_block_ *)malloc(sizeof *b);
    if (!b) mk_tet_fail_(m, MK_TET_MEMORY);
    b->next = m->blocks; m->blocks = b;
    b->p = malloc(size);
    if (!b->p) mk_tet_fail_(m, MK_TET_MEMORY);
    return b->p;
}
static inline void *mk_tet_zero_(mk_tet_mem_ *m, size_t n, size_t width)
{
    void *p = mk_tet_alloc_(m, n, width);
    memset(p, 0, n * width);
    return p;
}
static inline mk_tet_block_ **mk_tet_block_at_(mk_tet_mem_ *m, void *p)
{
    mk_tet_block_ **b = &m->blocks;
    while (*b && (*b)->p != p) b = &(*b)->next;
    if (!*b) mk_tet_fail_(m, MK_TET_INVALID);
    return b;
}
static inline void *mk_tet_resize_(mk_tet_mem_ *m, void *p, size_t n, size_t width)
{
    if (!p) return mk_tet_alloc_(m, n, width);
    mk_tet_block_ *b = *mk_tet_block_at_(m, p);
    void *r = realloc(p, mk_tet_bytes_(m, n, width));
    if (!r) mk_tet_fail_(m, MK_TET_MEMORY);
    return b->p = r;
}
static inline void mk_tet_keep_(mk_tet_mem_ *m, void *p)
{
    if (p) {
        mk_tet_block_ **at = mk_tet_block_at_(m, p), *b = *at;
        *at = b->next;
        free(b);
    }
}
static inline void mk_tet_drop_(mk_tet_mem_ *m, void *p) { mk_tet_keep_(m, p); free(p); }
static inline void mk_tet_end_(mk_tet_mem_ *m)
{
    while (m->blocks) {
        mk_tet_block_ *b = m->blocks;
        m->blocks = b->next; free(b->p); free(b);
    }
    free(m);
}

typedef struct { long a, b; int value; } mk_tet_edge_entry_;
typedef struct { mk_tet_edge_entry_ *e; size_t cap, used; } mk_tet_edge_map_;
static inline size_t mk_tet_hash_(long a, long b)
{
    uint64_t x = (uint64_t)a * UINT64_C(0x9e3779b97f4a7c15) ^ (uint64_t)b * UINT64_C(0xc2b2ae3d27d4eb4f);
    return (size_t)(x ^ (x >> 31));
}
static inline void mk_tet_edges_init_(mk_tet_mem_ *m, mk_tet_edge_map_ *h, size_t expected)
{
    size_t c = 16;
    while (c / 2 < expected) {
        if (c > SIZE_MAX / 2) mk_tet_fail_(m, MK_TET_RANGE);
        c *= 2;
    }
    h->e = mk_tet_alloc_(m, c, sizeof *h->e); h->cap = c; h->used = 0;
    for (size_t i = 0; i < c; i++) h->e[i].a = -1;
}
static inline void mk_tet_edges_free_(mk_tet_mem_ *m, mk_tet_edge_map_ *h)
{
    mk_tet_drop_(m, h->e); *h = (mk_tet_edge_map_){0};
}
static inline size_t mk_tet_edge_pos_(const mk_tet_edge_map_ *h, long a, long b)
{
    size_t i = mk_tet_hash_(a, b) & (h->cap - 1);
    while (h->e[i].a >= 0 && (h->e[i].a != a || h->e[i].b != b)) i = (i + 1) & (h->cap - 1);
    return i;
}
static inline int *mk_tet_edge_(mk_tet_mem_ *m, mk_tet_edge_map_ *h, long a, long b, int create)
{
    if (a > b) { long s = a; a = b; b = s; }
    size_t i = mk_tet_edge_pos_(h, a, b);
    if (h->e[i].a >= 0) return &h->e[i].value;
    if (!create) return NULL;
    if (h->used >= h->cap / 2) {
        mk_tet_edge_map_ larger;
        mk_tet_edges_init_(m, &larger, h->cap);
        for (size_t j = 0; j < h->cap; j++) if (h->e[j].a >= 0)
            larger.e[mk_tet_edge_pos_(&larger, h->e[j].a, h->e[j].b)] = h->e[j];
        larger.used = h->used;
        mk_tet_edges_free_(m, h); *h = larger;
        i = mk_tet_edge_pos_(h, a, b);
    }
    h->e[i] = (mk_tet_edge_entry_){a, b, -1}; h->used++;
    return &h->e[i].value;
}

typedef struct { int out; long gid; } mk_tet_ref_;
static inline void mk_tet_pyramid_(mk_tet_ref_ p, mk_tet_ref_ a, mk_tet_ref_ b, mk_tet_ref_ c, mk_tet_ref_ d, int cell[2][4])
{
    long ac = a.gid < c.gid ? a.gid : c.gid, bd = b.gid < d.gid ? b.gid : d.gid;
    mk_tet_ref_ ring[4] = {a,b,c,d};
    int k = ac < bd ? 0 : 1;
    for (int i = 0; i < 2; ++i) {
        cell[i][0] = p.out; cell[i][1] = ring[k].out;
        cell[i][2] = ring[(k+i+1)%4].out; cell[i][3] = ring[(k+i+2)%4].out;
    }
}
static inline void mk_tet_prism_(const mk_tet_ref_ in[6], int cell[3][4])
{
    static const int perm[6][6] = {{0,1,2,3,4,5},{1,2,0,4,5,3},{2,0,1,5,3,4},
                                   {3,5,4,0,2,1},{4,3,5,1,0,2},{5,4,3,2,1,0}};
    int im = 0;
    for (int i = 1; i < 6; ++i) if (in[i].gid < in[im].gid) im = i;
    mk_tet_ref_ v[6];
    for (int i = 0; i < 6; ++i) v[i] = in[perm[im][i]];
    long a = v[1].gid < v[5].gid ? v[1].gid : v[5].gid, b = v[2].gid < v[4].gid ? v[2].gid : v[4].gid;
    const int ids[3][4] = {{0,1,2,a < b ? 5 : 4}, {0,a < b ? 1 : 4,a < b ? 5 : 2,a < b ? 4 : 5}, {0,4,5,3}};
    for (int t = 0; t < 3; ++t) for (int i = 0; i < 4; ++i) cell[t][i] = v[ids[t][i]].out;
}


typedef struct {
    int nx, ny, nz;
    mk_v3 lo;
    double h;
    long nb, n;
} mk_tet_lattice_;

static inline int mk_tet_box_(mk_tet_lattice_ *l, mk_v3 lo, mk_v3 hi, double h)
{
    double extent[3] = {hi.x - lo.x, hi.y - lo.y, hi.z - lo.z};
    if (!(h > 0) || !isfinite(h) || !mk_tet_finite_(lo) || !mk_tet_finite_(hi)) return MK_TET_INVALID;
    int n[3]; long nb = 1, nr = 1;
    for (int i = 0; i < 3; ++i) {
        if (!(extent[i] > 0)) return MK_TET_INVALID;
        double cells = ceil(extent[i] / h);
        if (cells < 1 || cells > INT_MAX-1) return MK_TET_RANGE;
        n[i] = (int)cells;
        if (nb > LONG_MAX / (n[i] + 1)) return MK_TET_RANGE;
        nb *= n[i]+1; nr *= n[i];
    }
    if (nb > PTRDIFF_MAX/(long)sizeof(mk_v3) - nr) return MK_TET_RANGE;
    mk_v3 far = mk_v3_make(lo.x + n[0]*h, lo.y + n[1]*h, lo.z + n[2]*h);
    if (!mk_tet_finite_(far)) return MK_TET_RANGE;
    *l = (mk_tet_lattice_){n[0], n[1], n[2], lo, h, nb, nb+nr};
    return 0;
}
static inline long mk_tet_corner_(const mk_tet_lattice_ *l, int i, int j, int k)
{
    return ((long)k * (l->ny+1) + j) * (l->nx+1) + i;
}
static inline long mk_tet_center_(const mk_tet_lattice_ *l, int i, int j, int k)
{
    return l->nb + ((long)k * l->ny + j) * l->nx + i;
}
static inline mk_v3 mk_tet_lpos_(const mk_tet_lattice_ *l, long id)
{
    if (id < l->nb) {
        int i = (int)(id%(l->nx+1)), j = (int)(id/(l->nx+1)%(l->ny+1)), k = (int)(id/((long)(l->nx+1)*(l->ny+1)));
        return mk_v3_make(l->lo.x+i*l->h, l->lo.y+j*l->h, l->lo.z+k*l->h);
    }
    id -= l->nb;
    int i = (int)(id%l->nx), j = (int)(id/l->nx%l->ny), k = (int)(id/((long)l->nx*l->ny));
    return mk_v3_make(l->lo.x+(i+0.5)*l->h, l->lo.y+(j+0.5)*l->h, l->lo.z+(k+0.5)*l->h);
}
/* Adjacent cube centers and the four corners of their common square in cyclic order. */
static inline int mk_tet_ring_(const mk_tet_lattice_ *l, int axis, int i, int j, int k, long *r, long c[4])
{
    int ii = i+(axis==0), jj = j+(axis==1), kk = k+(axis==2);
    if (ii >= l->nx || jj >= l->ny || kk >= l->nz) return 0;
    r[0] = mk_tet_center_(l,i,j,k); r[1] = mk_tet_center_(l,ii,jj,kk);
    c[0] = mk_tet_corner_(l,ii,jj,kk);
    long du = axis == 0 ? l->nx+1 : axis == 1 ? (long)(l->nx+1)*(l->ny+1) : 1;
    long dv = axis == 0 ? (long)(l->nx+1)*(l->ny+1) : axis == 1 ? 1 : l->nx+1;
    c[1] = c[0]+du; c[2] = c[1]+dv; c[3] = c[0]+dv;
    return 1;
}

typedef struct {
    const mk_tet_lattice_ *lat;
    const double *coords;                   /* NULL on the regular lattice */
    long n;
    double *val, *distance;
    mk_v3 *warp;
    unsigned char *snapped;
    int *out_id;
    mk_tet_edge_map_ cuts;
    mk_tet_field field;
    const void *ctx;
    mk_tet_mesh mesh;
    int cv, paper;
    long ct;
    double vmin, ftol;          /* the scale's cutoffs: mk_tet_scale_ */
} mk_tet_cut_;

static inline mk_v3 mk_tet_pos_(const mk_tet_cut_ *s, long i)
{
    return s->coords ? mk_tet_at_(s->coords, i) : mk_tet_lpos_(s->lat,i);
}
static inline mk_v3 mk_tet_wpos_(const mk_tet_cut_ *s, long i)
{
    return s->snapped[i] ? s->warp[i] : mk_tet_pos_(s,i);
}
static inline double mk_tet_eval_(mk_tet_mem_ *m, mk_tet_field f, const void *ctx, mk_v3 p)
{
    double v = f(ctx, p);
#if !defined(MK_MUTATE) || MK_MUTATE != 3602
    if (!isfinite(v) || !mk_tet_finite_(p)) mk_tet_fail_(m, MK_TET_FIELD);
#else
    (void)m;
#endif
    return v;
}
/* The Illinois variant of bracketed false position. The residual is in field units. */
static inline double mk_tet_root_(mk_tet_mem_ *m, const mk_tet_cut_ *s, mk_v3 a, mk_v3 b,
                                  double fa, double fb, mk_v3 *out)
{
    double ta = 0, tb = 1, t = fa / (fa-fb);
    int side = 0;
    for (int i = 0; i < 12; ++i) {
        t = (ta*fb-tb*fa)/(fb-fa);
        if (!(t >= 0 && t <= 1)) mk_tet_fail_(m, MK_TET_FIELD);
        double ft = mk_tet_eval_(m, s->field, s->ctx, mk_tet_lerp_(a,b,t));
        if (fabs(ft) < s->ftol) break;
        if ((ft < 0) == (fa < 0)) { ta = t; fa = ft; if (side == -1) fb *= 0.5; side = -1; }
        else { tb = t; fb = ft; if (side == 1) fa *= 0.5; side = 1; }
    }
    *out = mk_tet_lerp_(a,b,t);
    return t;
}
static inline double *mk_tet_samples_(mk_tet_mem_ *m, const mk_tet_lattice_ *l, mk_tet_field f, const void *ctx)
{
    double *v = mk_tet_alloc_(m,(size_t)l->n,sizeof *v);
    int bad = 0;
    MK_OMP_(omp parallel for schedule(dynamic,4096) reduction(|:bad))
    for (long i = 0; i < l->n; i++) {
        v[i] = f(ctx,mk_tet_lpos_(l,i));
        bad |= !isfinite(v[i]);
    }
#if !defined(MK_MUTATE) || MK_MUTATE != 3602
    if (bad) mk_tet_fail_(m,MK_TET_FIELD);
#else
    (void)bad;
#endif
    return v;
}
static inline void mk_tet_prepare_(mk_tet_mem_ *m, mk_tet_cut_ *s)
{
    s->distance = mk_tet_alloc_(m,(size_t)s->n,sizeof(double));
    s->warp = mk_tet_alloc_(m,(size_t)s->n,sizeof(mk_v3));
    s->snapped = mk_tet_zero_(m,(size_t)s->n,1);
    s->out_id = mk_tet_alloc_(m,(size_t)s->n,sizeof(int));
    for (long i = 0; i < s->n; ++i) { s->distance[i] = 1e30; s->out_id[i] = -1; }
    mk_tet_edges_init_(m,&s->cuts,64);
}
static inline void mk_tet_propose_(mk_tet_mem_ *m, mk_tet_cut_ *s, long a, long b, double alpha)
{
    double fa = s->val[a], fb = s->val[b];
    if (fa == 0 || fb == 0 || (fa < 0) == (fb < 0)) return;
    mk_v3 pa = mk_tet_pos_(s,a), pb = mk_tet_pos_(s,b), cp;
    double t = mk_tet_root_(m,s,pa,pb,fa,fb,&cp), length = mk_tet_len_(mk_v3_sub(pb,pa));
    if (t < alpha && t*length < s->distance[a]) { s->distance[a] = t*length; s->warp[a] = cp; }
    if (1-t < alpha && (1-t)*length < s->distance[b]) { s->distance[b] = (1-t)*length; s->warp[b] = cp; }
}
static inline int mk_tet_vertex_(mk_tet_mem_ *m, mk_tet_cut_ *s, mk_v3 p)
{
    if (s->cv == s->mesh.nv) {
        if (s->cv == INT_MAX) mk_tet_fail_(m, MK_TET_RANGE);
        s->cv = !s->cv ? 64 : s->cv > INT_MAX/2 ? INT_MAX : 2*s->cv;
        s->mesh.x = mk_tet_resize_(m,s->mesh.x,(size_t)s->cv,sizeof(double[3]));
    }
    long i = s->mesh.nv++;
    s->mesh.x[3*i] = p.x; s->mesh.x[3*i+1] = p.y; s->mesh.x[3*i+2] = p.z;
    return (int)i;
}
static inline int mk_tet_lvertex_(mk_tet_mem_ *m, mk_tet_cut_ *s, long i)
{
    if (s->out_id[i] < 0) s->out_id[i] = mk_tet_vertex_(m,s,mk_tet_wpos_(s,i));
    return s->out_id[i];
}
static inline void mk_tet_emit_(mk_tet_mem_ *m, mk_tet_cut_ *s, int a, int b, int c, int d)
{
    const double *x = s->mesh.x;
    double v = mk_tet_vol_(mk_tet_at_(x,a),mk_tet_at_(x,b),mk_tet_at_(x,c),mk_tet_at_(x,d));
    if (!isfinite(v)) mk_tet_fail_(m,MK_TET_RANGE);
    if (s->paper && v == 0) mk_tet_fail_(m,MK_TET_RANGE);
    if (!s->paper && fabs(v) < s->vmin) return;
    if (v < 0) { int tmp = c; c = d; d = tmp; }
#if defined(MK_MUTATE) && MK_MUTATE == 3590
    if (s->mesh.nt == 0) { int tmp = c; c = d; d = tmp; }
#endif
    if (s->ct == s->mesh.nt) {
        if (s->ct > PTRDIFF_MAX / (long)sizeof(int[4]) / 2) mk_tet_fail_(m,MK_TET_RANGE);
        s->ct = s->ct ? 2*s->ct : 128;
        s->mesh.t = mk_tet_resize_(m,s->mesh.t,(size_t)s->ct,sizeof(int[4]));
    }
    int *tet = s->mesh.t + 4*s->mesh.nt++;
    tet[0] = a; tet[1] = b; tet[2] = c; tet[3] = d;
}
static inline void mk_tet_clip_(mk_tet_mem_ *m, mk_tet_cut_ *s, const long tv[4])
{
    long neg[4], zer[4], pos[4];
    int nn = 0, nz = 0, np = 0;
    for (int i = 0; i < 4; ++i) {
        double v = s->val[tv[i]];
        if (v < 0) neg[nn++] = tv[i]; else if (v == 0) zer[nz++] = tv[i]; else pos[np++] = tv[i];
    }
    if (!nn) return;
#if defined(MK_MUTATE) && MK_MUTATE == 3603
    if (nn == 1) return;
#endif
    if (!np) {
        /* First-use numbering follows argument evaluation on the building compiler. */
        mk_tet_emit_(m,s,mk_tet_lvertex_(m,s,tv[0]),mk_tet_lvertex_(m,s,tv[1]),
                         mk_tet_lvertex_(m,s,tv[2]),mk_tet_lvertex_(m,s,tv[3]));
        return;
    }
    mk_tet_ref_ cut[4][4], vi[4], vz[4];
    for (int i = 0; i < nn; ++i) for (int j = 0; j < np; ++j) {
        long a = neg[i], b = pos[j];
        int *slot = mk_tet_edge_(m,&s->cuts,a,b,1);
        if (*slot < 0) {
            mk_v3 pa = mk_tet_wpos_(s,a), pb = mk_tet_wpos_(s,b), cp;
            mk_tet_root_(m,s,pa,pb,mk_tet_eval_(m,s->field,s->ctx,pa),mk_tet_eval_(m,s->field,s->ctx,pb),&cp);
            *slot = mk_tet_vertex_(m,s,cp); s->mesh.ncut++;
        }
        cut[i][j] = (mk_tet_ref_){*slot,s->n+*slot};
    }
    for (int i = 0; i < nn; ++i) vi[i] = (mk_tet_ref_){mk_tet_lvertex_(m,s,neg[i]),neg[i]};
    for (int i = 0; i < nz; ++i) vz[i] = (mk_tet_ref_){mk_tet_lvertex_(m,s,zer[i]),zer[i]};
    int cell[3][4], count;
    if (nn == 1) {
        int n = 0;
        cell[0][n++] = vi[0].out;
        for (int i = 0; i < nz; ++i) cell[0][n++] = vz[i].out;
        for (int i = 0; i < np; ++i) cell[0][n++] = cut[0][i].out;
        count = 1;
    } else if (nn == 2 && np == 1) {
        mk_tet_pyramid_(vz[0],vi[0],vi[1],cut[1][0],cut[0][0],cell);
        count = 2;
    } else {
        if (nn == 2) {
            mk_tet_ref_ p[6] = {vi[0],cut[0][0],cut[0][1],vi[1],cut[1][0],cut[1][1]};
            mk_tet_prism_(p,cell);
        } else {
            mk_tet_ref_ p[6] = {vi[0],vi[1],vi[2],cut[0][0],cut[1][0],cut[2][0]};
            mk_tet_prism_(p,cell);
        }
        count = 3;
    }
    for (int i = 0; i < count; ++i) mk_tet_emit_(m,s,cell[i][0],cell[i][1],cell[i][2],cell[i][3]);
}
static inline void mk_tet_compact_(mk_tet_mem_ *m, mk_tet_mesh *mesh)
{
    int *use = mk_tet_zero_(m,(size_t)mesh->nv,sizeof *use);
    for (long i = 0; i < 4*mesh->nt; ++i) use[mesh->t[i]] = 1;
    int nv = 0;
    for (long i = 0; i < mesh->nv; ++i) if (use[i]) {
        if (nv != i) memcpy(mesh->x+3L*nv,mesh->x+3*i,sizeof(double[3]));
        use[i] = nv++;
    }
    for (long i = 0; i < 4*mesh->nt; ++i) mesh->t[i] = use[mesh->t[i]];
    mesh->nv = nv;
    mk_tet_drop_(m,use);
}
static inline void mk_tet_uniform_(mk_tet_mem_ *m, mk_tet_cut_ *s)
{
    const mk_tet_lattice_ *l = s->lat;
    s->val = mk_tet_samples_(m,l,s->field,s->ctx);
    mk_tet_prepare_(m,s);
    for (int pass = 0; pass < 2; ++pass) {
        int nx = l->nx + !pass, ny = l->ny + !pass, nz = l->nz + !pass;
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
            long a = pass ? mk_tet_center_(l,i,j,k) : mk_tet_corner_(l,i,j,k);
            if (i+1 < nx) mk_tet_propose_(m,s,a,a+1,0.24999);
            if (j+1 < ny) mk_tet_propose_(m,s,a,a+nx,0.24999);
            if (k+1 < nz) mk_tet_propose_(m,s,a,a+(long)nx*ny,0.24999);
            if (pass) for (int q = 0; q < 8; ++q) {
                long b = mk_tet_corner_(l,i+(q&1),j+((q>>1)&1),k+((q>>2)&1));
                mk_tet_propose_(m,s,a,b,0.40173);
            }
        }
    }
    for (long i = 0; i < s->n; ++i) if (s->distance[i] < 1e29) {
        s->val[i] = 0; s->snapped[i] = 1; s->mesh.nwarp++;
    }
    for (int ax = 0; ax < 3; ++ax)
        for (int k = 0; k < l->nz; ++k) for (int j = 0; j < l->ny; ++j) for (int i = 0; i < l->nx; ++i) {
            long r[2], c[4];
            if (!mk_tet_ring_(l,ax,i,j,k,r,c)) continue;
            for (int q = 0; q < 4; ++q) {
                long tv[4] = {r[0],r[1],c[q],c[(q+1)%4]};
                mk_tet_clip_(m,s,tv);
            }
        }
}


/* Longest-edge bisection of the narrow-band background. The edge-to-star table's
   bucket count and traversal order determine tie choices between equally close warps. */
typedef struct { int (*t)[4]; unsigned char *dead; long n, cap; } mk_tet_cells_;
typedef struct { double *x, *v; int n, cap; } mk_tet_nodes_;
typedef struct { long *a, *b, *head, *next, *cell; size_t cap, n; long ni, ci; } mk_tet_stars_;
static inline size_t mk_tet_star_pos_(const mk_tet_stars_ *g, long a, long b)
{
    size_t i = mk_tet_hash_(a,b) & (g->cap-1);
    while (g->a[i] >= 0 && (g->a[i] != a || g->b[i] != b)) i = (i+1) & (g->cap-1);
    return i;
}
static inline size_t mk_tet_star_(mk_tet_mem_ *m, mk_tet_stars_ *g, long a, long b, int create)
{
    if (a > b) { long tmp = a; a = b; b = tmp; }
    if (create && g->n+1 > g->cap/2) {
        size_t old = g->cap;
        long *oa = g->a, *ob = g->b, *oh = g->head;
        if (old > SIZE_MAX/2) mk_tet_fail_(m,MK_TET_RANGE);
        g->cap = old ? 2*old : (1u<<22);
        g->a = mk_tet_alloc_(m,g->cap,sizeof(long));
        g->b = mk_tet_alloc_(m,g->cap,sizeof(long));
        g->head = mk_tet_alloc_(m,g->cap,sizeof(long));
        for (size_t i = 0; i < g->cap; ++i) g->a[i] = -1;
        for (size_t i = 0; i < old; ++i) if (oa[i] >= 0) {
            size_t s = mk_tet_star_pos_(g,oa[i],ob[i]);
            g->a[s] = oa[i]; g->b[s] = ob[i]; g->head[s] = oh[i];
        }
        mk_tet_drop_(m,oa); mk_tet_drop_(m,ob); mk_tet_drop_(m,oh);
    }
    size_t i = mk_tet_star_pos_(g,a,b);
    if (g->a[i] < 0) {
        if (!create) mk_tet_fail_(m,MK_TET_INVALID);
        g->a[i] = a; g->b[i] = b; g->head[i] = -1; g->n++;
    }
    return i;
}
static inline int mk_tet_new_node_(mk_tet_mem_ *m, mk_tet_nodes_ *n, mk_v3 p, double val)
{
    if (n->n == n->cap) {
        if (n->cap == INT_MAX) mk_tet_fail_(m,MK_TET_RANGE);
        n->cap = n->cap ? (n->cap > INT_MAX/2 ? INT_MAX : 2*n->cap) : 64;
        n->x = mk_tet_resize_(m,n->x,(size_t)n->cap,sizeof(double[3]));
        n->v = mk_tet_resize_(m,n->v,(size_t)n->cap,sizeof(double));
    }
    long i = n->n++;
    n->x[3*i] = p.x; n->x[3*i+1] = p.y; n->x[3*i+2] = p.z; n->v[i] = val;
    return (int)i;
}
static inline void mk_tet_new_cell_(mk_tet_mem_ *m, mk_tet_cells_ *cells, mk_tet_stars_ *g, const int q[4])
{
    if (cells->n == cells->cap) {
        if (cells->cap > PTRDIFF_MAX/(long)sizeof(int[4])/2) mk_tet_fail_(m,MK_TET_RANGE);
        cells->cap = cells->cap ? 2*cells->cap : 128;
        cells->t = mk_tet_resize_(m,cells->t,(size_t)cells->cap,sizeof(int[4]));
        cells->dead = mk_tet_resize_(m,cells->dead,(size_t)cells->cap,1);
    }
    long t = cells->n++;
    memcpy(cells->t[t],q,sizeof(int[4])); cells->dead[t] = 0;
    for (int a = 0; a < 4; ++a) for (int b = a+1; b < 4; ++b) {
        size_t i = mk_tet_star_(m,g,q[a],q[b],1);
        if (g->ni == g->ci) {
            if (g->ci > PTRDIFF_MAX/(long)sizeof(long)/2) mk_tet_fail_(m,MK_TET_RANGE);
            g->ci = g->ci ? 2*g->ci : 128;
            g->next = mk_tet_resize_(m,g->next,(size_t)g->ci,sizeof(long));
            g->cell = mk_tet_resize_(m,g->cell,(size_t)g->ci,sizeof(long));
        }
        g->cell[g->ni] = t; g->next[g->ni] = g->head[i]; g->head[i] = g->ni++;
    }
}
static inline double mk_tet_refedge_(const mk_tet_nodes_ *n, const int *q, int *ea, int *eb)
{
    double best = -1, longest = 0;
    long bk0 = 0, bk1 = 0;
    *ea = q[0]; *eb = q[1];
    for (int i = 0; i < 4; ++i) for (int j = i+1; j < 4; ++j) {
        int a = q[i], b = q[j];
        double l = mk_tet_len_(mk_v3_sub(mk_tet_at_(n->x,a),mk_tet_at_(n->x,b)));
        long k0 = a < b ? a : b, k1 = a < b ? b : a;
        if (l > best*(1+1e-9) || (l > best*(1-1e-9) && (k0 < bk0 || (k0 == bk0 && k1 < bk1)))) {
            if (l > best*(1+1e-9)) best = l;
            *ea = a; *eb = b; bk0 = k0; bk1 = k1;
        }
        longest = fmax(longest,l);
    }
    return longest;
}
static inline void mk_tet_refine_(mk_tet_mem_ *m, mk_tet_cells_ *c, mk_tet_nodes_ *n, mk_tet_stars_ *g,
                                  mk_tet_field size, const void *ctx)
{
    mk_tet_edge_map_ mid;
    mk_tet_edges_init_(m,&mid,64);
    long *stack = mk_tet_alloc_(m,4096,sizeof(long));
    for (long w = 0; w < c->n; ++w) {
        if (c->dead[w]) continue;
        int *q = c->t[w], ea, eb;
        mk_v3 center = mk_v3_scale(mk_v3_add(mk_v3_add(mk_tet_at_(n->x,q[0]),mk_tet_at_(n->x,q[1])),
                                             mk_v3_add(mk_tet_at_(n->x,q[2]),mk_tet_at_(n->x,q[3]))),0.25);
        double h = size(ctx,center);
        if (!isfinite(h) || !(h > 0)) mk_tet_fail_(m,MK_TET_FIELD);
        if (mk_tet_refedge_(n,q,&ea,&eb) <= h*(1+1e-6)) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 3599
        continue;
#endif
        int sp = 0;
        stack[sp++] = w;
        while (sp) {
            long u = stack[sp-1];
            if (c->dead[u]) { --sp; continue; }
            (void)mk_tet_refedge_(n,c->t[u],&ea,&eb);
            size_t s = mk_tet_star_(m,g,ea,eb,0);
            long first = g->head[s], blocker = -1;
            for (long k = first; k >= 0; k = g->next[k]) {
                long v = g->cell[k];
                if (c->dead[v]) continue;
                int fa, fb;
                (void)mk_tet_refedge_(n,c->t[v],&fa,&fb);
                if (!((fa == ea && fb == eb) || (fa == eb && fb == ea))) { blocker = v; break; }
            }
            if (blocker >= 0) {
                if (sp == 4096) mk_tet_fail_(m,MK_TET_RANGE);
                stack[sp++] = blocker;
                continue;
            }
            int *slot = mk_tet_edge_(m,&mid,ea,eb,1);
            if (*slot < 0) {
                mk_v3 a = mk_tet_at_(n->x,ea), b = mk_tet_at_(n->x,eb), p = mk_v3_scale(mk_v3_add(a,b),0.5);
                if (!mk_tet_finite_(p) || (p.x == a.x && p.y == a.y && p.z == a.z) ||
                                           (p.x == b.x && p.y == b.y && p.z == b.z)) mk_tet_fail_(m,MK_TET_RANGE);
                *slot = mk_tet_new_node_(m,n,p,1e30);
            }
            int middle = *slot;
            /* Appending retains every old incidence and next index, including across growth. */
            for (long k = first; k >= 0; k = g->next[k]) {
                long v = g->cell[k];
                if (c->dead[v]) continue;
                int x[4], y[4];
                memcpy(x,c->t[v],sizeof x); memcpy(y,x,sizeof y);
                for (int i = 0; i < 4; ++i) {
                    if (x[i] == ea) x[i] = middle;
                    if (y[i] == eb) y[i] = middle;
                }
                c->dead[v] = 1;
                mk_tet_new_cell_(m,c,g,x); mk_tet_new_cell_(m,c,g,y);
            }
            --sp;
        }
    }
    mk_tet_drop_(m,stack); mk_tet_edges_free_(m,&mid);
}
static inline void mk_tet_graded_(mk_tet_mem_ *m, mk_tet_cut_ *s, mk_tet_field size, const void *ctx)
{
    const mk_tet_lattice_ *l = s->lat;
    double *samples = mk_tet_samples_(m,l,s->field,s->ctx);
    int *id = mk_tet_alloc_(m,(size_t)l->n,sizeof(int));
    for (long i = 0; i < l->n; ++i) id[i] = -1;
    mk_tet_cells_ c = {0}; mk_tet_stars_ g = {0}; mk_tet_nodes_ n = {0};
    for (int axis = 0; axis < 3; ++axis)
        for (int k = 0; k < l->nz; ++k) for (int j = 0; j < l->ny; ++j) for (int i = 0; i < l->nx; ++i) {
            long r[2], ring[4];
            if (!mk_tet_ring_(l,axis,i,j,k,r,ring)) continue;
            for (int q = 0; q < 4; ++q) {
                long tv[4] = {r[0],r[1],ring[q],ring[(q+1)%4]};
                double minval = 1e30;
                for (int v = 0; v < 4; ++v) minval = fmin(minval,samples[tv[v]]);
                if (minval > l->h) continue;
                int row[4];
                for (int v = 0; v < 4; ++v) {
                    long a = tv[v];
                    if (id[a] < 0) id[a] = mk_tet_new_node_(m,&n,mk_tet_lpos_(l,a),samples[a]);
                    row[v] = id[a];
                }
                mk_tet_new_cell_(m,&c,&g,row);
            }
        }
    mk_tet_drop_(m,id); mk_tet_drop_(m,samples);
    mk_tet_refine_(m,&c,&n,&g,size,ctx);
    int bad = 0;
    MK_OMP_(omp parallel for schedule(dynamic,4096) reduction(|:bad))
    for (int i = 0; i < n.n; ++i) if (n.v[i] > 1e29) {
        n.v[i] = s->field(s->ctx,mk_tet_at_(n.x,i)); bad |= !isfinite(n.v[i]);
    }
    if (bad) mk_tet_fail_(m,MK_TET_FIELD);
    s->coords = n.x; s->n = n.n; s->val = n.v;
    mk_tet_prepare_(m,s);
    for (size_t i = 0; i < g.cap; ++i) if (g.a[i] >= 0) {
        long k = g.head[i];
        while (k >= 0 && c.dead[g.cell[k]]) k = g.next[k];
        if (k < 0) continue;
        long a = g.a[i], b = g.b[i];
        if (s->val[a] == 0 || s->val[b] == 0 || (s->val[a] < 0) == (s->val[b] < 0)) continue;
        mk_v3 d = mk_v3_sub(mk_tet_at_(n.x,b),mk_tet_at_(n.x,a));
        double len = mk_tet_len_(d), mx = fmax(fabs(d.x),fmax(fabs(d.y),fabs(d.z)));
        mk_tet_propose_(m,s,a,b, mx > len*(1-1e-9) ? 0.24999 : 0.40173);
    }
    for (int i = 0; i < n.n; ++i) s->snapped[i] = s->distance[i] < 1e29;
    /* Roll back the farthest warp in each nearly flat or inverted background cell. */
    for (int pass = 0; pass < 32; ++pass) {
        long undone = 0;
        for (long i = 0; i < c.n; ++i) if (!c.dead[i]) {
            int *q = c.t[i], far = -1;
            for (int j = 0; j < 4; ++j) if (s->snapped[q[j]] && (far < 0 || s->distance[q[j]] > s->distance[far])) far = q[j];
            if (far < 0) continue;
            double v0 = mk_tet_vol_(mk_tet_at_(n.x,q[0]),mk_tet_at_(n.x,q[1]),mk_tet_at_(n.x,q[2]),mk_tet_at_(n.x,q[3]));
            double v1 = mk_tet_vol_(mk_tet_wpos_(s,q[0]),mk_tet_wpos_(s,q[1]),mk_tet_wpos_(s,q[2]),mk_tet_wpos_(s,q[3]));
            if (v0 != 0 && v1/v0 < 0.01) { s->snapped[far] = 0; ++undone; }
        }
        if (!undone) break;
    }
    for (int i = 0; i < n.n; ++i) if (s->snapped[i]) { s->val[i] = 0; s->mesh.nwarp++; }
    for (long i = 0; i < c.n; ++i) if (!c.dead[i]) {
        long tv[4] = {c.t[i][0],c.t[i][1],c.t[i][2],c.t[i][3]};
        mk_tet_clip_(m,s,tv);
    }
}


/* Uniform stencils of Labelle and Shewchuk (2007), Fig. 3, §§3.2–4.1,
   Table 1, safe maximum-dihedral row. Positive denotes the exterior here. */
static inline int mk_tet_angles_(const mk_v3 p[4], double *mn, double *mx);
static inline double mk_tet_bisect_(mk_tet_mem_ *m, const mk_tet_cut_ *s, long u, long v, mk_v3 *p)
{
    long a = u < v ? u : v, b = u < v ? v : u;
    mk_v3 pa = mk_tet_lpos_(s->lat,a), pb = mk_tet_lpos_(s->lat,b);
    double lo = 0, hi = 1, t = 0.5;
    for (int k = 0; k < DBL_MANT_DIG; ++k) {
        t = (lo+hi)*0.5;
        *p = mk_tet_lerp_(pa,pb,t);
        double f = mk_tet_eval_(m,s->field,s->ctx,*p);
        if (f == 0 || t == lo || t == hi) break;
        if ((f < 0) == (s->val[a] < 0)) lo = t; else hi = t;
    }
    return u == a ? t : 1-t;
}
static inline void mk_tet_paper_warp_(mk_tet_mem_ *m, mk_tet_cut_ *s)
{
    const mk_tet_lattice_ *l = s->lat;
    for (long a = 0; a < l->n; ++a) {
        if (s->val[a] == 0) continue;
        int red = a >= l->nb;
        long local = red ? a-l->nb : a;
        int nx = l->nx+!red, ny = l->ny+!red, nz = l->nz+!red;
        int i = (int)(local%nx), j = (int)((local/nx)%ny), k = (int)(local/((long)nx*ny));
        long nb[14]; int n = 0;
        if (i) nb[n++] = a-1;
        if (i+1 < nx) nb[n++] = a+1;
        if (j) nb[n++] = a-nx;
        if (j+1 < ny) nb[n++] = a+nx;
        if (k) nb[n++] = a-(long)nx*ny;
        if (k+1 < nz) nb[n++] = a+(long)nx*ny;
        int nlong = n;
        for (int q = 0; q < 8; ++q) {
            int x = q&1, y = (q>>1)&1, z = (q>>2)&1;
            if (red) nb[n++] = mk_tet_corner_(l,i+x,j+y,k+z);
            else if (i>=x && i-x < l->nx && j>=y && j-y < l->ny && k>=z && k-z < l->nz)
                nb[n++] = mk_tet_center_(l,i-x,j-y,k-z);
        }
        double nearest = DBL_MAX;
        for (int e = 0; e < n; ++e) {
            long b = nb[e];
            if (s->val[b] == 0 || (s->val[a] < 0) == (s->val[b] < 0)) continue;
            mk_v3 cp;
            double t = mk_tet_bisect_(m,s,a,b,&cp);
            double alpha = e < nlong ? 0.24999 : 0.40173;
            double dist = t*(e < nlong ? 1 : 0.86602540378443864676);
            if (t < alpha && dist < nearest) { nearest = dist; s->warp[a] = cp; }
        }
        if (nearest < DBL_MAX) { s->snapped[a] = 1; s->val[a] = 0; ++s->mesh.nwarp; }
    }
}
typedef struct { int id; mk_v3 ref; } mk_tet_stencil_node_;
/* ref is the point in an unwarped reference tetrahedron, at the midpoint for an
   edge crossing. Its orientation distinguishes a positive subcell from a fold. */
static inline double mk_tet_det_(const mk_v3 p[4])
{
    return mk_v3_dot(mk_v3_sub(p[1],p[0]),mk_v3_cross(mk_v3_sub(p[2],p[0]),mk_v3_sub(p[3],p[0])));
}
static inline int mk_tet_accept_stencil_(mk_tet_mem_ *m, mk_tet_cut_ *s, const mk_tet_stencil_node_ *poly,
                                         int rows[][4], int nr, int diag[][2], int nd)
{
    for (int k = 0; k < nd; ++k) {
        int found = 0;
        for (int r = 0; r < nr && !found; ++r) {
            int a = 0, b = 0;
            for (int i = 0; i < 4; ++i) {
                int id = poly[rows[r][i]].id;
                a |= id == diag[k][0]; b |= id == diag[k][1];
            }
            found = a && b;
        }
        if (!found) return 0;
    }
    for (int r = 0; r < nr; ++r) {
        mk_v3 p[4], ref[4];
        for (int i = 0; i < 4; ++i) {
            mk_tet_stencil_node_ q = poly[rows[r][i]];
            p[i] = mk_tet_at_(s->mesh.x,q.id); ref[i] = q.ref;
        }
        double v = mk_tet_det_(p), w = mk_tet_det_(ref), mn, mx;
        if (!isfinite(v) || v == 0 || w == 0 || (v < 0) != (w < 0)) return 0;
        if (mk_tet_angles_(p,&mn,&mx) || mn < 9.0551 || mx > 160.5331) return 0;
    }
    for (int r = 0; r < nr; ++r)
        mk_tet_emit_(m,s,poly[rows[r][0]].id,poly[rows[r][1]].id,poly[rows[r][2]].id,poly[rows[r][3]].id);
    return 1;
}
static inline void mk_tet_halfcoord_(const mk_tet_lattice_ *l, long id, long xyz[3])
{
    int r = id >= l->nb;
    if (r) id -= l->nb;
    long nx = l->nx+!r, ny = l->ny+!r;
    xyz[0] = 2*(id%nx)+r; xyz[1] = 2*(id/nx%ny)+r; xyz[2] = 2*(id/(nx*ny))+r;
}
static inline void mk_tet_paper_clip_(mk_tet_mem_ *m, mk_tet_cut_ *s, const long tv[4])
{
    int neg[4], pos[4], zero[4], nn = 0, np = 0, nz = 0;
    for (int i = 0; i < 4; ++i) {
        double v = s->val[tv[i]];
        if (v < 0) neg[nn++] = i; else if (v > 0) pos[np++] = i; else zero[nz++] = i;
    }
    if (!nn) return;
    static const mk_v3 ref[4] = {{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    mk_v3 p0[4];
    for (int i = 0; i < 4; ++i) p0[i] = mk_tet_lpos_(s->lat,tv[i]);
    /* A reflected BCC cell has the opposite orientation to the reference simplex. */
    int reflect = mk_tet_det_(p0) < 0;
    mk_tet_stencil_node_ node[4], cut[4][4], poly[6];
    for (int i = 0; i < 4; ++i) {
        node[i].ref = ref[i];
        if (reflect) node[i].ref.x = -node[i].ref.x;
        if (s->val[tv[i]] <= 0) node[i].id = mk_tet_lvertex_(m,s,tv[i]);
    }
    for (int a = 0; a < nn; ++a) for (int b = 0; b < np; ++b) {
        int i = neg[a], j = pos[b];
        int *slot = mk_tet_edge_(m,&s->cuts,tv[i],tv[j],1);
        if (*slot < 0) {
            mk_v3 cp;
            (void)mk_tet_bisect_(m,s,tv[i],tv[j],&cp);
            *slot = mk_tet_vertex_(m,s,cp); ++s->mesh.ncut;
        }
        cut[a][b] = (mk_tet_stencil_node_){*slot,mk_v3_scale(mk_v3_add(node[i].ref,node[j].ref),0.5)};
    }
    /* A clipped triangle is a quadrilateral exactly when it has two inside vertices
       and one outside vertex. A long edge joins lattice points of the same color. */
    int diag[3][2], nd = 0;
    for (int a = 0; a < nn; ++a) for (int b = a+1; b < nn; ++b) for (int k = 0; k < np; ++k) {
        int i = neg[a], j = neg[b], o = pos[k];
        int ri = tv[i] >= s->lat->nb, rj = tv[j] >= s->lat->nb, ro = tv[o] >= s->lat->nb;
        int from_i;
        if (ri != rj) {
            from_i = rj == ro;                         /* diagonal ending on the truncated long edge */
#if defined(MK_MUTATE) && MK_MUTATE == 3613
            from_i = !from_i;
#endif
        }
        else {
            long x[3], y[3], z[3];
            mk_tet_halfcoord_(s->lat,tv[i],x); mk_tet_halfcoord_(s->lat,tv[j],y); mk_tet_halfcoord_(s->lat,tv[o],z);
            int greater = 0;
            for (int d = 0; d < 3; ++d) greater += 2*x[d] > y[d]+z[d];
            from_i = (greater%2) != ri;
#if defined(MK_MUTATE) && MK_MUTATE == 3614
            from_i = !from_i;
#endif
        }
        diag[nd][0] = node[from_i ? i : j].id;
        diag[nd++][1] = cut[from_i ? b : a][k].id;
    }
    int rows[3][4] = {{0,1,2,3}};
    if (!np || nn == 1) {
        if (!np) memcpy(poly,node,sizeof node);
        else {
            int n = 0; poly[n++] = node[neg[0]];
            for (int i = 0; i < nz; ++i) poly[n++] = node[zero[i]];
            for (int i = 0; i < np; ++i) poly[n++] = cut[0][i];
        }
        if (mk_tet_accept_stencil_(m,s,poly,rows,1,diag,nd)) return;
    } else if (nn == 2 && np == 1) {
        poly[0] = node[zero[0]]; poly[1] = node[neg[0]]; poly[2] = node[neg[1]];
        poly[3] = cut[1][0]; poly[4] = cut[0][0];
        for (int k = 0; k < 2; ++k) {
            for (int r = 0; r < 2; ++r) {
                rows[r][0] = 0; rows[r][1] = 1+k; rows[r][2] = 1+(k+r+1)%4; rows[r][3] = 1+(k+r+2)%4;
            }
            if (mk_tet_accept_stencil_(m,s,poly,rows,2,diag,nd)) return;
        }
    } else {
        if (nn == 2) {
            poly[0] = node[neg[0]]; poly[1] = cut[0][0]; poly[2] = cut[0][1];
            poly[3] = node[neg[1]]; poly[4] = cut[1][0]; poly[5] = cut[1][1];
        } else {
            for (int i = 0; i < 3; ++i) { poly[i] = node[neg[i]]; poly[3+i] = cut[i][0]; }
        }
        /* All six triangulations of a triangular prism. The original faces enforce
           the two diagonal rules. A free surface diagonal can use either valid fill. */
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) if (a != b) {
            int c = 3-a-b;
            int fill[3][4] = {{a,b,c,c+3},{a,b,b+3,c+3},{a,a+3,b+3,c+3}};
            if (mk_tet_accept_stencil_(m,s,poly,fill,3,diag,nd)) return;
        }
    }
    mk_tet_fail_(m,MK_TET_ANGLE);
}
static inline void mk_tet_paper_(mk_tet_mem_ *m, mk_tet_cut_ *s)
{
    const mk_tet_lattice_ *l = s->lat;
    s->val = mk_tet_samples_(m,l,s->field,s->ctx);
    mk_tet_prepare_(m,s);
    mk_tet_paper_warp_(m,s);
    for (int ax = 0; ax < 3; ++ax)
        for (int k = 0; k < l->nz; ++k) for (int j = 0; j < l->ny; ++j) for (int i = 0; i < l->nx; ++i) {
            long r[2], c[4];
            if (!mk_tet_ring_(l,ax,i,j,k,r,c)) continue;
            for (int q = 0; q < 4; ++q) {
                long tv[4] = {r[0],r[1],c[q],c[(q+1)%4]};
                mk_tet_paper_clip_(m,s,tv);
            }
        }
}


/* The power of two 2^k with 2^k <= x < 2^(k+1), or 1 when x is not a positive finite number. Thresholds that are
   lengths or volumes scale with it, so a shape scaled by a power of two meshes to the same cells, scaled exactly. */
static inline double mk_tet_scale_(double x)
{
    int e;
#if defined(MK_MUTATE) && MK_MUTATE == 4060
    x = 1; /* absolute thresholds: a cell 5 um across, in metres, falls under them */
#endif
    if (!(x > 0) || !isfinite(x)) return 1;
    (void)frexp(x,&e);
    return ldexp(1,e-1);
}
static inline int mk_tet_build_(mk_tet_mesh *out, mk_tet_field f, const void *ctx, mk_v3 lo, mk_v3 hi,
                                double h, mk_tet_field size, const void *size_ctx, int paper)
{
    if (!out || !f) return MK_TET_INVALID;
    mk_tet_lattice_ l;
    int rc = mk_tet_box_(&l,lo,hi,h);
    if (rc) {
#if defined(MK_MUTATE) && MK_MUTATE == 3597
        out->nv = 0;
#endif
        return rc;
    }
    mk_tet_mem_ *m = mk_tet_begin_();
    if (!m) return MK_TET_MEMORY;
    if (setjmp(m->jump)) { int e = m->error; mk_tet_end_(m); return e; }
    mk_tet_cut_ s = {.lat=&l,.n=l.n,.field=f,.ctx=ctx,.paper=paper};
    { /* the root's field tolerance 1e-7 and the smallest kept cell 1e-15 for a box whose largest side is 2 to 4 */
        double scale = 0.5*mk_tet_scale_(fmax(fmax(hi.x-lo.x,hi.y-lo.y),hi.z-lo.z));
        s.ftol = 1e-7*scale; s.vmin = 1e-15*scale*scale*scale;
    }
    if (size) mk_tet_graded_(m,&s,size,size_ctx);
    else if (paper) mk_tet_paper_(m,&s);
    else mk_tet_uniform_(m,&s);
    mk_tet_compact_(m,&s.mesh);
#if defined(MK_MUTATE) && MK_MUTATE == 3596
    s.mesh.nwarp = 0;
#endif
    mk_tet_keep_(m,s.mesh.x); mk_tet_keep_(m,s.mesh.t);
    mk_tet_mesh_free(out); *out = s.mesh;
    mk_tet_end_(m);
    return 0;
}
static inline int mk_tet_stuff(mk_tet_mesh *out, mk_tet_field f, const void *ctx, mk_v3 lo, mk_v3 hi, double h)
{
    return mk_tet_build_(out,f,ctx,lo,hi,h,NULL,NULL,0);
}
/* Sequential warping and BCC parity stencils, with every retained cell checked.
   The interval 9.0551 to 160.5331 degrees is Table 1's safe maximum-dihedral row. */
static inline int mk_tet_stuff_bounded(mk_tet_mesh *out, mk_tet_field f, const void *ctx, mk_v3 lo, mk_v3 hi, double h)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3612
    return mk_tet_stuff(out,f,ctx,lo,hi,h);
#else
    return mk_tet_build_(out,f,ctx,lo,hi,h,NULL,NULL,1);
#endif
}
/* The size callback gives the requested maximum background edge length at a centroid.
   The narrow band uses distance in the same units as h. */
static inline int mk_tet_stuff_graded(mk_tet_mesh *out, mk_tet_field f, const void *ctx, mk_v3 lo, mk_v3 hi,
                                      double h, mk_tet_field size, const void *size_ctx)
{
    return size ? mk_tet_build_(out,f,ctx,lo,hi,h,size,size_ctx,0) : MK_TET_INVALID;
}
static inline double mk_tet_grid_sample_(const void *ctx, mk_v3 v)
{
    const mk_sdf *g = (const mk_sdf *)ctx;
    double p[3] = {v.x,v.y,v.z};
#if defined(MK_MUTATE) && MK_MUTATE == 3598
    p[0] += g->h;
#endif
    return mk_sdf_sample(g,p);
}
static inline int mk_tet_stuff_grid(mk_tet_mesh *out, const mk_sdf *g, mk_v3 lo, mk_v3 hi, double h)
{
    if (!g || !g->d || !(g->h > 0) || !isfinite(g->h)) return MK_TET_INVALID;
    size_t n = 1;
    for (int i = 0; i < 3; ++i) {
        if (g->n[i] < 1 || !isfinite(g->lo[i])) return MK_TET_INVALID;
        if (n > (size_t)PTRDIFF_MAX/sizeof(float)/(unsigned)g->n[i]) return MK_TET_RANGE;
        n *= (unsigned)g->n[i];
    }
    return mk_tet_stuff(out,mk_tet_grid_sample_,g,lo,hi,h);
}

/* Around an edge e, the two cross products point to the two opposite vertices
   after the same quarter turn about e. atan2 resolves angles near 0 and 180.
   A common power-of-two scaling leaves the angles unchanged. */
static inline int mk_tet_angles_(const mk_v3 p[4], double *mn, double *mx)
{
    static const int pair[6][4] = {{0,1,2,3},{0,2,1,3},{0,3,1,2},{1,2,0,3},{1,3,0,2},{2,3,0,1}};
    double scale = 0;
    mk_v3 d[4];
    for (int i = 0; i < 4; ++i) {
        d[i] = mk_v3_sub(p[i],p[0]);
        scale = fmax(scale,fmax(fabs(d[i].x),fmax(fabs(d[i].y),fabs(d[i].z))));
    }
    if (scale == 0 || !isfinite(scale)) return MK_TET_RANGE;
    int ex = ilogb(scale);
    for (int i = 0; i < 4; ++i)
        d[i] = mk_v3_make(scalbn(d[i].x,-ex),scalbn(d[i].y,-ex),scalbn(d[i].z,-ex));
    *mn = 180; *mx = 0;
    for (int i = 0; i < 6; ++i) {
        const int *q = pair[i];
        mk_v3 e = mk_v3_sub(d[q[1]],d[q[0]]), u = mk_v3_sub(d[q[2]],d[q[0]]), v = mk_v3_sub(d[q[3]],d[q[0]]);
        mk_v3 a = mk_v3_cross(e,u), b = mk_v3_cross(e,v);
        double y = fabs(mk_v3_dot(a,v))*sqrt(mk_v3_dot(e,e)), x = mk_v3_dot(a,b);
        if (x == 0 && y == 0) return MK_TET_RANGE;
        double ang = atan2(y,x)*(180.0/3.14159265358979323846);
        if (ang < *mn) *mn = ang;
        if (ang > *mx) *mx = ang;
    }
    return 0;
}
static inline int mk_tet_report_(const mk_tet_mesh *mesh, double field_volume, mk_tet_stats *out)
{
    if (!out) return MK_TET_INVALID;
    int rc = mk_tet_valid_(mesh);
    if (rc) return rc;
    mk_tet_stats s = {.nv=mesh->nv,.nt=mesh->nt,.nwarp=mesh->nwarp,.ncut=mesh->ncut,
                      .min_vol=DBL_MAX,.min_dihedral=180,.field_volume=field_volume};
    for (long i = 0; i < mesh->nt; ++i) {
        mk_v3 p[4];
        for (int j = 0; j < 4; ++j) p[j] = mk_tet_at_(mesh->x,mesh->t[4*i+j]);
        double v = mk_tet_vol_(p[0],p[1],p[2],p[3]), mn, mx;
        if (!isfinite(v)) return MK_TET_RANGE;
        s.nonpositive += v <= 0;
        if (mk_tet_angles_(p,&mn,&mx)) {
            if (v != 0) return MK_TET_RANGE;
            mn = 0; mx = 180;
        }
        s.volume += v;
        s.min_vol = fmin(v,s.min_vol);
        s.min_dihedral = fmin(s.min_dihedral,mn); s.max_dihedral = fmax(s.max_dihedral,mx);
        int b = (int)(mn/5);
        s.hist[b < 17 ? b : 17]++;
        s.below10 += mn < 10;
    }
    if (!mesh->nt) s.min_vol = s.min_dihedral = s.max_dihedral = (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 3591
    s.min_dihedral += 1;
#elif defined(MK_MUTATE) && MK_MUTATE == 3592
    s.max_dihedral -= 1;
#elif defined(MK_MUTATE) && MK_MUTATE == 3593
    s.volume *= 2;
#elif defined(MK_MUTATE) && MK_MUTATE == 3595
    s.hist[0]++;
#endif
    s.volume_error = s.volume - field_volume;
#if defined(MK_MUTATE) && MK_MUTATE == 3594
    s.volume_error = field_volume - s.volume;
#endif
    if (!isfinite(s.volume) || (isfinite(field_volume) && !isfinite(s.volume_error))) return MK_TET_RANGE;
    *out = s;
    return 0;
}
/* The signed field's exact volume, or a separately integrated reference, is supplied
   by the caller. A finite set of samples cannot determine an arbitrary field's volume. */
static inline int mk_tet_measure(const mk_tet_mesh *mesh, double field_volume, mk_tet_stats *out)
{
    if (!(field_volume >= 0) || !isfinite(field_volume)) return MK_TET_INVALID;
    return mk_tet_report_(mesh,field_volume,out);
}
/* Independently estimate the volume of f < 0 in [lo,hi]. Sample at the midpoint in x
   and y, and integrate the negative part of each piecewise-linear z column. The box
   is divided exactly, with steps at most reference_h. Refine this step to check the
   field estimate, especially for thin features or multiple crossings in one step. */
static inline int mk_tet_measure_field(const mk_tet_mesh *mesh, mk_tet_field f, const void *ctx,
                                       mk_v3 lo, mk_v3 hi, double reference_h, mk_tet_stats *out)
{
    if (!mesh || !f || !out) return MK_TET_INVALID;
    mk_tet_lattice_ grid;
    int rc = mk_tet_box_(&grid,lo,hi,reference_h);
    if (rc) return rc;
    double dx = (hi.x-lo.x)/grid.nx, dy = (hi.y-lo.y)/grid.ny, dz = (hi.z-lo.z)/grid.nz;
    long double filled = 0;
    for (int j = 0; j < grid.ny; ++j) {
        for (int i = 0; i < grid.nx; ++i) {
            mk_v3 p = mk_v3_make(lo.x+(i+0.5)*dx,lo.y+(j+0.5)*dy,lo.z);
            double a = f(ctx,p);
            if (!isfinite(a)) return MK_TET_FIELD;
            for (int k = 1; k <= grid.nz; ++k) {
                p.z = k == grid.nz ? hi.z : lo.z+k*dz;
                double b = f(ctx,p);
                if (!isfinite(b)) return MK_TET_FIELD;
                if ((a < 0) == (b < 0)) {
                    if (a < 0) filled += 1;
                } else {
                    double inside = a < 0 ? -a : -b, outside = a < 0 ? b : a;
                    double scale = fmax(inside,outside);
                    long double u = (long double)inside/(long double)scale;
                    long double v = (long double)outside/(long double)scale;
                    filled += u/(u+v);
                }
                a = b;
            }
        }
    }
    long double volume = filled*(long double)dx*(long double)dy*(long double)dz;
    if (!isfinite(volume) || volume > (long double)DBL_MAX) return MK_TET_RANGE;
    return mk_tet_measure(mesh,(double)volume,out);
}
static inline int mk_tet_quality(const mk_tet_mesh *mesh, mk_tet_stats *out)
{
    return mk_tet_report_(mesh,(double)NAN,out);
}
static inline int mk_tet_check_angles(const mk_tet_mesh *mesh, double lo_deg, double hi_deg)
{
    if (!(0 <= lo_deg && lo_deg <= hi_deg && hi_deg <= 180)) return MK_TET_INVALID;
    mk_tet_stats s;
    int rc = mk_tet_quality(mesh,&s);
    if (rc) return rc;
    if (!s.nt || s.nonpositive) return MK_TET_ANGLE;
#if !defined(MK_MUTATE) || MK_MUTATE != 3600
    if (s.min_dihedral < lo_deg) return MK_TET_ANGLE;
#endif
#if !defined(MK_MUTATE) || MK_MUTATE != 3601
    if (s.max_dihedral > hi_deg) return MK_TET_ANGLE;
#endif
    return 0;
}

/* A conforming mesh with one byte of material per cell and up to eight interface flags per vertex.
   Initialize to {0}. A successful split or replacement may invalidate the array pointers. */
typedef struct {
    int nv, capv;
    double *x;
    unsigned char *iface;
    long nt;
    int *t;
    unsigned char *reg;
} mk_tet_labels;

typedef struct {
    long crossing_edges, snapped, snap_rejected, cut_nodes, cut_clamped, split_tets;
} mk_tet_cleave_stats;

static inline void mk_tet_labels_free(mk_tet_labels *mesh)
{
    if (!mesh) return;
    free(mesh->x);
    free(mesh->iface);
    free(mesh->t);
    free(mesh->reg);
    *mesh = (mk_tet_labels){0};
}

static inline int mk_tet_labels_valid_(const mk_tet_labels *mesh)
{
    if (!mesh || mesh->capv < mesh->nv || (mesh->nv && !mesh->iface) || (mesh->nt && !mesh->reg))
        return MK_TET_INVALID;
    mk_tet_mesh view = {.nv=mesh->nv, .nt=mesh->nt, .x=mesh->x, .t=mesh->t};
    return mk_tet_valid_(&view);
}

static inline void mk_tet_labels_commit_(mk_tet_mem_ *mem, mk_tet_labels *dst, mk_tet_labels *src)
{
    mk_tet_keep_(mem, src->x);
    mk_tet_keep_(mem, src->iface);
    mk_tet_keep_(mem, src->t);
    mk_tet_keep_(mem, src->reg);
    mk_tet_labels_free(dst);
    *dst = *src;
}

static inline mk_tet_point mk_tet_label_point_(const mk_tet_labels *mesh, int i)
{
    return mk_tet_at_(mesh->x,i);
}

static inline void mk_tet_label_put_(mk_tet_labels *mesh, int i, mk_tet_point point)
{
    double *p = mesh->x + 3 * (size_t)i;
    p[0] = point.x; p[1] = point.y; p[2] = point.z;
}

/* Each sorted triple is an entire face: internal neighbors agree on all three vertex ids. */
typedef struct { int v[3]; long tet; } mk_tet_lface_;
static inline int mk_tet_lface_compare_(const void *lhs, const void *rhs)
{
    const mk_tet_lface_ *a = lhs, *b = rhs;
    for (int i = 0; i < 3; i++)
        if (a->v[i] != b->v[i]) return a->v[i] < b->v[i] ? -1 : 1;
    return 0;
}
static inline mk_tet_lface_ *mk_tet_label_faces_(mk_tet_mem_ *mem, const int *tets, long nt)
{
    mk_tet_lface_ *faces = mk_tet_alloc_(mem, (size_t)nt, 4 * sizeof *faces);
    for (long t = 0; t < nt; t++) {
        for (int k = 0; k < 4; k++) {
            mk_tet_lface_ *f = &faces[4 * t + k];
            for (int j = 0; j < 3; j++) f->v[j] = tets[4 * t + j + (j >= k)];
            for (int a = 1; a < 3; a++)
                for (int b = a; b > 0 && f->v[b] < f->v[b - 1]; b--) {
                    int tmp = f->v[b]; f->v[b] = f->v[b - 1]; f->v[b - 1] = tmp;
                }
            f->tet = t;
        }
    }
    if (nt) qsort(faces, (size_t)nt * 4, sizeof *faces, mk_tet_lface_compare_);
    for (long i = 2; i < 4 * nt; i++)
        if (!mk_tet_lface_compare_(&faces[i - 2], &faces[i])) mk_tet_fail_(mem, MK_TET_INVALID);
    return faces;
}

/* Set every cell to region. Give the vertices on faces used once the boundary bits supplied by the caller. */
static inline int mk_tet_labels_from_mesh(mk_tet_labels *out, const mk_tet_mesh *mesh,
                                          unsigned char region, unsigned char boundary_bit)
{
    if (!out) return MK_TET_INVALID;
    int rc = mk_tet_valid_(mesh);
    if (rc) return rc;
    mk_tet_mem_ *mem = mk_tet_begin_();
    if (!mem) return MK_TET_MEMORY;
    if (setjmp(mem->jump)) { int e = mem->error; mk_tet_end_(mem); return e; }
    mk_tet_labels w = {.nv=mesh->nv, .capv=mesh->nv, .nt=mesh->nt};
    w.x = mk_tet_alloc_(mem, (size_t)w.nv, 3 * sizeof *w.x);
    w.iface = mk_tet_zero_(mem, (size_t)w.nv, 1);
    w.t = mk_tet_alloc_(mem, (size_t)w.nt, 4 * sizeof *w.t);
    w.reg = mk_tet_alloc_(mem, (size_t)w.nt, 1);
    if (w.nv) memcpy(w.x, mesh->x, (size_t)w.nv * 3 * sizeof *w.x);
    if (w.nt) {
        memcpy(w.t, mesh->t, (size_t)w.nt * 4 * sizeof *w.t);
#if defined(MK_MUTATE) && MK_MUTATE == 3604
        memset(w.reg, region ^ 1, (size_t)w.nt);
#else
        memset(w.reg, region, (size_t)w.nt);
#endif
    }
    mk_tet_lface_ *faces = mk_tet_label_faces_(mem, w.t, w.nt);
    for (long i = 0; i < 4 * w.nt;) {
        if (i + 1 < 4 * w.nt && !mk_tet_lface_compare_(&faces[i], &faces[i + 1])) { i += 2; continue; }
#if defined(MK_MUTATE) && MK_MUTATE == 3605
        (void)boundary_bit;
#else
        for (int k = 0; k < 3; k++) w.iface[faces[i].v[k]] |= boundary_bit;
#endif
        i++;
    }
    mk_tet_labels_commit_(mem, out, &w);
    mk_tet_end_(mem);
    return 0;
}

/* Returns the number of accepted centroids. The geometry and connectivity stay in place. */
static inline long mk_tet_claim(mk_tet_labels *mesh, int reg, int (*inside)(const void *, mk_tet_point),
                                const void *ctx, unsigned char bit)
{
    if (!inside || reg < 0 || reg > UCHAR_MAX) return MK_TET_INVALID;
    int rc = mk_tet_labels_valid_(mesh);
    if (rc) return rc;
    mk_tet_mem_ *mem = mk_tet_begin_();
    if (!mem) return MK_TET_MEMORY;
    if (setjmp(mem->jump)) { int e = mem->error; mk_tet_end_(mem); return e; }
    mk_tet_lface_ *faces = mk_tet_label_faces_(mem, mesh->t, mesh->nt);
    long count = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1024) reduction(+ : count)
#endif
    for (long t = 0; t < mesh->nt; t++) {
        const int *q = mesh->t + 4 * t;
        mk_tet_point a = mk_tet_add_(mk_tet_label_point_(mesh, q[0]), mk_tet_label_point_(mesh, q[1]));
        mk_tet_point b = mk_tet_add_(mk_tet_label_point_(mesh, q[2]), mk_tet_label_point_(mesh, q[3]));
        if (inside(ctx, mk_tet_mul_(mk_tet_add_(a, b), 0.25))) { mesh->reg[t] = (unsigned char)reg; count++; }
    }
    for (long i = 1; i < 4 * mesh->nt; i++) {
        if (mk_tet_lface_compare_(&faces[i - 1], &faces[i])) continue;
        if ((mesh->reg[faces[i - 1].tet] == reg) == (mesh->reg[faces[i].tet] == reg)) continue;
        for (int k = 0; k < 3; k++) mesh->iface[faces[i].v[k]] |= bit;
    }
    mk_tet_end_(mem);
    return count;
}

/* Project the two opposite edges onto the plane normal to the hinge and take the interior angle. */
static inline double mk_tet_min_dihedral(mk_tet_point a, mk_tet_point b, mk_tet_point c, mk_tet_point d)
{
    const mk_tet_point p[4] = {a, b, c, d};
    static const int e[6][4] = {{0,1,2,3}, {0,2,1,3}, {0,3,1,2}, {1,2,0,3}, {1,3,0,2}, {2,3,0,1}};
    double least = 180;
    for (int i = 0; i < 6; i++) {
        mk_tet_point o = p[e[i][0]], ab = mk_tet_norm_(mk_tet_sub_(p[e[i][1]], o));
        mk_tet_point u = mk_tet_sub_(p[e[i][2]], o), w = mk_tet_sub_(p[e[i][3]], o);
        u = mk_tet_sub_(u, mk_tet_mul_(ab, mk_tet_dot_(u, ab)));
        w = mk_tet_sub_(w, mk_tet_mul_(ab, mk_tet_dot_(w, ab)));
        double x = mk_tet_dot_(mk_tet_norm_(u), mk_tet_norm_(w));
        double angle = acos(x < -1 ? -1 : x > 1 ? 1 : x) * 180 / 0x1.921fb54442d18p+1;
        if (angle < least) least = angle;
    }
    return least;
}

static inline long mk_tet_label_grow_(mk_tet_mem_ *mem, long cap, long limit, long start)
{
    if (cap >= limit) mk_tet_fail_(mem, MK_TET_RANGE);
    if (!cap) return start < limit ? start : limit;
    return cap > limit / 2 ? limit : cap * 2;
}

static inline int mk_tet_label_node_(mk_tet_mem_ *mem, mk_tet_labels *mesh, mk_tet_point p, unsigned char bits)
{
    if (mesh->nv == mesh->capv) {
        mesh->capv = (int)mk_tet_label_grow_(mem, mesh->capv, INT_MAX, 64);
        mesh->x = mk_tet_resize_(mem, mesh->x, (size_t)mesh->capv, 3 * sizeof *mesh->x);
        mesh->iface = mk_tet_resize_(mem, mesh->iface, (size_t)mesh->capv, 1);
    }
    int i = mesh->nv++;
    mk_tet_label_put_(mesh, i, p);
    mesh->iface[i] = bits;
    return i;
}

typedef struct { int *t; unsigned char *reg; long n, cap; double vmin; } mk_tet_lcells_;
static inline void mk_tet_label_append_(mk_tet_mem_ *mem, mk_tet_lcells_ *cells,
                                       int a, int b, int c, int d, unsigned char reg)
{
    if (cells->n == cells->cap) {
        cells->cap = mk_tet_label_grow_(mem, cells->cap, LONG_MAX / 4, 128);
        cells->t = mk_tet_resize_(mem, cells->t, (size_t)cells->cap, 4 * sizeof *cells->t);
        cells->reg = mk_tet_resize_(mem, cells->reg, (size_t)cells->cap, 1);
    }
    int *q = cells->t + 4 * cells->n;
    q[0] = a; q[1] = b; q[2] = c; q[3] = d;
    cells->reg[cells->n++] = reg;
}
static inline void mk_tet_label_cell_(mk_tet_mem_ *mem, mk_tet_lcells_ *cells, const mk_tet_labels *mesh,
                                      int a, int b, int c, int d, unsigned char reg)
{
    double v = mk_tet_vol_(mk_tet_label_point_(mesh, a), mk_tet_label_point_(mesh, b),
                           mk_tet_label_point_(mesh, c), mk_tet_label_point_(mesh, d));
    if (!isfinite(v)) mk_tet_fail_(mem, MK_TET_RANGE);
    if (fabs(v) < cells->vmin) return;
    if (v < 0) { int tmp = c; c = d; d = tmp; }
#if defined(MK_MUTATE) && MK_MUTATE == 3609
    { int tmp = c; c = d; d = tmp; }
#endif
    mk_tet_label_append_(mem,cells,a,b,c,d,reg);
}

/* Incident cells kept in input order; every accepted vertex move sees the current neighbors. */
static inline void mk_tet_label_stars_(mk_tet_mem_ *mem, const mk_tet_labels *mesh, long **offset, long **cell)
{
    long *start = mk_tet_zero_(mem, (size_t)mesh->nv + 1, sizeof *start);
    for (long j = 0; j < 4 * mesh->nt; j++) start[(size_t)mesh->t[j] + 1]++;
    for (int i = 0; i < mesh->nv; i++) start[i + 1] += start[i];
    long *cells = mk_tet_alloc_(mem, (size_t)mesh->nt, 4 * sizeof *cells);
    long *cursor = mk_tet_alloc_(mem, (size_t)mesh->nv, sizeof *cursor);
    if (mesh->nv) memcpy(cursor, start, (size_t)mesh->nv * sizeof *cursor);
    for (long j = 0; j < 4 * mesh->nt; j++) cells[cursor[mesh->t[j]]++] = j / 4;
    mk_tet_drop_(mem, cursor);
    *offset = start; *cell = cells;
}

static inline double mk_tet_label_worst_(const mk_tet_labels *mesh, const long *start, const long *cell, int i)
{
    double worst = 180;
    for (long j = start[i]; j < start[i + 1]; j++) {
        const int *q = mesh->t + 4 * cell[j];
        mk_tet_point a = mk_tet_label_point_(mesh,q[0]), b = mk_tet_label_point_(mesh,q[1]);
        mk_tet_point c = mk_tet_label_point_(mesh,q[2]), d = mk_tet_label_point_(mesh,q[3]);
        if (!(mk_tet_vol_(a,b,c,d) > 0)) return -1;
        double angle = mk_tet_min_dihedral(a,b,c,d);
        if (angle < worst) worst = angle;
    }
    return worst;
}

static inline void mk_tet_label_side_(mk_tet_mem_ *mem, mk_tet_lcells_ *out, const mk_tet_labels *mesh,
                                      const int q[4], const int sign[4], int cut[4][4], unsigned char label)
{
    int neg[4], zero[4], pos[4], nn = 0, nz = 0, np = 0;
    for (int j = 0; j < 4; j++) {
        if (sign[j] < 0) neg[nn++] = j;
        else if (sign[j] > 0) pos[np++] = j;
        else zero[nz++] = j;
    }
    mk_tet_ref_ in[4], on[4], c[4][4];
    for (int j = 0; j < nn; j++) {
        in[j] = (mk_tet_ref_){q[neg[j]],q[neg[j]]};
        for (int p = 0; p < np; p++) {
            int id = cut[neg[j]][pos[p]];
            c[j][p] = (mk_tet_ref_){id,id};
        }
    }
    for (int j = 0; j < nz; j++) on[j] = (mk_tet_ref_){q[zero[j]],q[zero[j]]};
    int cells[3][4], n;
    if (nn == 1) {
        int k = 0;
        cells[0][k++] = in[0].out;
        for (int j = 0; j < nz; j++) cells[0][k++] = on[j].out;
        for (int j = 0; j < np; j++) cells[0][k++] = c[0][j].out;
        n = 1;
    } else if (nn == 2 && np == 1) {
        mk_tet_pyramid_(on[0], in[0], in[1], c[1][0], c[0][0], cells);
        n = 2;
    } else {
        if (nn == 2) {
            const mk_tet_ref_ prism[6] = {in[0],c[0][0],c[0][1],in[1],c[1][0],c[1][1]};
            mk_tet_prism_(prism, cells);
        } else {
            const mk_tet_ref_ prism[6] = {in[0],in[1],in[2],c[0][0],c[1][0],c[2][0]};
            mk_tet_prism_(prism, cells);
        }
        n = 3;
    }
    for (int i = 0; i < n; i++)
        mk_tet_label_cell_(mem, out, mesh, cells[i][0], cells[i][1], cells[i][2], cells[i][3], label);
}

/* Binary cuts through one material. A flagged node stays on the outside of a new cut; a crossing ending
   at a flagged node accepted by the predicate uses the midpoint. Cuts that cannot snap stay in [0.15,0.85]
   along the edge. The 8-degree test protects a proposed snap's incident cells, before subdivision.
   alpha is the snap distance as a fraction of edge length, 0 through 1. Each of the three material
   ids is a byte. The return is the resulting cell count or a negative status; stats may be NULL. */
static inline long mk_tet_cleave(mk_tet_labels *mesh, int region, int reg_in, int reg_out,
                                 int (*inside)(const void *, mk_tet_point), const void *ctx,
                                 double alpha, unsigned char bit, mk_tet_cleave_stats *stats)
{
    if (!inside || region < 0 || region > UCHAR_MAX || reg_in < 0 || reg_in > UCHAR_MAX ||
        reg_out < 0 || reg_out > UCHAR_MAX || !isfinite(alpha) || alpha > 1) return MK_TET_INVALID;
#if !defined(MK_MUTATE) || MK_MUTATE != 3611
    if (alpha < 0) return MK_TET_INVALID;
#endif
    int rc = mk_tet_labels_valid_(mesh);
    if (rc) return rc;
    mk_tet_mem_ *mem = mk_tet_begin_();
    if (!mem) return MK_TET_MEMORY;
    if (setjmp(mem->jump)) { int e = mem->error; mk_tet_end_(mem); return e; }
    mk_tet_cleave_stats s = {0};
    const int nv = mesh->nv;
    mk_tet_labels w = *mesh;
    w.x = mk_tet_alloc_(mem, (size_t)w.capv, 3 * sizeof *w.x);
    w.iface = mk_tet_alloc_(mem, (size_t)w.capv, 1);
    if (nv) {
        memcpy(w.x, mesh->x, (size_t)nv * 3 * sizeof *w.x);
        memcpy(w.iface, mesh->iface, (size_t)nv);
    }
    unsigned char *active = mk_tet_zero_(mem, (size_t)nv, 1);
    for (long t = 0; t < w.nt; t++)
        if (w.reg[t] == region) for (int k = 0; k < 4; k++) active[w.t[4 * t + k]] = 1;
    signed char *sign = mk_tet_zero_(mem, (size_t)nv, 1);
    unsigned char *truein = mk_tet_zero_(mem, (size_t)nv, 1);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1024)
#endif
    for (int i = 0; i < nv; i++) {
        if (!active[i]) continue;
        truein[i] = inside(ctx, mk_tet_label_point_(&w, i)) != 0;
        sign[i] = (w.iface[i] || !truein[i]) ? 1 : -1;
    }
    mk_tet_edge_map_ map;
    mk_tet_edges_init_(mem, &map, 64);
    int (*edge)[2] = NULL;
    long ne = 0, cap = 0;
    static const int pair[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
    for (long t = 0; t < w.nt; t++) {
        if (w.reg[t] != region) continue;
        const int *q = w.t + 4 * t;
        for (int e = 0; e < 6; e++) {
            int a = q[pair[e][0]], b = q[pair[e][1]];
            if (sign[a] * sign[b] >= 0) continue;
            int *slot = mk_tet_edge_(mem, &map, a, b, 1);
            if (*slot != -1) continue;
            if (ne == cap) {
                cap = mk_tet_label_grow_(mem, cap, INT_MAX, 64);
                edge = mk_tet_resize_(mem, edge, (size_t)cap, sizeof *edge);
            }
            *slot = (int)ne;
            edge[ne][0] = sign[a] < 0 ? a : b;
            edge[ne][1] = sign[a] < 0 ? b : a;
            ne++;
        }
    }
    double *fraction = mk_tet_alloc_(mem, (size_t)ne, sizeof *fraction);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 256)
#endif
    for (long e = 0; e < ne; e++) {
        int a = edge[e][0], b = edge[e][1];
        if (truein[b]) { fraction[e] = 0.5; continue; }
        mk_tet_point pa = mk_tet_label_point_(&w, a), pb = mk_tet_label_point_(&w, b);
        double lo = 0, hi = 1;
        for (int it = 0; it < 14; it++) {
            double mid = 0.5 * (lo + hi);
            if (inside(ctx, mk_tet_lerp_(pa, pb, mid))) lo = mid; else hi = mid;
        }
        fraction[e] = 0.5 * (lo + hi);
    }
#if !defined(MK_MUTATE) || MK_MUTATE != 3610
    s.crossing_edges = ne;
#endif
    long *start, *incident;
    mk_tet_label_stars_(mem, &w, &start, &incident);
    double *best = mk_tet_alloc_(mem, (size_t)nv, sizeof *best);
    mk_tet_point *target = mk_tet_alloc_(mem, (size_t)nv, sizeof *target);
    for (int i = 0; i < nv; i++) best[i] = 1e9;
    for (long e = 0; e < ne; e++) {
        int a = edge[e][0], b = edge[e][1];
        mk_tet_point pa = mk_tet_label_point_(&w, a), pb = mk_tet_label_point_(&w, b);
        mk_tet_point cp = mk_tet_lerp_(pa, pb, fraction[e]);
        double length = mk_tet_len_(mk_tet_sub_(pb, pa));
        double da = fraction[e] * length, db = (1 - fraction[e]) * length;
        if (!w.iface[a] && fraction[e] < alpha && da < best[a]) { best[a] = da; target[a] = cp; }
        if (!w.iface[b] && 1 - fraction[e] < alpha && db < best[b]) { best[b] = db; target[b] = cp; }
    }
    for (int i = 0; i < nv; i++) {
        if (best[i] > 1e8) continue;
        mk_tet_point old = mk_tet_label_point_(&w, i);
        mk_tet_label_put_(&w, i, target[i]);
        if (mk_tet_label_worst_(&w, start, incident, i) < 8) {
            mk_tet_label_put_(&w, i, old);
            s.snap_rejected++;
        } else {
            sign[i] = 0;
            w.iface[i] |= bit;
            s.snapped++;
        }
    }
    for (long e = 0; e < ne; e++) {
        int a = edge[e][0], b = edge[e][1];
        int *slot = mk_tet_edge_(mem, &map, a, b, 0);
        if (sign[a] * sign[b] >= 0) { *slot = -1; continue; }
        double f = fraction[e] < 0.15 ? 0.15 : fraction[e] > 0.85 ? 0.85 : fraction[e];
        if (f != fraction[e]) s.cut_clamped++;
        mk_tet_point p = mk_tet_lerp_(mk_tet_label_point_(&w,a), mk_tet_label_point_(&w,b), f);
#if defined(MK_MUTATE) && MK_MUTATE == 3608
        *slot = mk_tet_label_node_(mem, &w, p, 0);
#else
        *slot = mk_tet_label_node_(mem, &w, p, bit);
#endif
        s.cut_nodes++;
    }
    mk_tet_lcells_ cells = {0};
    { /* the smallest kept cell 1e-16 for a mesh whose largest extent is 1 to 2 */
        double lo[3] = {(double)INFINITY,(double)INFINITY,(double)INFINITY}, hi[3] = {-(double)INFINITY,-(double)INFINITY,-(double)INFINITY}, ext = 0;
        for (int i = 0; i < nv; i++) for (int k = 0; k < 3; k++) {
            lo[k] = fmin(lo[k],w.x[3*i+k]); hi[k] = fmax(hi[k],w.x[3*i+k]);
        }
        for (int k = 0; k < 3; k++) if (nv) ext = fmax(ext,hi[k]-lo[k]);
        double scale = mk_tet_scale_(ext);
        cells.vmin = 1e-16*scale*scale*scale;
    }
    for (long t = 0; t < w.nt; t++) {
        const int *q = w.t + 4 * t;
        unsigned char label = w.reg[t];
        if (label == region) {
            int side[4], nn = 0, np = 0;
            for (int i = 0; i < 4; i++) {
                side[i] = sign[q[i]];
                nn += side[i] < 0; np += side[i] > 0;
            }
            if (!np && !nn) {
                mk_tet_point a = mk_tet_add_(mk_tet_label_point_(&w,q[0]), mk_tet_label_point_(&w,q[1]));
                mk_tet_point b = mk_tet_add_(mk_tet_label_point_(&w,q[2]), mk_tet_label_point_(&w,q[3]));
                label = (unsigned char)(inside(ctx, mk_tet_mul_(mk_tet_add_(a,b),0.25)) ? reg_in : reg_out);
            } else if (!np || !nn) {
                label = (unsigned char)(nn ? reg_in : reg_out);
            } else {
                int cut[4][4] = {{0}};
                for (int i = 0; i < 4; i++) for (int j = i + 1; j < 4; j++) {
                    if (side[i] * side[j] < 0)
                        cut[i][j] = cut[j][i] = *mk_tet_edge_(mem, &map, q[i], q[j], 0);
                }
                mk_tet_label_side_(mem, &cells, &w, q, side, cut, (unsigned char)reg_in);
#if defined(MK_MUTATE) && MK_MUTATE == 3607
                for (int i = 0; i < 4; i++) for (int j = i + 1; j < 4; j++)
                    if (side[i] * side[j] < 0) {
                        int id = cut[i][j];
                        cut[i][j] = cut[j][i] = mk_tet_label_node_(mem, &w, mk_tet_label_point_(&w,id), bit);
                    }
#endif
                for (int i = 0; i < 4; i++) side[i] = -side[i];
#if defined(MK_MUTATE) && MK_MUTATE == 3606
                mk_tet_label_side_(mem, &cells, &w, q, side, cut, (unsigned char)reg_in);
#else
                mk_tet_label_side_(mem, &cells, &w, q, side, cut, (unsigned char)reg_out);
#endif
                s.split_tets++;
                continue;
            }
        }
        mk_tet_label_cell_(mem,&cells,&w,q[0],q[1],q[2],q[3],label);
    }
    w.t = cells.t; w.reg = cells.reg; w.nt = cells.n;
    mk_tet_labels_commit_(mem, mesh, &w);
    if (stats) *stats = s;
    mk_tet_end_(mem);
    return mesh->nt;
}

/* Optional vertex repair works on a private copy and publishes the coordinates once. Connectivity and vertex
   pointers held by the caller stay valid. Thresholds below are expressed in degrees. */
static inline mk_tet_labels mk_tet_label_copy_points_(mk_tet_mem_ *mem, const mk_tet_labels *mesh)
{
    mk_tet_labels w = *mesh;
    w.x = mk_tet_alloc_(mem, (size_t)w.nv, 3 * sizeof *w.x);
    if (w.nv) memcpy(w.x, mesh->x, 3 * (size_t)w.nv * sizeof *w.x);
    return w;
}

static inline void mk_tet_label_take_points_(mk_tet_labels *dst, const mk_tet_labels *src)
{
    if (src->nv) memcpy(dst->x, src->x, 3 * (size_t)src->nv * sizeof *src->x);
}

static inline void mk_tet_label_moved_(mk_tet_mem_ *mem, int *count)
{
    if (*count == INT_MAX) mk_tet_fail_(mem, MK_TET_RANGE);
    (*count)++;
}

/* Move free nodes toward their neighbor centroid when every incident cell stays positive and its
   worst angle improves by over 0.01 degree. Return the number of accepted moves. */
static inline int mk_tet_smooth(mk_tet_labels *mesh, int iters)
{
    if (iters < 0) return MK_TET_INVALID;
    int rc = mk_tet_labels_valid_(mesh);
    if (rc) return rc;
    if (!iters || !mesh->nt) return 0;
    mk_tet_mem_ *mem = mk_tet_begin_();
    if (!mem) return MK_TET_MEMORY;
    if (setjmp(mem->jump)) { int e = mem->error; mk_tet_end_(mem); return e; }
    mk_tet_labels w = mk_tet_label_copy_points_(mem,mesh);
    long *start, *incident;
    mk_tet_label_stars_(mem,&w,&start,&incident);
    int moved = 0;
    for (int it = 0; it < iters; it++) {
        int before = moved;
        for (int i = 0; i < w.nv; i++) {
            if (w.iface[i] || start[i] == start[i + 1]) continue;
            mk_tet_point center = mk_tet_point_(0,0,0);
            long n = 0;
            double worst0 = 180;
            for (long j = start[i]; j < start[i + 1]; j++) {
                const int *q = w.t + 4 * incident[j];
                for (int k = 0; k < 4; k++) if (q[k] != i) {
                    center = mk_tet_add_(center, mk_tet_label_point_(&w,q[k]));
                    n++;
                }
                double d = mk_tet_min_dihedral(mk_tet_label_point_(&w,q[0]), mk_tet_label_point_(&w,q[1]),
                                               mk_tet_label_point_(&w,q[2]), mk_tet_label_point_(&w,q[3]));
                if (d < worst0) worst0 = d;
            }
            if (worst0 > 30 || !n) continue;
            center = mk_tet_mul_(center, 1.0 / n);
            mk_tet_point old = mk_tet_label_point_(&w,i);
            int accepted = 0;
            for (double f = 1; f > 0.12; f *= 0.5) {
                mk_tet_label_put_(&w,i,mk_tet_lerp_(old,center,f));
                if (mk_tet_label_worst_(&w,start,incident,i) > worst0 + 0.01) {
                    mk_tet_label_moved_(mem,&moved); accepted = 1; break;
                }
            }
            if (!accepted) mk_tet_label_put_(&w,i,old);
        }
        if (moved == before) break;
    }
    mk_tet_label_take_points_(mesh,&w);
    mk_tet_end_(mem);
    return moved;
}

/* Draw the interface normal from the centroids on its two sides. With just one side available,
   use its centroid and the old point. */
static inline mk_tet_point mk_tet_label_direction_(mk_tet_point p, mk_tet_point in, long ni,
                                                   mk_tet_point out, long no)
{
    if (ni && no) return mk_tet_sub_(mk_tet_mul_(out,1.0 / no), mk_tet_mul_(in,1.0 / ni));
    if (ni) return mk_tet_sub_(p,mk_tet_mul_(in,1.0 / ni));
    if (no) return mk_tet_sub_(mk_tet_mul_(out,1.0 / no),p);
    return mk_tet_point_(0,0,0);
}

static inline mk_tet_point mk_tet_label_project_(int (*oracle)(int, mk_tet_point), unsigned char bit,
                                                mk_tet_point a, mk_tet_point b, int iterations)
{
    for (int s = 0; s < iterations; s++) {
        mk_tet_point mid = mk_tet_mul_(mk_tet_add_(a,b),0.5);
        if (oracle(bit,mid)) a = mid; else b = mid;
    }
    return mk_tet_mul_(mk_tet_add_(a,b),0.5);
}

/* 1e-9 of the mesh's largest extent rounded down to a power of two: a direction shorter than this is no direction. */
static inline double mk_tet_label_tiny_(const mk_tet_labels *mesh)
{
    double ext = 0;
    for (int k = 0; k < 3; k++) {
        double lo = (double)INFINITY, hi = -(double)INFINITY;
        for (int i = 0; i < mesh->nv; i++) { lo = fmin(lo,mesh->x[3*i+k]); hi = fmax(hi,mesh->x[3*i+k]); }
        if (mesh->nv) ext = fmax(ext,hi-lo);
    }
    return 1e-9*mk_tet_scale_(ext);
}

/* Generate three projected moves per single-interface vertex from one snapshot, then accept in
   vertex order. The caller's oracle takes the interface bit and may be evaluated on multiple threads. */
static inline int mk_tet_smooth_iface(mk_tet_labels *mesh, int iters, int (*oracle)(int, mk_tet_point),
                                      double worst_below)
{
    if (iters < 0 || !oracle || !isfinite(worst_below)) return MK_TET_INVALID;
    int rc = mk_tet_labels_valid_(mesh);
    if (rc) return rc;
    if (!iters || !mesh->nt) return 0;
    mk_tet_mem_ *mem = mk_tet_begin_();
    if (!mem) return MK_TET_MEMORY;
    if (setjmp(mem->jump)) { int e = mem->error; mk_tet_end_(mem); return e; }
    const double tiny = mk_tet_label_tiny_(mesh);
    mk_tet_labels w = mk_tet_label_copy_points_(mem,mesh);
    long *start, *incident;
    mk_tet_label_stars_(mem,&w,&start,&incident);
    int *list = mk_tet_alloc_(mem,(size_t)w.nv,sizeof *list);
    enum { weights = 3 };
    mk_tet_point (*cand)[weights] = mk_tet_alloc_(mem,(size_t)w.nv,sizeof *cand);
    unsigned char (*ok)[weights] = mk_tet_alloc_(mem,(size_t)w.nv,sizeof *ok);
    int moved = 0;
    for (int it = 0; it < iters; it++) {
        int before = moved, nl = 0;
        for (int i = 0; i < w.nv; i++) {
            unsigned char bit = w.iface[i];
            if (!bit || (bit & (bit - 1))) continue;
            if (mk_tet_label_worst_(&w,start,incident,i) <= worst_below) list[nl++] = i;
        }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64)
#endif
        for (int l = 0; l < nl; l++) {
            int i = list[l];
            unsigned char bit = w.iface[i];
            memset(ok[l],0,sizeof ok[l]);
            mk_tet_point cs = {0}, ci = {0}, co = {0};
            long ns = 0, ni = 0, no = 0;
            for (long j = start[i]; j < start[i + 1]; j++) {
                const int *q = w.t + 4 * incident[j];
                for (int k = 0; k < 4; k++) {
                    int v = q[k];
                    if (v == i) continue;
                    mk_tet_point pj = mk_tet_label_point_(&w,v);
                    if (w.iface[v] & bit) { cs = mk_tet_add_(cs,pj); ns++; }
                    else if (!w.iface[v]) {
                        if (oracle(bit,pj)) { ci = mk_tet_add_(ci,pj); ni++; }
                        else { co = mk_tet_add_(co,pj); no++; }
                    }
                }
            }
            mk_tet_point old = mk_tet_label_point_(&w,i);
            mk_tet_point dir = mk_tet_label_direction_(old,ci,ni,co,no);
            if (!ns || mk_tet_len_(dir) < tiny) continue;
            cs = mk_tet_mul_(cs,1.0 / ns);
            double f = 0.8;
            for (int k = 0; k < weights; k++, f *= 0.5) {
                mk_tet_point p = mk_tet_lerp_(old,cs,f);
                mk_tet_point a = mk_tet_mad_(p,dir,-0.5), b = mk_tet_mad_(p,dir,0.5);
                if (!oracle(bit,a) || oracle(bit,b)) continue;
                cand[l][k] = mk_tet_label_project_(oracle,bit,a,b,16);
                ok[l][k] = 1;
            }
        }
        for (int l = 0; l < nl; l++) {
            int i = list[l], accepted = 0;
            double worst0 = mk_tet_label_worst_(&w,start,incident,i);
            mk_tet_point old = mk_tet_label_point_(&w,i);
            for (int k = 0; k < weights; k++) if (ok[l][k]) {
                mk_tet_label_put_(&w,i,cand[l][k]);
                if (mk_tet_label_worst_(&w,start,incident,i) > worst0 + 0.01) {
                    mk_tet_label_moved_(mem,&moved); accepted = 1; break;
                }
            }
            if (!accepted) mk_tet_label_put_(&w,i,old);
        }
        if (before == moved) break;
    }
    mk_tet_label_take_points_(mesh,&w);
    mk_tet_end_(mem);
    return moved;
}

static inline mk_tet_point mk_tet_label_off_normal_(const mk_tet_labels *mesh, const long *start,
        const long *incident, int i, unsigned char bit, int (*oracle)(int, mk_tet_point))
{
    mk_tet_point ci = {0}, co = {0};
    long ni = 0, no = 0;
    for (long j = start[i]; j < start[i + 1]; j++) {
        const int *q = mesh->t + 4 * incident[j];
        for (int k = 0; k < 4; k++) {
            int v = q[k];
            if (v == i || (mesh->iface[v] & bit)) continue;
            mk_tet_point p = mk_tet_label_point_(mesh,v);
            if (!oracle || oracle(bit,p)) { ci = mk_tet_add_(ci,p); ni++; }
            else { co = mk_tet_add_(co,p); no++; }
        }
    }
    return mk_tet_label_direction_(mk_tet_label_point_(mesh,i),ci,ni,co,no);
}

/* Move a vertex away from the opposite face of a cell below threshold. Free nodes move directly;
   singly flagged nodes move along their interface. An optional oracle reprojects those nodes. */
static inline int mk_tet_unsliver(mk_tet_labels *mesh, double threshold, int rounds,
                                  int (*oracle)(int, mk_tet_point))
{
    if (rounds < 0 || !isfinite(threshold)) return MK_TET_INVALID;
    int rc = mk_tet_labels_valid_(mesh);
    if (rc) return rc;
    if (!rounds || !mesh->nt) return 0;
    mk_tet_mem_ *mem = mk_tet_begin_();
    if (!mem) return MK_TET_MEMORY;
    if (setjmp(mem->jump)) { int e = mem->error; mk_tet_end_(mem); return e; }
    const double tiny = mk_tet_label_tiny_(mesh);
    mk_tet_labels w = mk_tet_label_copy_points_(mem,mesh);
    long *start, *incident;
    mk_tet_label_stars_(mem,&w,&start,&incident);
    int moved = 0;
    for (int r = 0; r < rounds; r++) {
        int before = moved;
        for (long t = 0; t < w.nt; t++) {
            const int *q = w.t + 4 * t;
            mk_tet_point p[4];
            for (int k = 0; k < 4; k++) p[k] = mk_tet_label_point_(&w,q[k]);
            if (mk_tet_min_dihedral(p[0],p[1],p[2],p[3]) >= threshold) continue;
            double edge = 0;
            for (int a = 0; a < 4; a++) for (int b = a + 1; b < 4; b++)
                edge = fmax(edge,mk_tet_len_(mk_tet_sub_(p[a],p[b])));
            int accepted = 0;
            for (int k = 0; k < 4 && !accepted; k++) {
                int i = q[k];
                unsigned char bit = w.iface[i];
                if (bit & (bit - 1)) continue;
                mk_tet_point f0 = p[(k + 1) & 3], f1 = p[(k + 2) & 3], f2 = p[(k + 3) & 3];
                mk_tet_point normal = mk_tet_cross_(mk_tet_sub_(f1,f0),mk_tet_sub_(f2,f0)), dir = {0};
                double len = mk_tet_len_(normal);
                if (len < 1e-30) continue;
                normal = mk_tet_mul_(normal,1 / len);
                if (mk_tet_dot_(normal,mk_tet_sub_(p[k],f0)) < 0) normal = mk_tet_mul_(normal,-1);
                if (bit) {
                    dir = mk_tet_label_off_normal_(&w,start,incident,i,bit,oracle);
                    if (!(mk_tet_len_(dir) > tiny)) continue;
                    dir = mk_tet_mul_(dir,1 / mk_tet_len_(dir));
                    normal = mk_tet_mad_(normal,dir,-mk_tet_dot_(normal,dir));
                    if (mk_tet_len_(normal) < 0.2) continue;
                    normal = mk_tet_mul_(normal,1 / mk_tet_len_(normal));
                }
                double worst = mk_tet_label_worst_(&w,start,incident,i);
                for (int sign = 1; sign >= -1 && !accepted; sign -= 2) {
                    if (!bit && sign < 0) break;
                    for (double s = 0.5; s > 0.01 && !accepted; s *= 0.5) {
                        mk_tet_point np = mk_tet_mad_(p[k],normal,sign * s * edge);
                        if (bit && oracle) {
                            mk_tet_point lo = mk_tet_mad_(np,dir,-0.25 * edge), hi = mk_tet_mad_(np,dir,0.25 * edge);
                            if (!oracle(bit,lo) || oracle(bit,hi)) continue;
                            np = mk_tet_label_project_(oracle,bit,lo,hi,20);
                        }
                        mk_tet_label_put_(&w,i,np);
                        if (mk_tet_label_worst_(&w,start,incident,i) > worst + 0.01) accepted = 1;
                    }
                }
                if (!accepted) mk_tet_label_put_(&w,i,p[k]);
            }
            if (accepted) mk_tet_label_moved_(mem,&moved);
        }
        if (before == moved) break;
    }
    mk_tet_label_take_points_(mesh,&w);
    mk_tet_end_(mem);
    return moved;
}

static inline double mk_tet_label_field_(mk_tet_mem_ *mem, double (*field)(mk_tet_point), mk_tet_point p)
{
    double v = field(p);
    if (!isfinite(v)) mk_tet_fail_(mem,MK_TET_FIELD);
    return v;
}

/* Reproject flagged nodes along the central difference gradient of a signed distance in meters. Return the
   count farther than 1e-6 m from zero; stats receives full, partial and blocked moves. The first bracket is
   0.003 m each way, followed by reach if larger. A nonfinite field reading refuses the operation. */
static inline long mk_tet_reproject(mk_tet_labels *mesh, unsigned char bit, double (*field)(mk_tet_point),
                                    long stats[3], double reach)
{
    if (!field || !isfinite(reach) || reach < 0) return MK_TET_INVALID;
    int rc = mk_tet_labels_valid_(mesh);
    if (rc) return rc;
    mk_tet_mem_ *mem = mk_tet_begin_();
    if (!mem) return MK_TET_MEMORY;
    if (setjmp(mem->jump)) { int e = mem->error; mk_tet_end_(mem); return e; }
    mk_tet_labels w = mk_tet_label_copy_points_(mem,mesh);
    long *start, *incident, count[3] = {0};
    mk_tet_label_stars_(mem,&w,&start,&incident);
    for (int i = 0; i < w.nv; i++) {
        if (!(w.iface[i] & bit) || start[i] == start[i + 1]) continue;
        mk_tet_point p = mk_tet_label_point_(&w,i);
        if (fabs(mk_tet_label_field_(mem,field,p)) < 1e-6) continue;
        const mk_tet_point axis[3] = {{1e-4,0,0},{0,1e-4,0},{0,0,1e-4}};
        double grad[3];
        for (int k = 0; k < 3; k++)
            grad[k] = mk_tet_label_field_(mem,field,mk_tet_add_(p,axis[k])) -
                      mk_tet_label_field_(mem,field,mk_tet_sub_(p,axis[k]));
        mk_tet_point g = mk_tet_point_(grad[0],grad[1],grad[2]);
        if (mk_tet_len_(g) < 1e-12) { count[2]++; continue; }
        g = mk_tet_mul_(g,1 / mk_tet_len_(g));
        mk_tet_point a = mk_tet_mad_(p,g,-0.003), b = mk_tet_mad_(p,g,0.003);
        if (mk_tet_label_field_(mem,field,a) >= 0 || mk_tet_label_field_(mem,field,b) < 0) {
            if (reach > 0.003) { a = mk_tet_mad_(p,g,-reach); b = mk_tet_mad_(p,g,reach); }
            if (mk_tet_label_field_(mem,field,a) >= 0 || mk_tet_label_field_(mem,field,b) < 0) {
                count[2]++; continue;
            }
        }
        for (int it = 0; it < 40; it++) {
            mk_tet_point mid = mk_tet_mul_(mk_tet_add_(a,b),0.5);
            if (mk_tet_label_field_(mem,field,mid) < 0) a = mid; else b = mid;
        }
        mk_tet_point target = mk_tet_mul_(mk_tet_add_(a,b),0.5);
        int accepted = 0;
        for (int f = 4; f >= 1 && !accepted; f--) {
            mk_tet_label_put_(&w,i,mk_tet_lerp_(p,target,f / 4.0));
            if (mk_tet_label_worst_(&w,start,incident,i) > 0) accepted = f;
        }
        if (!accepted) { mk_tet_label_put_(&w,i,p); count[2]++; }
        else count[accepted == 4 ? 0 : 1]++;
    }
    mk_tet_label_take_points_(mesh,&w);
    if (stats) memcpy(stats,count,sizeof count);
    mk_tet_end_(mem);
    return count[0] + count[1] + count[2];
}

/* Remove cells below the threshold with at least two exterior faces and bit 1 on all four
   vertices. Compact unused vertices in input order. The external shape and volume can change. */
static inline long mk_tet_peel(mk_tet_labels *mesh, double threshold, int rounds)
{
    if (rounds < 0 || !isfinite(threshold)) return MK_TET_INVALID;
    int rc = mk_tet_labels_valid_(mesh);
    if (rc) return rc;
    if (!rounds || !mesh->nt) return 0;
    mk_tet_mem_ *mem = mk_tet_begin_();
    if (!mem) return MK_TET_MEMORY;
    if (setjmp(mem->jump)) { int e = mem->error; mk_tet_end_(mem); return e; }
    mk_tet_labels w = *mesh;
    w.t = mk_tet_alloc_(mem,(size_t)w.nt,4 * sizeof *w.t);
    w.reg = mk_tet_alloc_(mem,(size_t)w.nt,1);
    memcpy(w.t,mesh->t,(size_t)w.nt * 4 * sizeof *w.t);
    memcpy(w.reg,mesh->reg,(size_t)w.nt);
    for (int r = 0; r < rounds && w.nt; r++) {
        mk_tet_lface_ *faces = mk_tet_label_faces_(mem,w.t,w.nt);
        unsigned char *boundary = mk_tet_zero_(mem,(size_t)w.nt,1);
        for (long i = 0; i < 4 * w.nt;) {
            if (i + 1 < 4 * w.nt && !mk_tet_lface_compare_(&faces[i],&faces[i + 1])) { i += 2; continue; }
            boundary[faces[i++].tet]++;
        }
        mk_tet_drop_(mem,faces);
        unsigned char *drop = mk_tet_zero_(mem,(size_t)w.nt,1);
        long count = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4096) reduction(+ : count)
#endif
        for (long t = 0; t < w.nt; t++) {
            if (boundary[t] < 2) continue;
            const int *q = w.t + 4 * t;
            if (!(w.iface[q[0]] & w.iface[q[1]] & w.iface[q[2]] & w.iface[q[3]] & 1)) continue;
            if (mk_tet_min_dihedral(mk_tet_label_point_(&w,q[0]),mk_tet_label_point_(&w,q[1]),
                                    mk_tet_label_point_(&w,q[2]),mk_tet_label_point_(&w,q[3])) < threshold) {
                drop[t] = 1; count++;
            }
        }
        mk_tet_drop_(mem,boundary);
        if (!count) { mk_tet_drop_(mem,drop); break; }
        long n = 0;
        for (long t = 0; t < w.nt; t++) if (!drop[t]) {
            memmove(w.t + 4 * n,w.t + 4 * t,4 * sizeof *w.t);
            w.reg[n++] = w.reg[t];
        }
        w.nt = n;
        mk_tet_drop_(mem,drop);
    }
    long removed = mesh->nt - w.nt;
    if (removed) {
        int *id = mk_tet_alloc_(mem,(size_t)w.nv,sizeof *id);
        for (int i = 0; i < w.nv; i++) id[i] = -1;
        for (long j = 0; j < 4 * w.nt; j++) id[w.t[j]] = 1;
        int n = 0;
        for (int i = 0; i < w.nv; i++) if (id[i] >= 0) {
            id[i] = n;
            memmove(mesh->x + 3 * (size_t)n,mesh->x + 3 * (size_t)i,3 * sizeof *mesh->x);
            mesh->iface[n++] = mesh->iface[i];
        }
        for (long j = 0; j < 4 * w.nt; j++) mesh->t[j] = id[w.t[j]];
        if (w.nt) memcpy(mesh->reg,w.reg,(size_t)w.nt);
        mesh->nt = w.nt; mesh->nv = n;
    }
    mk_tet_end_(mem);
    return removed;
}


#include "mk_linalg.h"

/* Simultaneous continuous material scores on a BCC lattice. The largest score wins at each sample,
   ties to the lowest id. Use ids 0 through nlabel-1; outside=-1 retains all materials. The mesh covers
   the box from lo to lo+ceil((hi-lo)/h)*h, less the omitted material. Bit 1 marks its exterior and
   bit 2 a shared material interface. Features without a winning lattice sample can disappear.
   Each background cell uses the 24 vertex/edge/face/cell chains of Bronson et al. (2012), section 3.5.
   Virtual points are retained. Affine score-equality points are blended toward the simplex centroid
   only as needed to keep barycentric weights >=1/8 (MADE UP approximation parameter): at most 3h/8 of displacement
   from a feasible affine solution in a full tetrahedron, h/4 on a face and h/8 on an edge. Without an interior solution
   the centroid is used. Simultaneous three- and four-material junctions share mesh indices.
   The outer surface and the interfaces approach the field's in position and enclosed volume, not in area: on a unit
   sphere the area was 10.6 to 10.7 % high at spacings 0.2 to 0.025 (the weight floor tilts the faces). For surface
   integrals use stuffing and mk_tet_cleave instead.
   In exact arithmetic the determinant of each child is its parent's times its three nested height
   fractions, each >=1/8. A full parent has determinant h^3/2; at a box face, a center-to-face-center
   half parent has h^3/4. Every edge is at most h. Thus for each hinge e, with face normals n and m,
   sin(angle)=det*|e|/(|n||m|) >= det/h^3 >= 1/2048. Returned nonempty doubles also pass the measured
   angle interval [asin(1/2048), pi-asin(1/2048)] and positive-volume check. Single threaded. */
typedef double (*mk_tet_score)(const void *, int, mk_tet_point);

typedef struct {
    int nlabel, outside, first_boundary[3];
    mk_v3 *points;
    double *scores;
    unsigned char *winner, *boundary;
    int *vertex;
    mk_tet_edge_map_ edges, faces;
    mk_tet_labels result;
    mk_tet_lcells_ cells;
} mk_tet_material_work_;

static inline void mk_tet_mat_sample_(mk_tet_mem_ *mem, mk_tet_material_work_ *w, int id,
        mk_v3 p, unsigned char boundary, mk_tet_score score, const void *ctx)
{
    if (!mk_tet_finite_(p)) mk_tet_fail_(mem,MK_TET_RANGE);
    w->points[id] = p;
    w->boundary[id] = boundary;
    double *v = w->scores + (size_t)id * (size_t)w->nlabel;
    int best = 0;
    for (int j = 0; j < w->nlabel; j++) {
        v[j] = score(ctx,j,p);
#if defined(MK_MUTATE) && MK_MUTATE == 3619
        if (!isfinite(v[j])) v[j] = 0;
#else
        if (!isfinite(v[j])) mk_tet_fail_(mem,MK_TET_FIELD);
#endif
        if (v[j] > v[best]) best = j;
    }
    w->winner[id] = (unsigned char)best;
    w->vertex[id] = -1;
}

static inline unsigned char mk_tet_mat_flags_(const mk_tet_material_work_ *w, const int *id, int n)
{
    unsigned char sides = w->boundary[id[0]];
    int first = -1, internal = 0, omitted = 0;
    for (int j = 0; j < n; j++) {
        int m = w->winner[id[j]];
        sides &= w->boundary[id[j]];
        if (m == w->outside) omitted = 1;
        else if (first < 0) first = m;
        else if (m != first) internal = 1;
    }
    return (unsigned char)((sides || omitted ? 1 : 0) | (internal ? 2 : 0));
}

/* Within a simplex, give corners with the same winning id equal barycentric weights. Solve for the
   total weight of each such group by equating its score to the others and imposing sum=1. */
static inline mk_v3 mk_tet_mat_point_(const mk_tet_material_work_ *w, const int *id, int n)
{
    int labels[4], group[4], count[4] = {0}, g = 0;
    double weight[4], max_score = 0;
    for (int j = 0; j < n; j++) {
        weight[j] = 1.0 / n;
        int a = 0;
        while (a < g && labels[a] != w->winner[id[j]]) a++;
        if (a == g) labels[g++] = w->winner[id[j]];
        group[j] = a; count[a]++;
    }
    if (g > 1) {
        double A[16] = {0}, rhs[4] = {1,0,0,0};
        int piv[4];
        for (int j = 0; j < n; j++) for (int a = 0; a < g; a++)
            max_score = fmax(max_score,fabs(w->scores[(size_t)id[j] * (size_t)w->nlabel + (size_t)labels[a]]));
        int exp = 0;
        if (max_score > 0) (void)frexp(max_score,&exp);
        for (int a = 0; a < g; a++) A[a] = 1;
        for (int a = 1; a < g; a++) {
            double scale = 0;
            for (int j = 0; j < n; j++) {
                const double *s = w->scores + (size_t)id[j] * (size_t)w->nlabel;
                A[g*a + group[j]] += (scalbn(s[labels[a]],-exp)-scalbn(s[labels[0]],-exp)) / count[group[j]];
            }
            for (int b = 0; b < g; b++) scale = fmax(scale,fabs(A[g*a+b]));
            if (scale) for (int b = 0; b < g; b++) A[g*a+b] /= scale;
        }
        int solved = !mk_lu(A,g,piv) && !mk_lu_solve(A,g,piv,rhs);
        double total = 0;
        for (int a = 0; a < g; a++) { solved &= rhs[a] >= 0; total += rhs[a]; }
        if (solved && total > 0 && isfinite(total)) {
            double least = 1;
            for (int j = 0; j < n; j++) {
                weight[j] = (rhs[group[j]] / total) / count[group[j]];
                least = fmin(least,weight[j]);
            }
            if (least < 0.125) {
                const double blend = (0.125 - least) / (1.0/n - least);
                for (int j = 0; j < n; j++) weight[j] += blend * (1.0/n - weight[j]);
            }
        }
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3618
    for (int j = 0; j < n; j++) weight[j] = 1.0/n;
#endif
    mk_v3 base = w->points[id[0]], offset = {0};
    for (int j = 1; j < n; j++) offset = mk_v3_mad(offset,mk_v3_sub(w->points[id[j]],base),weight[j]);
    return mk_v3_add(base,offset);
}

static inline int mk_tet_mat_node_(mk_tet_mem_ *mem, mk_tet_material_work_ *w, int *id, int n)
{
    for (int j = 1; j < n; j++)
        for (int k = j; k > 0 && id[k] < id[k-1]; k--) { int x = id[k]; id[k] = id[k-1]; id[k-1] = x; }
    int *known = NULL;
    if (n == 1) known = &w->vertex[id[0]];
    else if (n == 2) known = mk_tet_edge_(mem,&w->edges,id[0],id[1],1);
    else if (n == 3) {
        /* The packed pair is >=2^31, distinct from the third vertex even in an unordered pair map. */
        long pair = ((long)id[0] + 1) * (INT64_C(1)<<31) + id[1];
        known = mk_tet_edge_(mem,&w->faces,pair,id[2],1);
#if defined(MK_MUTATE) && MK_MUTATE == 3617
        known = NULL;
#endif
    }
    if (known && *known >= 0) return *known;
    mk_v3 p = n == 1 ? w->points[id[0]] : mk_tet_mat_point_(w,id,n);
    if (!mk_tet_finite_(p)) mk_tet_fail_(mem,MK_TET_RANGE);
    int out = mk_tet_label_node_(mem,&w->result,p,mk_tet_mat_flags_(w,id,n));
    if (known) *known = out;
    return out;
}

static inline void mk_tet_mat_parent_(mk_tet_mem_ *mem, mk_tet_material_work_ *w, const int q[4])
{
    int keep = 0;
    for (int i = 0; i < 4; i++) keep += w->winner[q[i]] != w->outside;
    if (!keep) return;
    int tet[4] = {q[0],q[1],q[2],q[3]};
    int center = mk_tet_mat_node_(mem,w,tet,4);
    /* The three rows abc of every face make abcd even with the missing corner d. */
    static const int face[4][3] = {{1,3,2},{0,2,3},{0,3,1},{0,1,2}};
    for (int f = 0; f < 4; f++) {
        int a[3] = {q[face[f][0]],q[face[f][1]],q[face[f][2]]};
        if (w->winner[a[0]] == w->outside && w->winner[a[1]] == w->outside && w->winner[a[2]] == w->outside) continue;
        int triangle[3] = {a[0],a[1],a[2]}, fp = mk_tet_mat_node_(mem,w,triangle,3);
        for (int j = 0; j < 3; j++) {
            int b[2] = {a[j],a[(j+1)%3]};
            if (w->winner[b[0]] == w->outside && w->winner[b[1]] == w->outside) continue;
            int edge[2] = {b[0],b[1]}, ep = mk_tet_mat_node_(mem,w,edge,2);
            for (int k = 0; k < 2; k++) {
                unsigned char owner = w->winner[b[k]];
                if (owner == w->outside) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 3616
                if (owner == 3) owner = 2;
#endif
                int p = mk_tet_mat_node_(mem,w,&b[k],1);
                mk_tet_label_append_(mem,&w->cells,p,k ? fp : ep,k ? ep : fp,center,owner);
            }
        }
    }
}

static inline int mk_tet_materials(mk_tet_labels *out, mk_tet_score score, const void *ctx,
                                   int nlabel, int outside, mk_tet_point lo, mk_tet_point hi, double h)
{
    if (!out || !score || nlabel < 1 || nlabel > 256 || outside < -1 || outside >= nlabel) return MK_TET_INVALID;
    mk_tet_mem_ *mem = mk_tet_begin_();
    if (!mem) return MK_TET_MEMORY;
    if (setjmp(mem->jump)) { int e = mem->error; mk_tet_end_(mem); return e; }
    mk_tet_lattice_ l;
    int rc = mk_tet_box_(&l,lo,hi,h);
    if (rc) mk_tet_fail_(mem,rc);
    mk_tet_material_work_ w = {.nlabel=nlabel,.outside=outside};
    const int n[3] = {l.nx,l.ny,l.nz};
    const double origin[3] = {lo.x,lo.y,lo.z};
    long total = l.n;
    for (int d = 0; d < 3; d++) {
        long area = (long)n[(d+1)%3] * n[(d+2)%3];
        if (total > INT_MAX || area > (INT_MAX-total)/2) mk_tet_fail_(mem,MK_TET_RANGE);
        w.first_boundary[d] = (int)total; total += 2*area;
    }
    w.points = mk_tet_alloc_(mem,(size_t)total,sizeof *w.points);
    w.scores = mk_tet_alloc_(mem,(size_t)total,(size_t)nlabel * sizeof *w.scores);
    w.winner = mk_tet_alloc_(mem,(size_t)total,1);
    w.boundary = mk_tet_alloc_(mem,(size_t)total,1);
    w.vertex = mk_tet_alloc_(mem,(size_t)total,sizeof *w.vertex);
    mk_tet_edges_init_(mem,&w.edges,64);
    mk_tet_edges_init_(mem,&w.faces,64);
    for (int i = 0; i < l.n; i++) {
        unsigned char sides = 0;
        if (i < l.nb) {
            long v = i;
            for (int d = 0; d < 3; d++) {
                int k = (int)(v % (n[d]+1)); v /= n[d]+1;
                if (k == 0 || k == n[d]) sides |= (unsigned char)(1u << (2*d + (k != 0)));
            }
        }
        mk_tet_mat_sample_(mem,&w,i,mk_tet_lpos_(&l,i),sides,score,ctx);
    }
    for (int d = 0; d < 3; d++) {
        for (int k = 0; k < l.nz; k++) for (int j = 0; j < l.ny; j++) for (int i = 0; i < l.nx; i++) {
            long red[2], c[4];
            if (!mk_tet_ring_(&l,d,i,j,k,red,c)) continue;
            for (int t = 0; t < 4; t++) {
                const int q[4] = {(int)red[0],(int)red[1],(int)c[t],(int)c[(t+1)%4]};
                mk_tet_mat_parent_(mem,&w,q);
            }
        }
        int u = (d+1)%3, v = (d+2)%3;
        long stride[3] = {1,l.nx+1,(long)(l.nx+1)*(l.ny+1)};
        for (int side = 0; side < 2; side++) {
#if defined(MK_MUTATE) && MK_MUTATE == 3615
            if (!d && side) continue;
#endif
            for (int b = 0; b < n[v]; b++) for (int a = 0; a < n[u]; a++) {
                int ii[3] = {0};
                ii[u] = a; ii[v] = b; ii[d] = side ? n[d]-1 : 0;
                int red = (int)mk_tet_center_(&l,ii[0],ii[1],ii[2]);
                ii[d] = side ? n[d] : 0;
                double p[3];
                for (int j = 0; j < 3; j++) p[j] = origin[j] + (ii[j] + (j != d ? 0.5 : 0.0)) * h;
                int mid = w.first_boundary[d] + (side*n[v]+b)*n[u] + a;
                mk_tet_mat_sample_(mem,&w,mid,mk_v3_make(p[0],p[1],p[2]),(unsigned char)(1u << (2*d+side)),score,ctx);
                long c0 = mk_tet_corner_(&l,ii[0],ii[1],ii[2]);
                long c[4] = {c0,c0+stride[u],c0+stride[u]+stride[v],c0+stride[v]};
                for (int t = 0; t < 4; t++) {
                    int a0 = (int)c[t], b0 = (int)c[(t+1)%4];
                    const int q[4] = {red,mid,side ? a0 : b0,side ? b0 : a0};
                    mk_tet_mat_parent_(mem,&w,q);
                }
            }
        }
    }
    w.result.t = w.cells.t; w.result.nt = w.cells.n; w.result.reg = w.cells.reg;
    if (w.result.nt) {
        mk_tet_mesh view = {.nv=w.result.nv,.nt=w.result.nt,.x=w.result.x,.t=w.result.t};
        double lo_angle = asin(1.0/2048) * (180.0/0x1.921fb54442d18p+1);
        rc = mk_tet_check_angles(&view,lo_angle,180-lo_angle);
        if (rc) mk_tet_fail_(mem,rc);
    }
    mk_tet_labels_commit_(mem,out,&w.result);
    mk_tet_end_(mem);
    return 0;
}

#undef mk_tet_point_
#undef mk_tet_add_
#undef mk_tet_sub_
#undef mk_tet_mul_
#undef mk_tet_mad_
#undef mk_tet_dot_
#undef mk_tet_cross_
#endif
