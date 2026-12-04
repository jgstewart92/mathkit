/* mathkit: isotropic remeshing of an oriented triangle surface. Header only.
   mk_remesh changes edge lengths toward a positive target in the coordinates' own units.
   A cycle splits long edges, contracts short ones, improves valences by swapping diagonals,
   and relaxes vertices in their tangent planes. New and moved free points project to the
   original triangles in the same surface patch. Boundary edges and selected creases can
   subdivide, but their corners and original polylines stay in place. Topology edits have
   a fixed order; the nearest-point batches give identical results at any thread count. */
#ifndef MK_REMESH_H
#define MK_REMESH_H
#include "mk_dec.h"
#include "mk_graft.h"

typedef struct {
    double edge;                   /* uniform target when field is NULL */
    double feature_angle;          /* degrees between adjacent normals; 180 disables automatic creases */
    int iterations;                /* zero validates and copies the input */
    const double *field;           /* NULL or nv positive target lengths, linear on each source face */
    const unsigned char *feature;  /* NULL or 3 nt bytes; side k goes from corner k to (k+1)%3 */
} mk_remesh_opts;
typedef struct {
    long splits, collapses, flips, moved; /* committed edge operations and individual vertex relocations */
    long stopped;                         /* a cycle would degenerate or cross; returned the preceding surface */
} mk_remesh_report;

typedef struct { long long key; int s[2]; } mk_remesh_edge_;
typedef struct {
    mk_gmesh m;
    double *h;
    int *patch;                    /* current face -> original smooth patch */
    mk_graft_ekey_ *feature;       /* exact protected segments, sorted by vertex pair */
    int nf;
} mk_remesh_work_;
typedef struct {
    const double *V, *field;
    int *T;                        /* contiguous original faces for each patch tree */
    mk_bvh *tree;
    int n;
} mk_remesh_ref_;

static inline long long mk_remesh_key_(int a, int b) { return (long long)mk_mtet_key_(a, b, NULL); }
static inline mk_dv3_ mk_remesh_pt_(const double *V, int v) { return mk_dv_(V[3*(size_t)v], V[3*(size_t)v+1], V[3*(size_t)v+2]); }
static inline mk_dv3_ mk_remesh_normal_(const double *V, const int *f)
{
    return mk_dtri_n_(mk_remesh_pt_(V,f[0]), mk_remesh_pt_(V,f[1]), mk_remesh_pt_(V,f[2]));
}
static inline int mk_remesh_cmp_(const void *x, const void *y)
{
    const mk_remesh_edge_ *a = x, *b = y;
    if (a->key != b->key) return a->key < b->key ? -1 : 1;
    return (a->s[0] > b->s[0]) - (a->s[0] < b->s[0]);
}
/* Sorted by edge and then face. Also rules out duplicated faces with opposite windings. */
static inline int mk_remesh_edges_(const mk_gmesh *m, mk_remesh_edge_ **out, int *ne)
{
    int n = 3*m->nt, count = 0;
    mk_remesh_edge_ *e = malloc((size_t)n * sizeof *e);
    if (!e) return -1;
    for (int t = 0; t < m->nt; t++) {
        const int *f = m->T + 3*t;
        for (int k = 0; k < 3; k++)
            e[3*t+k] = (mk_remesh_edge_){mk_remesh_key_(f[k], f[(k+1)%3]), {3*t+k,-1}};
    }
    qsort(e, (size_t)n, sizeof *e, mk_remesh_cmp_);
    for (int i = 0; i < n;) {
        int j = i+1;
        while (j < n && e[j].key == e[i].key) j++;
        if (j-i > 2) { free(e); return -1; }
        mk_remesh_edge_ edge = e[i];
        if (j-i == 2) {
            int a = edge.s[0], b = e[i+1].s[0];
            const int *f = m->T + 3*(a/3), *g = m->T + 3*(b/3);
            if (f[a%3] == g[b%3] || f[(a%3+2)%3] == g[(b%3+2)%3]) { free(e); return -1; }
            edge.s[1] = b;
        }
        e[count++] = edge;
        i = j;
    }
    *out = e, *ne = count;
    return 0;
}
static inline int mk_remesh_feature_(const mk_remesh_work_ *w, long long key)
{
    const mk_graft_ekey_ needle = {key,0};
    return w->nf && bsearch(&needle,w->feature,(size_t)w->nf,sizeof needle,mk_graft_ekcmp_) != NULL;
}
static inline int mk_remesh_copy_(const mk_gmesh *m, mk_gmesh *out)
{
    mk_gmesh a = {0};
    a.nv = m->nv, a.nt = m->nt;
    a.V = malloc(3*(size_t)a.nv*sizeof *a.V), a.T = malloc(3*(size_t)a.nt*sizeof *a.T);
    a.keep = calloc((size_t)a.nv, 1);
    if (!a.V || !a.T || !a.keep) { mk_gmesh_free(&a); return -1; }
    memcpy(a.V,m->V,3*(size_t)a.nv*sizeof *a.V), memcpy(a.T,m->T,3*(size_t)a.nt*sizeof *a.T);
    if (m->keep) memcpy(a.keep,m->keep,(size_t)a.nv);
    *out = a;
    return 0;
}
static inline void mk_remesh_ref_free_(mk_remesh_ref_ *s)
{
    if (s->tree) for (int p = 0; p < s->n; p++) mk_bvh_free(&s->tree[p]);
    free(s->tree), free(s->T);
}
static inline int mk_remesh_source_(mk_remesh_work_ *w, mk_remesh_ref_ *ref,
                                    const mk_remesh_opts *o, int *closed)
{
    mk_gmesh *m = &w->m;
    const int nt = m->nt;
    mk_remesh_edge_ *e = NULL;
    int ne, rc = -1, *root = NULL, *id = NULL, *start = NULL;
    mk_dv3_ *normal = NULL;
    if (mk_remesh_edges_(m,&e,&ne)) return -1;
    root = malloc((size_t)nt*sizeof *root), id = malloc((size_t)nt*sizeof *id);
    normal = malloc((size_t)nt*sizeof *normal);
    w->patch = malloc((size_t)nt*sizeof *w->patch);
    w->feature = malloc((size_t)ne*sizeof *w->feature);
    if (!root || !id || !normal || !w->patch || !w->feature) goto done;
    for (int t = 0; t < nt; t++) {
        root[t] = t, id[t] = -1;
        mk_dv3_ n = mk_remesh_normal_(m->V,m->T+3*t);
        double len = mk_dlen_(n);
        if (!(len > 0) || !isfinite(len)) goto done;
        normal[t] = mk_dmul_(n,1/len);
    }
    *closed = 1;
    for (int i = 0; i < ne; i++) {
        int a = e[i].s[0], b = e[i].s[1];
        int rim = b < 0;
        if (rim) *closed = 0;
        int sharp = 0;
        if (!rim && o->feature_angle < 180) {
            mk_dv3_ na = normal[a/3], nb = normal[b/3];
            double cosine = mk_ddot_(na,nb);
#if defined(MK_MUTATE) && MK_MUTATE == 3515
            sharp = cosine < cos(o->feature_angle*(3.14159265358979323846/180)); /* rounds a right angle above 90 */
#else
            double sine = mk_dlen_(mk_dcross_(na,nb));
            sharp = atan2(sine,cosine)*(180/3.14159265358979323846) > o->feature_angle;
#endif
        }
        int marked = o->feature && (o->feature[a] || (!rim && o->feature[b]));
#if defined(MK_MUTATE) && MK_MUTATE == 3506
        sharp = 0; /* ignore the dihedral */
#elif defined(MK_MUTATE) && MK_MUTATE == 3507
        marked = 0; /* ignore caller marks */
#elif defined(MK_MUTATE) && MK_MUTATE == 3508
        rim = 0; /* let a boundary vertex move */
#endif
        if (rim || sharp || marked) {
            long long key = e[i].key;
            w->feature[w->nf++] = (mk_graft_ekey_){key,0};
            m->keep[(int)(key>>32)] = m->keep[(uint32_t)key] = 1;
        } else if (b >= 0) {
            root[mk_graft_find_(root,b/3)] = mk_graft_find_(root,a/3);
        }
    }
    for (int t = 0; t < nt; t++) {
        int p = mk_graft_find_(root,t);
#if defined(MK_MUTATE) && MK_MUTATE == 3512
        p = 0; /* allow projection onto any nearby sheet */
#endif
        if (id[p] < 0) id[p] = ref->n++;
        w->patch[t] = id[p];
    }
    ref->T = malloc(3*(size_t)nt*sizeof *ref->T);
    ref->tree = calloc((size_t)ref->n,sizeof *ref->tree);
    start = calloc((size_t)ref->n+1,sizeof *start);
    if (!ref->T || !ref->tree || !start) goto done;
    for (int t = 0; t < nt; t++) start[w->patch[t]+1]++;
    for (int p = 0; p < ref->n; p++) start[p+1] += start[p], id[p] = start[p];
    for (int t = 0; t < nt; t++)
        memcpy(ref->T+3*id[w->patch[t]]++,m->T+3*t,3*sizeof *m->T);
    for (int p = 0; p < ref->n; p++)
        if (mk_bvh_build(&ref->tree[p],ref->V,ref->T+3*start[p],start[p+1]-start[p])) goto done;
    rc = 0;
done:
    free(e), free(root), free(id), free(start), free(normal);
    return rc;
}
/* Group the queries by original patch, then scatter each answer back to its own vertex.
   proposal and projected may alias. A negative patch holds the supplied point exactly. */
static inline int mk_remesh_project_(const mk_remesh_ref_ *ref, int n, const int *patch,
                                    const double *proposal, double *projected, double *h)
{
    if (!n) return 0;
    int rc = -1, np = ref->n;
    int *start = calloc((size_t)np+1,sizeof *start), *next = malloc((size_t)np*sizeof *next);
    int *order = malloc((size_t)n*sizeof *order), *tri = malloc((size_t)n*sizeof *tri);
    double *q = malloc(3*(size_t)n*sizeof *q);
    if (!start || !next || !order || !tri || !q) goto done;
    for (int v = 0; v < n; v++) if (patch[v] >= 0) start[patch[v]+1]++;
    for (int p = 0; p < np; p++) start[p+1] += start[p], next[p] = start[p];
    for (int v = 0; v < n; v++) {
        if (patch[v] < 0) {
            if (projected != proposal) memcpy(projected+3*v,proposal+3*v,3*sizeof *projected);
        } else {
            int i = next[patch[v]]++;
            order[i] = v;
            memcpy(q+3*i,proposal+3*v,3*sizeof *q);
        }
    }
    for (int p = 0; p < np; p++) {
        const mk_bvh *b = &ref->tree[p];
        int lo = start[p], hi = start[p+1];
        mk_bvh_nearest_many(b,q+3*lo,hi-lo,(double)INFINITY,NULL,tri+lo,q+3*lo);
        for (int i = lo; i < hi; i++) {
            int v = order[i], t = tri[i];
            if (t < 0) goto done;
#if defined(MK_MUTATE) && MK_MUTATE == 3514
            if (0 && ref->field) { /* keep the target from before the vertex moved */
#else
            if (ref->field) {
#endif
                const int *f = b->T+3*t;
                double weight[3], point[3];
                (void)mk_closest_pt_tri(q+3*i,ref->V+3*f[0],ref->V+3*f[1],ref->V+3*f[2],weight,point);
                double hv = weight[0]*ref->field[f[0]] + weight[1]*ref->field[f[1]] + weight[2]*ref->field[f[2]];
                /* A convex interpolation stays in its vertices' range, including at a rounding tie. */
                double low = fmin(ref->field[f[0]],fmin(ref->field[f[1]],ref->field[f[2]]));
                double high = fmax(ref->field[f[0]],fmax(ref->field[f[1]],ref->field[f[2]]));
                h[v] = fmax(low,fmin(high,hv));
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3504
            if (projected != proposal) memcpy(projected+3*v,proposal+3*v,3*sizeof *q); /* leave the point off its source */
#else
            memcpy(projected+3*v,q+3*i,3*sizeof *q);
#endif
        }
    }
    rc = 0;
done:
    free(q), free(tri), free(order), free(next), free(start);
    return rc;
}

static inline double mk_remesh_mean_(double a, double b) { return a + (b-a)*0.5; }
static inline int mk_remesh_long_(double length, double a, double b)
{
    return 0.75*length > mk_remesh_mean_(a,b);
}
/* One generation per cycle. A shared midpoint gets one number regardless of face order.
   Each split side adds one child face to its parent's triangulation. */
static inline int mk_remesh_split_(mk_remesh_work_ *w, const mk_remesh_ref_ *ref, mk_remesh_report *r)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3500
    (void)w; (void)ref; (void)r; return 0; /* leave all long edges */
#else
    mk_gmesh *m = &w->m, next = {0};
    mk_remesh_edge_ *e = NULL;
    mk_graft_ekey_ *feature = NULL;
    int *mid = NULL, *patch = NULL, *source = NULL, ne, rc = -1;
    double *h = NULL;
    if (mk_remesh_edges_(m,&e,&ne)) return -1;
    mid = malloc(3*(size_t)m->nt*sizeof *mid);
    if (!mid) goto done;
    for (int s = 0; s < 3*m->nt; s++) mid[s] = -1;
    int ns = 0;
    long faces = m->nt;
    for (int i = 0; i < ne; i++) {
        int a = (int)(e[i].key>>32), b = (int)(uint32_t)e[i].key;
        double len = mk_dlen_(mk_dsub_(mk_remesh_pt_(m->V,a),mk_remesh_pt_(m->V,b)));
        if (!mk_remesh_long_(len,w->h[a],w->h[b])) continue;
        if ((long)m->nv + ns + 1 > INT_MAX/4) goto done;
        int v = m->nv + ns++;
        mid[e[i].s[0]] = v, faces++;
        if (e[i].s[1] >= 0) mid[e[i].s[1]] = v, faces++;
    }
    if (!ns) { rc = 0; goto done; }
    if (faces > INT_MAX/4) goto done;
    next.nv = m->nv+ns, next.nt = (int)faces;
    next.V = malloc(3*(size_t)next.nv*sizeof *next.V), next.T = malloc(3*(size_t)next.nt*sizeof *next.T);
    next.keep = malloc((size_t)next.nv), h = malloc((size_t)next.nv*sizeof *h);
    patch = malloc((size_t)next.nt*sizeof *patch), source = malloc((size_t)ns*sizeof *source);
    feature = malloc(((size_t)w->nf + (size_t)ns)*sizeof *feature);
    if (!next.V || !next.T || !next.keep || !h || !patch || !source || !feature) goto done;
    memcpy(next.V,m->V,3*(size_t)m->nv*sizeof *m->V), memcpy(next.keep,m->keep,(size_t)m->nv);
    memcpy(h,w->h,(size_t)m->nv*sizeof *h);
    int nf = 0;
    for (int i = 0; i < ne; i++) {
        long long key = e[i].key;
        int a = (int)(key>>32), b = (int)(uint32_t)key, v = mid[e[i].s[0]];
        int held = mk_remesh_feature_(w,key);
        if (v < 0) {
            if (held) feature[nf++] = (mk_graft_ekey_){key,0};
            continue;
        }
        if (held) {
            feature[nf++] = (mk_graft_ekey_){mk_remesh_key_(a,v),0};
            feature[nf++] = (mk_graft_ekey_){mk_remesh_key_(v,b),0};
        }
        for (int k = 0; k < 3; k++) next.V[3*v+k] = 0.5*(m->V[3*a+k]+m->V[3*b+k]);
        h[v] = mk_remesh_mean_(w->h[a],w->h[b]), next.keep[v] = (unsigned char)held;
        source[v-m->nv] = held ? -1 : w->patch[e[i].s[0]/3];
    }
    qsort(feature,(size_t)nf,sizeof *feature,mk_graft_ekcmp_);
    double *new_points = next.V+3*m->nv;
    if (mk_remesh_project_(ref,ns,source,new_points,new_points,h+m->nv)) goto done;
    int f = 0;
    for (int t = 0; t < m->nt; t++) {
        const int *v = m->T+3*t, *x = mid+3*t;
        int n = (x[0]>=0)+(x[1]>=0)+(x[2]>=0);
        int children = mk_graft_split_face_(next.V,v,x,n,next.T+3*f);
        mk_dv3_ old = mk_remesh_normal_(m->V,v);
        for (int j = 0; j < children; j++, f++) {
            if (!(mk_ddot_(old,mk_remesh_normal_(next.V,next.T+3*f)) > 0)) { rc = 1; goto done; }
            patch[f] = w->patch[t];
        }
    }
    mk_gmesh_free(m), free(w->h), free(w->patch), free(w->feature);
    *m = next, w->h = h, w->patch = patch, w->feature = feature, w->nf = nf;
    next = (mk_gmesh){0}, h = NULL, patch = NULL, feature = NULL;
    r->splits += ns, rc = 0;
done:
    mk_gmesh_free(&next), free(e), free(mid), free(h), free(patch), free(source), free(feature);
    return rc;
#endif
}

/* The decimator supplies its live fan, linkage, quadric ordering and geometric refusals.
   A contraction must also be short at this location and leave no overlong spoke behind. */
static inline int mk_remesh_short_(const mk_dec_ *c, int u, int v, const void *ctx)
{
    const double *h = ctx;
    const mk_dv3_ p = mk_dec_pt_(c,v);
    double len = mk_dlen_(mk_dsub_(p,mk_dec_pt_(c,u)));
    if (!(len < 0.8*mk_remesh_mean_(h[u],h[v]))) return 0;
    for (int i = 0; i < c->NVT[u]; i++) {
        int t = mk_dec_vt_(c,u)[i];
        const int *f = mk_dec_f_(c,t);
        if (mk_dec_has3_(f,v)) continue;
        for (int k = 0; k < 3; k++) {
            int b = f[k];
            if (b != u && mk_remesh_long_(mk_dlen_(mk_dsub_(p,mk_dec_pt_(c,b))),h[v],h[b])) return 0;
        }
    }
    return 1;
}
static inline int mk_remesh_collapse_(mk_remesh_work_ *w, mk_remesh_report *r)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3501
    (void)w; (void)r; return 0; /* leave all short edges */
#else
    mk_gmesh *m = &w->m;
    unsigned char *alive = malloc((size_t)m->nv);
    int *map = malloc((size_t)m->nv*sizeof *map), *T = malloc(3*(size_t)m->nt*sizeof *T);
    int *face = malloc((size_t)m->nt*sizeof *face), nt = 0, nv = 0, rc = -1;
    mk_dec_opts opt = {0};
    opt.keep = m->keep, opt.nregion = 1;
    if (!alive || !map || !T || !face ||
        mk_decimate_filter_(m->V,m->nv,m->T,m->nt,&opt,alive,T,&nt,face,NULL,mk_remesh_short_,w->h)) goto done;
    if (nt == m->nt) { rc = 0; goto done; }
    for (int v = 0; v < m->nv; v++) {
        if (!alive[v]) { if (m->keep[v]) goto done; continue; }
        map[v] = nv;
        memmove(m->V+3*nv,m->V+3*v,3*sizeof *m->V);
        m->keep[nv] = m->keep[v], w->h[nv++] = w->h[v];
    }
    for (int i = 0; i < 3*nt; i++) T[i] = map[T[i]];
    /* The decimator emits faces in source order, so forward compaction preserves labels. */
    for (int t = 0; t < nt; t++) w->patch[t] = w->patch[face[t]];
    for (int i = 0; i < w->nf; i++) {
        long long key = w->feature[i].k;
        w->feature[i].k = mk_remesh_key_(map[(int)(key>>32)],map[(uint32_t)key]);
    }
    free(m->T), m->T = T, T = NULL;
    r->collapses += m->nv-nv, m->nv = nv, m->nt = nt, rc = 0;
done:
    free(face), free(T), free(map), free(alive);
    return rc;
#endif
}
/* Edges meeting the same vertex may both flip. The degree updates immediately; the two
   faces of an accepted flip sit out the rest of this pass. The map also holds newly
   introduced diagonals, so two disjoint face pairs cannot introduce one edge twice. */
static inline int mk_remesh_flip_(mk_remesh_work_ *w, mk_remesh_report *r)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3502
    (void)w; (void)r; return 0; /* skip valence equalization */
#else
    mk_gmesh *m = &w->m;
    mk_remesh_edge_ *e = NULL;
    int ne;
    if (mk_remesh_edges_(m, &e, &ne)) return -1;
    int *degree = calloc((size_t)m->nv, sizeof *degree);
    unsigned char *used = calloc((size_t)m->nt, 1);
    mk_gmap_ seen = {0};
    int rc = -1;
    if (!degree || !used || mk_gmap_init_(&seen, (size_t)ne + (size_t)m->nt / 2)) goto done;
    for (int i = 0; i < ne; ++i) {
        const int s = e[i].s[0], k = s % 3;
        const int a = m->T[s], b = m->T[s - k + (k + 1) % 3];
        degree[a]++; degree[b]++;
        /* An oriented manifold rim has one outgoing rim edge per vertex. This +2
           makes (degree - 6) the error from 4 there and from 6 in the interior. */
        if (e[i].s[1] < 0) degree[a] += 2;
        const uint64_t key = (uint64_t)e[i].key;
        seen.k[mk_gmap_slot_(&seen, key)] = key;
    }
    for (int i = 0; i < ne; ++i) {
        const int s = e[i].s[0], z = e[i].s[1];
        if (z < 0) continue;
        const int t = s / 3, u = z / 3;
        if (used[t] || used[u] || w->patch[t] != w->patch[u] || mk_remesh_feature_(w, e[i].key)) continue;
        int *f = m->T + 3 * (size_t)t, *g = m->T + 3 * (size_t)u;
        const int k = s % 3, j = z % 3;
        const int a = f[k], b = f[(k + 1) % 3], c = f[(k + 2) % 3], d = g[(j + 2) % 3];
        if (c == d || g[j] != b || g[(j + 1) % 3] != a) continue;
        /* Half the change in summed squared degree error from (-1,-1,+1,+1). */
        const long delta = 2L + degree[c] + degree[d] - degree[a] - degree[b];
        if (delta > 0) continue;
        const uint64_t key = (uint64_t)mk_remesh_key_(c, d);
        const size_t slot = mk_gmap_slot_(&seen, key);
        if (seen.k[slot] == key) continue;
        const mk_dv3_ A = mk_remesh_pt_(m->V, a), B = mk_remesh_pt_(m->V, b);
        const mk_dv3_ C = mk_remesh_pt_(m->V, c), D = mk_remesh_pt_(m->V, d);
        const double oldcos = fmax(mk_dmax_cos_(A,B,C), mk_dmax_cos_(B,A,D));
        const double newcos = fmax(mk_dmax_cos_(C,A,D), mk_dmax_cos_(D,B,C));
        if (!(newcos <= oldcos) || (delta == 0 && !(newcos < oldcos))) continue;
        const mk_dv3_ old0 = mk_dtri_n_(A,B,C), old1 = mk_dtri_n_(B,A,D);
        const mk_dv3_ new0 = mk_dtri_n_(C,A,D), new1 = mk_dtri_n_(D,B,C);
        if (!(mk_ddot_(new0,old0) > 0 && mk_ddot_(new0,old1) > 0 &&
              mk_ddot_(new1,old0) > 0 && mk_ddot_(new1,old1) > 0)) continue;
        f[0] = c; f[1] = a; f[2] = d;
        g[0] = d; g[1] = b; g[2] = c;
        degree[a]--; degree[b]--; degree[c]++; degree[d]++;
        used[t] = used[u] = 1;
        seen.k[slot] = key;
        r->flips++;
    }
    rc = 0;
done:
    free(seen.k); free(seen.v); free(used); free(degree); free(e);
    return rc;
#endif
}

typedef struct {
    mk_dv3_ normal, offset;
    int first, count;
} mk_remesh_ring_;

/* A Jacobi proposal from the distinct neighbors of each free vertex. Around an
   interior vertex each incident oriented triangle supplies one outgoing neighbor.
   Project in batches, then accept against the current fan in vertex order. Every
   intermediate face keeps positive dot with its normal at the start of the pass. */
static inline int mk_remesh_relax_(mk_remesh_work_ *w, const mk_remesh_ref_ *ref, mk_remesh_report *r)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3503
    (void)w; (void)ref; (void)r; return 0; /* skip tangential relocation */
#else
    mk_gmesh *m = &w->m;
    const size_t nv = (size_t)m->nv, nt = (size_t)m->nt;
    mk_remesh_ring_ *ring = calloc(nv, sizeof *ring);
    mk_dv3_ *normal = malloc(nt * sizeof *normal);
    int *next = malloc(3 * nt * sizeof *next), *patch = malloc(nv * sizeof *patch);
    double *proposal = malloc(3 * nv * sizeof *proposal), *projected = malloc(3 * nv * sizeof *projected);
    double *h = malloc(nv * sizeof *h);
    int rc = -1;
    if (!ring || !normal || !next || !patch || !proposal || !projected || !h) goto done;
    for (int v = 0; v < m->nv; ++v) {
        ring[v].first = -1;
        patch[v] = -1;
    }
    for (int t = 0; t < m->nt; ++t) {
        const int *f = m->T + 3 * (size_t)t;
        const mk_dv3_ p[3] = {mk_remesh_pt_(m->V, f[0]), mk_remesh_pt_(m->V, f[1]), mk_remesh_pt_(m->V, f[2])};
        normal[t] = mk_dtri_n_(p[0], p[1], p[2]);
        for (int k = 0; k < 3; ++k) {
            const int v = f[k], s = 3 * t + k;
            if (m->keep[v]) continue;
            if (patch[v] >= 0 && patch[v] != w->patch[t]) goto done;
            patch[v] = w->patch[t];
            mk_remesh_ring_ *a = &ring[v];
            a->normal = mk_dadd_(a->normal, normal[t]);
            a->offset = mk_dadd_(a->offset, mk_dsub_(p[(k + 1) % 3], p[k]));
            next[s] = a->first; a->first = s; a->count++;
        }
    }
    memcpy(proposal, m->V, 3 * nv * sizeof *proposal);
    memcpy(h, w->h, nv * sizeof *h);
    for (int v = 0; v < m->nv; ++v) {
        if (patch[v] < 0) continue;
        const mk_remesh_ring_ *a = &ring[v];
        const double length = mk_dlen_(a->normal);
        if (!isfinite(length)) goto done;
        if (length == 0) { patch[v] = -1; continue; }
        const mk_dv3_ n = mk_dmul_(a->normal, 1 / length), d = mk_dmul_(a->offset, 1.0 / a->count);
        const mk_dv3_ tangent = mk_dsub_(d, mk_dmul_(n, mk_ddot_(n, d)));
        /* MADE UP damping 1/2, to reduce oscillation of simultaneous neighbor proposals. */
        const mk_dv3_ p = mk_dadd_(mk_remesh_pt_(m->V, v), mk_dmul_(tangent, 0.5));
        if (!isfinite(p.x) || !isfinite(p.y) || !isfinite(p.z)) goto done;
        double *q = proposal + 3 * (size_t)v;
        q[0] = p.x; q[1] = p.y; q[2] = p.z;
    }
    if (mk_remesh_project_(ref, m->nv, patch, proposal, projected, h)) goto done;
    for (int v = 0; v < m->nv; ++v) {
        if (patch[v] < 0) continue;
        const mk_dv3_ p = mk_remesh_pt_(projected, v);
        if (!isfinite(p.x) || !isfinite(p.y) || !isfinite(p.z)) goto done;
        double *dest = m->V + 3 * (size_t)v;
        if (dest[0] == p.x && dest[1] == p.y && dest[2] == p.z) { w->h[v] = h[v]; continue; }
        int ok = 1;
        for (int s = ring[v].first; s >= 0 && ok; s = next[s]) {
            const int k = s % 3, t = s / 3, *f = m->T + 3 * (size_t)t;
            const mk_dv3_ b = mk_remesh_pt_(m->V, f[(k + 1) % 3]), c = mk_remesh_pt_(m->V, f[(k + 2) % 3]);
            ok = mk_ddot_(normal[t], mk_dtri_n_(p, b, c)) > 0;
        }
        if (ok) {
            dest[0] = p.x; dest[1] = p.y; dest[2] = p.z;
            w->h[v] = h[v]; r->moved++;
        }
    }
    rc = 0;
done:
    free(h); free(projected); free(proposal); free(patch); free(next); free(normal); free(ring);
    return rc;
#endif
}

static inline long mk_remesh_crossings_(const mk_gmesh *m)
{
    mk_bvh b;
    if (mk_bvh_build(&b,m->V,m->T,m->nt)) return -1;
    long pairs = mk_bvh_crossings(&b,NULL);
    mk_bvh_free(&b);
    return pairs;
}
/* Each protected segment must still be an actual mesh edge. It is insufficient for two
   surviving vertices merely to lie on the old feature. */
static inline int mk_remesh_check_(const mk_remesh_work_ *w, int closed)
{
    const mk_gmesh *m = &w->m;
    int fan = mk_gmesh_regular_(m,NULL,NULL,!closed);
    if (fan) return fan;
    mk_remesh_edge_ *e = NULL;
    int ne;
    if (mk_remesh_edges_(m,&e,&ne)) return -1;
    int j = 0;
    for (int i = 0; i < ne && j < w->nf; i++)
        if (e[i].key == w->feature[j].k) j++;
    free(e);
    if (j != w->nf) return 1;
    long pairs = mk_remesh_crossings_(m);
#if defined(MK_MUTATE) && MK_MUTATE == 3513
    return pairs < 0 ? -1 : 0; /* publish a crossing introduced during the cycle */
#else
    return pairs < 0 ? -1 : pairs != 0;
#endif
}

/* V[3 nv], T[3 nt], and o are borrowed for the call. out is zero-initialized or previously
   returned (it may itself supply the input). Success, 0: replaces *out with owned V, T and
   keep[nv], one on constrained vertices. Free with mk_gmesh_free. rep is optional.
   Edges over 4/3 of the endpoint mean target split; below 4/5 they can contract to an
   endpoint in quadric-cost order. A contraction cannot lengthen a spoke beyond its local
   long-edge threshold. An angle strictly above feature_angle is a crease, and a nonzero
   mark on either side always protects the edge. Segments can split once per cycle.
   Refuses (-1) bad sizes/options/indices, nonfinite inputs, zero-area faces, unused vertices,
   inconsistent or disconnected vertex fans, duplicate faces, strict input crossings, loss
   of numeric range, or failed allocation. A cycle also refuses a surface whose extent on an
   axis reaches 2^32 of its mean edges (mk_decimate's grid), which splits can bring about.
   A refusal leaves *out and *rep untouched.
   The kit's self-crossing predicate counts edges strictly penetrating a vertex-disjoint
   face. The surface need not be closed or connected. No continuous distance bound is implied. */
static inline int mk_remesh(const double *V, int nv, const int *T, int nt, const mk_remesh_opts *o,
                            mk_gmesh *out, mk_remesh_report *rep)
{
    if (!V || !T || !o || !out || nv < 3 || nt < 1 || nv > INT_MAX/4 || nt > INT_MAX/4 ||
        o->iterations < 0 || !(o->feature_angle >= 0 && o->feature_angle <= 180)) return -1;
    const double *field = o->field;
#if defined(MK_MUTATE) && MK_MUTATE == 3505
    field = NULL; /* use one scalar everywhere */
#endif
    if (!field && (!(o->edge > 0) || !isfinite(o->edge))) return -1;
    for (int i = 0; i < 3*nt; i++) if (T[i] < 0 || T[i] >= nv) return -1;
    double big = 0;
    for (int i = 0; i < 3*nv; i++) {
        if (!isfinite(V[i])) return -1;
        big = fmax(big,fabs(V[i]));
    }
    if (!big) return -1;
    /* An exact common binary scale protects the inherited normal and quadric products even
       when units are very large or small. Refuse an input or result which cannot round-trip. */
    int exponent;
    (void)frexp(big,&exponent);
    int shift = -exponent, rc = -1, closed = 0;
    mk_remesh_work_ w = {0};
    mk_remesh_ref_ ref = {0};
    mk_remesh_report r = {0};
    mk_gmesh previous = {0};
    double *fixed = malloc(3*(size_t)nv*sizeof *fixed);
    double *source_h = field ? malloc((size_t)nv*sizeof *source_h) : NULL;
    w.h = malloc((size_t)nv*sizeof *w.h);
    if (!fixed || !w.h || (field && !source_h)) goto done;
    for (int i = 0; i < 3*nv; i++) {
        fixed[i] = scalbn(V[i],shift);
        if (scalbn(fixed[i],-shift) != V[i]) goto done;
    }
    for (int v = 0; v < nv; v++) {
        double hv = field ? field[v] : o->edge;
        if (!(hv > 0) || !isfinite(hv)) goto done;
        w.h[v] = scalbn(hv,shift);
        if (!(w.h[v] > 0) || !isfinite(w.h[v]) || scalbn(w.h[v],-shift) != hv) goto done;
        if (source_h) source_h[v] = w.h[v];
    }
    ref.V = fixed, ref.field = source_h;
    const mk_gmesh in = {.V = fixed, .T = (int *)T, .nv = nv, .nt = nt};
    if (mk_remesh_copy_(&in,&w.m)) goto done;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3510)
    if (mk_gmesh_regular_(&w.m,NULL,NULL,1)) goto done;
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 3509)
    if (mk_remesh_crossings_(&w.m) != 0) goto done;
#endif
    if (mk_remesh_source_(&w,&ref,o,&closed)) goto done;
    for (int i = 0; i < o->iterations; i++) {
        mk_remesh_report before = r;
        if (mk_remesh_copy_(&w.m,&previous)) goto done;
        int status = mk_remesh_split_(&w,&ref,&r);
        if (!status) status = mk_remesh_collapse_(&w,&r);
        if (!status) status = mk_remesh_flip_(&w,&r);
        if (!status) status = mk_remesh_relax_(&w,&ref,&r);
        if (!status) status = mk_remesh_check_(&w,closed);
        if (status < 0) goto done;
        if (status > 0) {
            mk_gmesh_free(&w.m), w.m = previous, previous = (mk_gmesh){0};
            r = before, r.stopped = 1;
            break;
        }
        mk_gmesh_free(&previous);
        if (r.splits == before.splits && r.collapses == before.collapses &&
            r.flips == before.flips && r.moved == before.moved) break;
    }
    for (int i = 0; i < 3*w.m.nv; i++) {
        double a = w.m.V[i], x = scalbn(a,-shift);
        if (!isfinite(x) || scalbn(x,shift) != a) goto done;
        w.m.V[i] = x;
    }
    mk_gmesh_free(out), *out = w.m, w.m = (mk_gmesh){0};
    if (rep) *rep = r;
    rc = 0;
done:
#if defined(MK_MUTATE) && MK_MUTATE == 3511
    if (rc && rep) rep->moved = -1; /* publish a partial report on a refusal */
#endif
    mk_gmesh_free(&previous), mk_gmesh_free(&w.m), mk_remesh_ref_free_(&ref);
    free(w.feature), free(w.patch), free(w.h), free(source_h), free(fixed);
    return rc;
}
#endif
