/* mathkit: mass and surface deviation of indexed triangle meshes. Coordinates are
   V[3*v+k] and T[3*t+j] indexes a vertex. Length units are the caller's. Public
   calls publish their results only on success. Header only, LP64. */
#ifndef MK_MMEAS_H
#define MK_MMEAS_H
#include "mk_cut.h"
#include "mk_refit.h"
#include "mk_wind.h"
#include "mk_linalg.h"

typedef struct { int nv, nt; const double *V; const int *T; } mk_mmeas_mesh;
typedef enum {
    MK_MMEAS_OK, MK_MMEAS_INPUT, MK_MMEAS_RANGE, MK_MMEAS_MEMORY,
    MK_MMEAS_OPEN, MK_MMEAS_NONMANIFOLD, MK_MMEAS_ORIENTATION,
    MK_MMEAS_DEGENERATE, MK_MMEAS_LIMIT
} mk_mmeas_status;

static inline const char *mk_mmeas_reason(mk_mmeas_status s)
{
    switch (s) {
    case MK_MMEAS_OK:          return "success";
    case MK_MMEAS_INPUT:       return "invalid argument, coordinate or vertex index";
    case MK_MMEAS_RANGE:       return "outside numerical or index range";
    case MK_MMEAS_MEMORY:      return "out of memory";
    case MK_MMEAS_OPEN:        return "open boundary";
    case MK_MMEAS_NONMANIFOLD: return "non-manifold edge or vertex";
    case MK_MMEAS_ORIENTATION: return "inconsistent surface orientation";
    case MK_MMEAS_DEGENERATE:  return "degenerate triangle or solid";
    case MK_MMEAS_LIMIT:       return "requested accuracy was not reached";
    default:                   return "unknown status";
    }
}

/* A triangle has zero area iff all three coordinate-plane orientations vanish.
   Rescaling each axis independently by a power of two preserves each sign and
   brings the inputs into mk_orient2's exact range. */
static inline mk_mmeas_status mk_mmeas_face_(const double *a, const double *b, const double *c)
{
    const double *v[3] = {a, b, c};
    double p[3][3];
    int usable[3] = {1,1,1};
    for (int k = 0; k < 3; ++k) {
        double largest = 0, smallest = DBL_MAX;
        for (int j = 0; j < 3; ++j) {
            double z = fabs(v[j][k]);
            largest = fmax(largest, z);
            if (z > 0) smallest = fmin(smallest, z);
        }
        int shift = (largest > 0x1p500 || smallest < 0x1p-480) ? 499 - ilogb(largest) : 0;
        for (int j = 0; j < 3; ++j) {
            p[j][k] = shift ? scalbn(v[j][k], shift) : v[j][k];
            if (v[j][k] != 0 && fabs(p[j][k]) < 0x1p-480) usable[k] = 0;
        }
    }
    for (int k = 0; k < 3; ++k) {
        int l = (k + 1) % 3;
        if (!usable[k] || !usable[l]) continue;
        double q[3][2];
        for (int j = 0; j < 3; ++j) { q[j][0] = p[j][k]; q[j][1] = p[j][l]; }
        if (mk_orient2(q[0], q[1], q[2])) return MK_MMEAS_OK;
    }
    return usable[0] && usable[1] && usable[2] ? MK_MMEAS_DEGENERATE : MK_MMEAS_RANGE;
}

static inline mk_mmeas_status mk_mmeas_validate_(const mk_mmeas_mesh *m)
{
    if (!m || !m->V || !m->T || m->nv < 3 || m->nt < 1) return MK_MMEAS_INPUT;
    if (m->nt > INT_MAX/3 || m->nv > INT_MAX/3) return MK_MMEAS_RANGE;
    for (int i = 0; i < 3*m->nv; ++i)
        if (!isfinite(m->V[i])) return MK_MMEAS_INPUT;
    for (int t = 0; t < m->nt; ++t) {
        const int *f = m->T + 3*t;
        for (int j = 0; j < 3; ++j)
            if (f[j] < 0 || f[j] >= m->nv) return MK_MMEAS_INPUT;
        mk_mmeas_status s = mk_mmeas_face_(m->V + 3*f[0], m->V + 3*f[1], m->V + 3*f[2]);
#if defined(MK_MUTATE) && MK_MUTATE == 3441
        if (s == MK_MMEAS_DEGENERATE) s = MK_MMEAS_OK; /* collinear corners accepted */
#endif
        if (s != MK_MMEAS_OK) return s;
    }
    return MK_MMEAS_OK;
}

/* Validated input. When supplied, part[nt] and count receive the edge-connected
   components of a closed surface, numbered by their first face. */
static inline mk_mmeas_status mk_mmeas_topology_parts_(const mk_mmeas_mesh *m, int *part, int *count)
{
    const int n = 3*m->nt;
    int *nb = malloc((size_t)n * sizeof *nb);
    int *link = NULL, *first = NULL;
    mk_mmeas_status status = MK_MMEAS_MEMORY;
    if (!nb) return status;
    int rc = mk_cut_nbrs_(m->T, m->nt, m->nv, nb);
    if (rc == 1) goto done;
    if (rc == 2) {
        /* The cut's unpaired slots include same-direction pairs. Refit counts
           just the slots on edges with multiplicity other than two. */
        long uses = mk_refit_open_edges(m->T, m->nt);
        if (uses < 0) goto done;
        long unpaired = 0;
        for (int h = 0; h < n; ++h) unpaired += nb[h] < 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3443
        if (unpaired > uses) { status = MK_MMEAS_OPEN; goto done; } /* a flipped pair reported as a hole */
#else
        if (unpaired > uses) { status = MK_MMEAS_ORIENTATION; goto done; }
#endif
    }
    link = malloc((size_t)n * sizeof *link);
    first = malloc((size_t)m->nv * sizeof *first);
    if (!link || !first) goto done;
    for (int h = 0; h < n; ++h) link[h] = h;
    for (int v = 0; v < m->nv; ++v) first[v] = -1;
    for (int h = 0; h < n; ++h) {
        if (nb[h] < 0) continue;
        int g = 3*nb[h], v = m->T[h];
        if (m->T[g] != v) g += m->T[g+1] == v ? 1 : 2;
        int root = mk_refit_uf_(link, h);
        link[root] = mk_refit_uf_(link, g);
    }
    /* The incident triangles at a manifold vertex form one ring or one path.
       An edge with more than two incident faces leaves at least three path
       ends at either vertex, so its link is disconnected as well. */
    for (int h = 0; h < n; ++h) {
        int v = m->T[h], r = mk_refit_uf_(link, h);
#if !(defined(MK_MUTATE) && MK_MUTATE == 3442) /* disjoint fans at a vertex treated as one */
        if (first[v] >= 0 && first[v] != r) { status = MK_MMEAS_NONMANIFOLD; goto done; }
#endif
        first[v] = r;
    }
    if (rc == 2) { status = MK_MMEAS_OPEN; goto done; }
    if (part && count) {
        for (int t = 0; t < m->nt; ++t) part[t] = -1;
        *count = 0;
        for (int t = 0; t < m->nt; ++t) {
            if (part[t] >= 0) continue;
            int id = (*count)++, top = 0;
            part[t] = id;
            link[top++] = t;
            while (top) {
                int f = link[--top];
                for (int j = 0; j < 3; ++j) {
                    int other = nb[3*f+j];
                    if (part[other] >= 0) continue;
                    part[other] = id;
                    link[top++] = other;
                }
            }
        }
    }
    status = MK_MMEAS_OK;
done:
    free(first);
    free(link);
    free(nb);
    return status;
}

static inline mk_mmeas_status mk_mmeas_topology_(const mk_mmeas_mesh *m)
{
    return mk_mmeas_topology_parts_(m, NULL, NULL);
}

#include "mk_dd.h"

typedef struct {
    double volume, area, mass, centroid[3];
    double inertia_center[3][3], inertia_origin[3][3];
    double principal[3], axes[3][3];
} mk_mmeas_properties;

/* A binary exponent on the kit's double-double sum lets the same accumulator hold
   length through fifth-power terms without first squeezing them into a double. */
typedef struct { mk_dd pair; int exponent; } mk_mmeas_mass_sum_;

static inline void mk_mmeas_mass_add_(mk_mmeas_mass_sum_ *a, long double x)
{
    if (x == 0) return;
    if (!isfinite(x)) { a->pair.hi = (double)NAN; return; }
    int e;
    const long double f = frexpl(x, &e);
    if (a->pair.hi == 0 && a->pair.lo == 0) a->exponent = e;
    if (e > a->exponent) {
        a->pair.hi = scalbn(a->pair.hi, a->exponent-e);
        a->pair.lo = scalbn(a->pair.lo, a->exponent-e);
        a->exponent = e;
    }
    const long double v = scalbnl(f, e-a->exponent);
    const double hi = (double)v;
#if defined(MK_MUTATE) && MK_MUTATE == 3440
    a->pair.hi += hi; /* ordinary binary64 sum loses small terms between opposing shells */
#else
    a->pair = mk_dd_add(a->pair, (mk_dd){hi, (double)(v-(long double)hi)});
#endif
}
static inline long double mk_mmeas_mass_value_(const mk_mmeas_mass_sum_ *a)
{
    return scalbnl((long double)a->pair.hi + (long double)a->pair.lo, a->exponent);
}

typedef struct {
    int start, nt;
    double lo[3], hi[3];
    long double vol, center[3], offset[3], product[6]; /* center from anchor, offset from lo; signed xx yy zz xy yz zx */
} mk_mmeas_shell_;

static inline long double mk_mmeas_mass_face_(const double *V, const int *face, const double *lo,
                          const long double *offset, long double p[3][3], long double n[3])
{
    const double *a = V + 3*face[0], *b = V + 3*face[1], *c = V + 3*face[2];
    long double ab[3], ac[3];
    for (int k = 0; k < 3; ++k) {
        ab[k] = (long double)b[k] - (long double)a[k];
        ac[k] = (long double)c[k] - (long double)a[k];
        p[0][k] = ((long double)a[k] - (long double)lo[k]) - offset[k];
        p[1][k] = ((long double)b[k] - (long double)lo[k]) - offset[k];
        p[2][k] = ((long double)c[k] - (long double)lo[k]) - offset[k];
    }
    mk_seg_cross_(ab, NULL, ac, NULL, n);
    return mk_seg_dot_(p[0], n);
}

static inline mk_mmeas_status mk_mmeas_shell_moments_(const double *V, const int *T,
            mk_mmeas_shell_ *s, const double *anchor, mk_mmeas_mass_sum_ *area)
{
    for (int k = 0; k < 3; ++k) s->lo[k] = s->hi[k] = V[3*T[0]+k];
    for (int i = 0; i < 3*s->nt; ++i)
        for (int k = 0; k < 3; ++k) {
            const double x = V[3*T[i]+k];
            s->lo[k] = fmin(s->lo[k], x);
            s->hi[k] = fmax(s->hi[k], x);
        }
    long double half[3], local_center[3];
    for (int k = 0; k < 3; ++k) half[k] = ((long double)s->hi[k] - (long double)s->lo[k])/2;

    mk_mmeas_mass_sum_ det = {0}, first[3] = {0}, second[6] = {0};
    for (int f = 0; f < s->nt; ++f) {
        long double p[3][3], n[3], sum[3];
        const long double d = mk_mmeas_mass_face_(V, T+3*f, s->lo, half, p, n);
        for (int k = 0; k < 3; ++k) sum[k] = p[0][k] + p[1][k] + p[2][k];
        long double face_area = hypotl(hypotl(n[0],n[1]),n[2])/2;
#if defined(MK_MUTATE) && MK_MUTATE == 3430
        face_area *= 2; /* use the parallelogram */
#endif
        mk_mmeas_mass_add_(area, face_area);
        mk_mmeas_mass_add_(&det, d);
        for (int k = 0; k < 3; ++k) mk_mmeas_mass_add_(&first[k], d*sum[k]);
        for (int k = 0; k < 6; ++k) {
            const int i = k%3, j = k<3 ? i : (i+1)%3;
            long double z = sum[i]*sum[j];
#if !(defined(MK_MUTATE) && MK_MUTATE == 3433) /* omit the doubled diagonal barycentric weights */
            for (int h = 0; h < 3; ++h) z += p[h][i]*p[h][j];
#endif
            mk_mmeas_mass_add_(&second[k], d*z);
        }
    }
    const long double d = mk_mmeas_mass_value_(&det);
    if (!isfinite(d)) return MK_MMEAS_RANGE;
    if (d == 0) return MK_MMEAS_DEGENERATE;
    s->vol = d/6;
#if defined(MK_MUTATE) && MK_MUTATE == 3431
    s->vol = d/3; /* double the tetrahedron's signed volume */
#endif
    for (int k = 0; k < 3; ++k) {
        local_center[k] = mk_mmeas_mass_value_(&first[k])/(4*d);
#if defined(MK_MUTATE) && MK_MUTATE == 3432
        local_center[k] *= 4.0L/3; /* the base face's centroid for the solid tetrahedron */
#endif
        s->offset[k] = half[k]+local_center[k];
        s->center[k] = ((long double)s->lo[k]-(long double)anchor[k]) + s->offset[k];
    }
    for (int k = 0; k < 6; ++k) {
        const int i = k%3, j = k<3 ? i : (i+1)%3;
        s->product[k] = mk_mmeas_mass_value_(&second[k])/120 - s->vol*local_center[i]*local_center[j];
    }
    return MK_MMEAS_OK;
}

/* Nonintersecting connected shells either nest wholly or are disjoint. A point
   on the inner shell works even when its centroid lies inside a different one. */
static inline mk_mmeas_status mk_mmeas_shell_sign_(const double *V, const int *T,
                                                   const mk_mmeas_shell_ *s, int n, int *sign)
{
    *sign = 0;
    for (int i = 0; i < n; ++i) {
        int depth = 0;
        const double *p = V + 3*T[3*s[i].start];
        for (int j = 0; j < n; ++j) {
            if (j == i) continue;
            int contains = 1;
            for (int k = 0; k < 3; ++k)
                if (s[j].lo[k] > s[i].lo[k] || s[j].hi[k] < s[i].hi[k]) contains = 0;
            if (!contains) continue;
            const double w = mk_winding_number(V, T + 3*s[j].start, s[j].nt, p);
            if (!isfinite(w)) return MK_MMEAS_RANGE;
            if (fabs(w) > 0.5) ++depth;
        }
        int expected = s[i].vol > 0 ? 1 : -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3438) /* expect a cavity wound in the same sense as its enclosing shell */
        if (depth%2) expected = -expected;
#else
        (void)depth;
#endif
        if (*sign && *sign != expected) return MK_MMEAS_ORIENTATION;
        *sign = expected;
    }
    return MK_MMEAS_OK;
}

static inline int mk_mmeas_mass_double_(long double x, double *v)
{
    if (!(fabsl(x) <= (long double)DBL_MAX)) return 0;
    *v = (double)x;
    return 1;
}

/* A slender solid's smallest moment can vanish or turn negative in the rounded
   3-by-3 tensor. Integrate the two perpendicular squared coordinates in the
   solver's own orthonormal frame; no subtraction of nearly equal moments. */
static inline long double mk_mmeas_axial_moment_(const double *V, const int *T, const mk_mmeas_shell_ *s,
            int n, int sign, const long double *rel, const mk_mmeas_properties *r, double density)
{
    long double perpendicular[2][3];
    for (int j = 0; j < 2; ++j) for (int k = 0; k < 3; ++k)
        perpendicular[j][k] = (long double)r->axes[j+1][k];
    mk_mmeas_mass_sum_ total = {0};
    for (int i = 0; i < n; ++i) {
        for (int t = 0; t < s[i].nt; ++t) {
            long double p[3][3], normal[3], square = 0;
            const long double d = mk_mmeas_mass_face_(V,T+3*(s[i].start+t),s[i].lo,s[i].offset,p,normal);
            for (int j = 0; j < 2; ++j) {
                long double sum = 0;
                for (int h = 0; h < 3; ++h) {
                    const long double q = mk_seg_dot_(p[h],perpendicular[j]);
                    square += q*q; sum += q;
                }
                square += sum*sum;
            }
            mk_mmeas_mass_add_(&total, sign*d*square);
        }
        long double shift[3];
        for (int k = 0; k < 3; ++k) shift[k] = s[i].center[k]-rel[k];
        for (int j = 0; j < 2; ++j) {
            const long double q = mk_seg_dot_(shift,perpendicular[j]);
            mk_mmeas_mass_add_(&total, sign*s[i].vol*120*q*q);
        }
    }
    return mk_mmeas_mass_value_(&total)*(long double)density/120;
}

static inline mk_mmeas_status mk_mmeas_join_moments_(const double *V, const int *T, const mk_mmeas_shell_ *s, int n, int sign,
            const double *anchor, double density, mk_mmeas_properties *r)
{
    mk_mmeas_mass_sum_ volume = {0}, first[3] = {0}, product[6] = {0};
    for (int p = 0; p < n; ++p) {
        mk_mmeas_mass_add_(&volume, sign*s[p].vol);
        for (int k = 0; k < 3; ++k) mk_mmeas_mass_add_(&first[k], sign*s[p].vol*s[p].center[k]);
    }
    const long double vol = mk_mmeas_mass_value_(&volume), mass = (long double)density*vol;
    if (!(vol > 0)) return isfinite(vol) ? MK_MMEAS_DEGENERATE : MK_MMEAS_RANGE;
    if (!mk_mmeas_mass_double_(vol, &r->volume) || r->volume == 0 ||
        !mk_mmeas_mass_double_(mass, &r->mass) || (density > 0 && r->mass == 0)) return MK_MMEAS_RANGE;
    long double rel[3], c[3];
    for (int k = 0; k < 3; ++k) {
        rel[k] = mk_mmeas_mass_value_(&first[k])/vol;
        c[k] = (long double)anchor[k]+rel[k];
        if (!mk_mmeas_mass_double_(c[k], &r->centroid[k])) return MK_MMEAS_RANGE;
    }
    for (int p = 0; p < n; ++p) {
        long double d[3];
        for (int k = 0; k < 3; ++k) d[k] = s[p].center[k]-rel[k];
        for (int k = 0; k < 6; ++k) {
            const int i = k%3, j = k<3 ? i : (i+1)%3;
            mk_mmeas_mass_add_(&product[k], sign*s[p].product[k]);
            mk_mmeas_mass_add_(&product[k], sign*s[p].vol*d[i]*d[j]);
        }
    }
    long double q[6];
    for (int k = 0; k < 6; ++k) q[k] = mk_mmeas_mass_value_(&product[k])*(long double)density;
    for (int i = 0; i < 3; ++i) {
        const int j = (i+1)%3, k = (i+2)%3;
        const long double diag = q[j]+q[k];
        long double off = -q[3+i];
#if defined(MK_MUTATE) && MK_MUTATE == 3434
        off = -off; /* put the product of inertia into the tensor with its opposite sign */
#endif
        long double od = diag, oo = off;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3435) /* omit the shift from center to origin */
        od += mass*(c[j]*c[j]+c[k]*c[k]);
        oo -= mass*c[i]*c[j];
#endif
        if (!mk_mmeas_mass_double_(diag, &r->inertia_center[i][i]) ||
            (density>0 && !(r->inertia_center[i][i]>0)) ||
            !mk_mmeas_mass_double_(off, &r->inertia_center[i][j]) ||
            !mk_mmeas_mass_double_(od, &r->inertia_origin[i][i]) ||
            !mk_mmeas_mass_double_(oo, &r->inertia_origin[i][j])) return MK_MMEAS_RANGE;
        r->inertia_center[j][i] = r->inertia_center[i][j];
        r->inertia_origin[j][i] = r->inertia_origin[i][j];
    }
    if (mk_sym3((const double (*)[3])r->inertia_center, r->principal, r->axes)<0) return MK_MMEAS_RANGE;
    for (int k = 0; k < 3; ++k) if (!isfinite(r->principal[k])) return MK_MMEAS_RANGE;
    /* At this ratio the rounded tensor can lose over half the binary64 digits. */
    if (density > 0 && (long double)r->principal[0] <= sqrtl((long double)DBL_EPSILON)*(long double)r->principal[2]) {
        const long double axial = mk_mmeas_axial_moment_(V,T,s,n,sign,rel,r,density);
        if (!mk_mmeas_mass_double_(axial,&r->principal[0]) || !(r->principal[0]>0) ||
            r->principal[0]>r->principal[1]) return MK_MMEAS_RANGE;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3437
    for (int i = 0; i < 3; ++i) { /* return columns where the interface promises rows */
        for (int j = 0; j < i; ++j) {
            double a = r->axes[i][j]; r->axes[i][j] = r->axes[j][i]; r->axes[j][i] = a;
        }
    }
#endif
    return MK_MMEAS_OK;
}

/* A uniform solid bounded by simple, disjoint closed shells. Cavities have the
   winding opposite their enclosing shell; reversing the whole boundary is valid.
   Intersections and contacts between geometric shells are outside this domain.
   Density is mass per length cubed, finite and nonnegative (1 for unit density).
   Both tensors are symmetric in the input coordinates. principal is ascending,
   axes[k] its kth right-handed unit direction; repeated moments admit any
   orthonormal basis of that space. A slender solid's small moment is integrated
   directly along the computed axis. An error leaves *out untouched.
   Eberly, Polyhedral Mass Properties (Revisited), pp. 2-4, 6: divergence reduces
   ten monomials to face integrals. Equivalently a signed tetrahedron (0,a,b,c) of
   volume v contributes v*S/4 and v*(S S^T + aa^T + bb^T + cc^T)/20, S=a+b+c. */
static inline mk_mmeas_status mk_mmeas_mass(const mk_mmeas_mesh *m, double density, mk_mmeas_properties *out)
{
    if (!out) return MK_MMEAS_INPUT;
#if defined(MK_MUTATE) && MK_MUTATE == 3439
    *out = (mk_mmeas_properties){0}; /* erase the caller's last result before validation */
#endif
    if (!(density >= 0) || !isfinite(density)) return MK_MMEAS_INPUT;
#if defined(MK_MUTATE) && MK_MUTATE == 3436
    density = 1; /* treat every material as unit density */
#endif
    mk_mmeas_status status = mk_mmeas_validate_(m);
    if (status != MK_MMEAS_OK) return status;
    int nc = 0, *part = malloc((size_t)m->nt*sizeof *part), *grouped = NULL;
    mk_mmeas_shell_ *shell = NULL;
    if (!part) return MK_MMEAS_MEMORY;
    status = mk_mmeas_topology_parts_(m, part, &nc);
    if (status != MK_MMEAS_OK) goto done;
    shell = calloc((size_t)nc, sizeof *shell);
    if (!shell) { status = MK_MMEAS_MEMORY; goto done; }
    const int *T = m->T;
    if (nc > 1) {
        grouped = malloc(3*(size_t)m->nt*sizeof *grouped);
        if (!grouped) { status = MK_MMEAS_MEMORY; goto done; }
        for (int t = 0; t < m->nt; ++t) ++shell[part[t]].nt;
        int start = 0;
        for (int i = 0; i < nc; ++i) {
            shell[i].start = start; start += shell[i].nt; shell[i].nt = 0;
        }
        for (int t = 0; t < m->nt; ++t) {
            mk_mmeas_shell_ *s = &shell[part[t]];
            memcpy(grouped+3*(s->start+s->nt++), T+3*t, 3*sizeof *T);
        }
        T = grouped;
    } else shell[0].nt = m->nt;

    const double *anchor = m->V+3*T[0];
    mk_mmeas_properties r = {0};
    mk_mmeas_mass_sum_ area = {0};
    for (int i = 0; i < nc; ++i) {
        status = mk_mmeas_shell_moments_(m->V, T+3*shell[i].start, &shell[i], anchor, &area);
        if (status != MK_MMEAS_OK) goto done;
    }
    int sign;
    status = mk_mmeas_shell_sign_(m->V, T, shell, nc, &sign);
    if (status != MK_MMEAS_OK) goto done;
    if (!mk_mmeas_mass_double_(mk_mmeas_mass_value_(&area), &r.area) || r.area == 0) {
        status = MK_MMEAS_RANGE; goto done;
    }
    status = mk_mmeas_join_moments_(m->V, T, shell, nc, sign, anchor, density, &r);
    if (status == MK_MMEAS_OK) *out = r;
done:
    free(part); free(grouped); free(shell);
    return status;
}

#include "mk_lod.h"  /* the convex target-triangle witness */

typedef struct { double distance, point[3]; int triangle; } mk_mmeas_hit;
typedef struct { double hausdorff_lower, hausdorff_upper, mean, rms; } mk_mmeas_distance;

typedef struct {
    mk_mmeas_mesh m[2];
    double *v[2], origin[3];
    int exponent;
} mk_mmeas_frame_;

static inline void mk_mmeas_frame_free_(mk_mmeas_frame_ *f)
{
    free(f->v[0]);
    free(f->v[1]);
}

/* Surface comparison uses the union of the two surfaces. For a vertex map
   only the target sets the frame, so another query cannot reduce the
   precision of its tree or winding moments. The origin on each axis is
   the point of the corresponding interval nearest zero. */
static inline mk_mmeas_status mk_mmeas_frame_make_(const mk_mmeas_mesh *a, const mk_mmeas_mesh *b,
                                                   int all_a, mk_mmeas_frame_ *f)
{
    const mk_mmeas_mesh *source[2] = {a,b};
    double lo[3] = {DBL_MAX,DBL_MAX,DBL_MAX}, hi[3] = {-DBL_MAX,-DBL_MAX,-DBL_MAX};
    for (int j = 0; j < 2; ++j) {
        mk_mmeas_status rc = mk_mmeas_validate_(source[j]);
        if (rc != MK_MMEAS_OK) return rc;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3459)
        if (j == 0 && all_a) continue;
#endif
        int all = j == 0 && all_a;
        int count = all ? source[j]->nv : 3*source[j]->nt;
        for (int i = 0; i < count; ++i) for (int k = 0; k < 3; ++k) {
            int v = all ? i : source[j]->T[i];
            double x = source[j]->V[3*v+k];
            lo[k] = fmin(lo[k],x);
            hi[k] = fmax(hi[k],x);
        }
    }
    long double width = 0;
    for (int k = 0; k < 3; ++k) {
        f->origin[k] = fmax(lo[k],fmin(0,hi[k]));
        width = fmaxl(width,(long double)hi[k] - (long double)lo[k]);
    }
    if (!(width > 0) || !isfinite(width)) return MK_MMEAS_RANGE;
    (void)frexpl(width,&f->exponent);
    for (int j = 0; j < 2; ++j) {
        const mk_mmeas_mesh *s = source[j];
        f->v[j] = malloc(3*(size_t)s->nv*sizeof(double));
        if (!f->v[j]) return MK_MMEAS_MEMORY;
        int all = j == 0 && all_a;
        int count = all ? s->nv : 3*s->nt;
        for (int i = 0; i < count; ++i) {
            int v = all ? i : s->T[i];
            for (int k = 0; k < 3; ++k) {
                long double x = scalbnl((long double)s->V[3*v+k] - (long double)f->origin[k],-f->exponent);
                /* At this separation a whole target width can fit in one
                   query-coordinate ulp. A closest face cannot be resolved. */
                if (all && fabsl(x) >= 1.0L/(long double)DBL_EPSILON) return MK_MMEAS_RANGE;
                f->v[j][3*v+k] = (double)x;
            }
        }
        f->m[j] = (mk_mmeas_mesh){s->nv,s->nt,f->v[j],s->T};
    }
    return MK_MMEAS_OK;
}

/* U(x) interpolates the three nonnegative corner distances to witnesses on
   one target triangle. Interpolating the witnesses stays in that triangle;
   the triangle inequality then puts d(x,B) below U(x) throughout the tile.
   For any unit n, n.x - max_y(n.y) is a lower bound on d(x,Y). Both this
   plane and U are affine, so their largest gap occurs at a tile corner. */
static inline double mk_mmeas_plane_gap_(const double *const p[3], const double u[3],
                                         const double center[3], const double near[3],
                                         const mk_aabb *box, const double *const face[3], double umax)
{
    double n[3];
    for (int k = 0; k < 3; ++k) n[k] = center[k]-near[k];
    double scale = fmax(fabs(n[0]),fmax(fabs(n[1]),fabs(n[2])));
    if (!(scale > 0)) return umax;
    for (int k = 0; k < 3; ++k) n[k] /= scale;
    double length = hypot(hypot(n[0],n[1]),n[2]);
    for (int k = 0; k < 3; ++k) n[k] /= length;
    double support = -DBL_MAX;
    if (box) {
        support = 0;
        for (int k = 0; k < 3; ++k) support += n[k]*(n[k] >= 0 ? box->hi[k] : box->lo[k]);
    } else for (int j = 0; j < 3; ++j)
        support = fmax(support,n[0]*face[j][0] + n[1]*face[j][1] + n[2]*face[j][2]);
    double gap = 0;
    for (int j = 0; j < 3; ++j) {
        double projection = n[0]*p[j][0] + n[1]*p[j][1] + n[2]*p[j][2];
        gap = fmax(gap,u[j]-(projection-support));
    }
    if (!box) {
        /* Near an oblique face the proposed direction turns by up to
           roundoff/distance, which moves the support by that angle times the
           face width. Directions built from the face alone do not depend on
           the distance: its normal (a foot inside), e x ((x-a) x e) for each
           edge (a foot on that edge: exactly orthogonal to the edge whatever
           the rounding of the inner product) and x-v for each vertex. */
        for (int c = 0; c < 7 && gap > 0; ++c) {
            double m[3];
            if (c == 0) {
                double e[3], f[3];
                for (int k = 0; k < 3; ++k) { e[k] = face[1][k]-face[0][k]; f[k] = face[2][k]-face[0][k]; }
                m[0] = e[1]*f[2]-e[2]*f[1]; m[1] = e[2]*f[0]-e[0]*f[2]; m[2] = e[0]*f[1]-e[1]*f[0];
            } else if (c < 4) {
                const double *a = face[c-1], *b = face[c%3];
                double e[3], w[3], q[3];
                for (int k = 0; k < 3; ++k) { e[k] = b[k]-a[k]; w[k] = center[k]-a[k]; }
                q[0] = w[1]*e[2]-w[2]*e[1]; q[1] = w[2]*e[0]-w[0]*e[2]; q[2] = w[0]*e[1]-w[1]*e[0];
                m[0] = e[1]*q[2]-e[2]*q[1]; m[1] = e[2]*q[0]-e[0]*q[2]; m[2] = e[0]*q[1]-e[1]*q[0];
            } else for (int k = 0; k < 3; ++k) m[k] = center[k]-face[c-4][k];
            double ms = fmax(fabs(m[0]),fmax(fabs(m[1]),fabs(m[2])));
            if (!(ms > 0) || !isfinite(ms)) continue;
            for (int k = 0; k < 3; ++k) m[k] /= ms;
            double ml = hypot(hypot(m[0],m[1]),m[2]);
            for (int k = 0; k < 3; ++k) m[k] /= ml;
            if (c == 0 && m[0]*(center[0]-face[0][0]) + m[1]*(center[1]-face[0][1]) + m[2]*(center[2]-face[0][2]) < 0)
                for (int k = 0; k < 3; ++k) m[k] = -m[k];
            double plane = 0;
            for (int j = 0; j < 3; ++j) {
                double lowest = DBL_MAX;
                for (int i = 0; i < 3; ++i)
                    lowest = fmin(lowest,m[0]*(p[j][0]-face[i][0]) + m[1]*(p[j][1]-face[i][1]) + m[2]*(p[j][2]-face[i][2]));
                plane = fmax(plane,u[j]-lowest);
            }
            gap = fmin(gap,plane);
        }
    }
    return fmin(gap,umax); /* d(x,Y) >= 0 is another lower bound */
}

/* Certify U(x) - gap <= d(x,B) against EVERY target triangle. A support
   plane for a bounding box covers all faces of that subtree at once.
   The nearest-point computation only proposes a normal; a poor proposal
   loosens the bound and cannot invalidate a supporting plane. */
static inline double mk_mmeas_gap_(const mk_bvh *tree, const double *const p[3],
                                   const double u[3], const double center[3], double allowed)
{
    double umax = fmax(u[0],fmax(u[1],u[2])), worst = 0;
    if (umax <= allowed) return umax;
    int stack[MK_BVH_STACK], sp = 0;
    stack[sp++] = 0;
    while (sp) {
        const mk_bvh_node *node = &tree->node[stack[--sp]];
        const mk_aabb *box = &node->box;
        double q[3];
        for (int k = 0; k < 3; ++k) q[k] = fmin(box->hi[k],fmax(box->lo[k],center[k]));
        double gap = mk_mmeas_plane_gap_(p,u,center,q,box,NULL,umax);
        if (gap <= allowed) {
            worst = fmax(worst,gap);
        } else if (node->count) {
            for (int j = 0; j < node->count; ++j) {
                int t = tree->tri[node->first+j];
                const double *v[3] = {mk_bvh_v_(tree,t,0),mk_bvh_v_(tree,t,1),mk_bvh_v_(tree,t,2)};
                double w[3];
                (void)mk_closest_pt_tri(center,v[0],v[1],v[2],w,q);
                gap = mk_mmeas_plane_gap_(p,u,center,q,NULL,v,umax);
                if (gap > allowed) return gap;
                worst = fmax(worst,gap);
            }
        } else {
            stack[sp++] = node->first;
            stack[sp++] = node->first+1;
        }
    }
    return worst;
}

/* Dot of two endpoint differences, including the tails outside the leading
   long double. The kit's product and addition residuals preserve the small
   tangential part of a large nearly normal displacement. */
static inline long double mk_mmeas_edge_dot_(const long double a[3], const long double *at,
                                             const long double b[3], const long double *bt)
{
    long double d = mk_seg_dot_(a,b);
    if (at) d += mk_seg_dot_(at,b);
    if (bt) d += mk_seg_dot_(a,bt);
    if (at && bt) d += mk_seg_dot_(at,bt);
    return d;
}

/* At the closest point q, (p-q).d <= 0 for every unit direction d in the
   triangle's tangent cone. The largest positive violation bounds the foot
   error in length: take d towards the true projection and use its optimality.
   Check the three possible active sets using physical edge differences. */
static inline int mk_mmeas_foot_(const mk_mmeas_mesh *b, int t, const double *physical,
                                 long double bary[3])
{
    const int *ids = b->T+3*t;
    long double x[3][3], pt[3];
    for (int k = 0; k < 3; ++k) {
        pt[k] = (long double)physical[k];
        for (int j = 0; j < 3; ++j) x[j][k] = (long double)b->V[3*ids[j]+k];
    }
    for (int i = 0; i < 3; ++i) {
        int j = (i+1)%3, k = (i+2)%3;
        long double e[3], et[3], f[3], ft[3], a[3], at[3], normal[3];
        const long double *el = mk_seg_sub_(x[j],x[i],e,et);
        const long double *fl = mk_seg_sub_(x[k],x[i],f,ft);
        const long double *al = mk_seg_sub_(pt,x[i],a,at);
        mk_seg_cross_(e,el,f,fl,normal);
        long double det = mk_seg_dot_(normal,normal);
        long double ee = mk_mmeas_edge_dot_(e,el,e,el), ff = mk_mmeas_edge_dot_(f,fl,f,fl);
        long double ef = mk_mmeas_edge_dot_(e,el,f,fl);
        long double h = mk_mmeas_edge_dot_(a,al,e,el), g = mk_mmeas_edge_dot_(a,al,f,fl);
        if (!(det > 0 && ee > 0 && ff > 0) || !isfinite(det)) return -1;
        long double area = sqrtl(det), le = sqrtl(ee), lf = sqrtl(ff);
        long double tol = 128*(long double)DBL_EPSILON*fmaxl(le,lf);
        if (i == 0) {
            long double y = mk_seg_det_(h,ff,g,ef)/det, z = mk_seg_det_(g,ee,h,ef)/det;
            if (y >= 0 && z >= 0 && y+z <= 1) {
                long double re = fmal(-y,ee,fmal(-z,ef,h)), rf = fmal(-y,ef,fmal(-z,ff,g));
                /* |tangential residual| <= (|re| |f| + |rf| |e|)/|e x f|. */
                if (fabsl(re)*lf+fabsl(rf)*le <= tol*area) {
                    bary[i] = 1-y-z; bary[j] = y; bary[k] = z;
                    return 0;
                }
            }
        }
        /* At vertex i, the unit edge generators form angle theta; every
           nonnegative combination has length >= sin(theta)/2 times its
           coefficients' sum. Negative directional derivatives need no margin. */
        if (fmaxl(h/le,g/lf) <= tol*(area/(le*lf))/2) {
            bary[i] = 1; bary[j] = 0; bary[k] = 0;
            return 0;
        }
        mk_seg_par_ par = mk_seg_project_(pt,x[i],x[j],e,el,NULL,1,ee);
        if (par.f == 0) continue;
        long double y = par.end ? 1-par.f : par.f;
        long double re = fmal(-y,ee,h), rf = fmal(-y,ef,g);
        /* On an edge only the positive inward component is feasible.
           Its numerator is rf - re*(e.f)/(e.e), its divisor the altitude. */
        long double inward = fmal(-re,ef/ee,rf)*le/area;
        if (fabsl(re)/le+fmaxl(0,inward) <= tol) {
            bary[i] = par.end ? par.f : 1-par.f; bary[j] = y; bary[k] = 0;
            return 0;
        }
    }
    return -1;
}

/* Anchor at the largest barycentric weight so exact vertex hits keep that
   vertex even if the opposite endpoint has a much larger absolute coordinate. */
static inline int mk_mmeas_hit_point_(const mk_mmeas_mesh *b, int t, const double *physical,
                                      long double point[3])
{
    long double bary[3];
    if (mk_mmeas_foot_(b,t,physical,bary)) return -1;
    int anchor = bary[1] > bary[0] ? 1 : 0;
    if (bary[2] > bary[anchor]) anchor = 2;
    int j = (anchor+1)%3, l = (anchor+2)%3;
    const int *ix = b->T+3*t;
    for (int k = 0; k < 3; ++k) {
        long double base = (long double)b->V[3*ix[anchor]+k];
        point[k] = base + bary[j]*((long double)b->V[3*ix[j]+k]-base)
                        + bary[l]*((long double)b->V[3*ix[l]+k]-base);
    }
    return 0;
}

/* Squared distances to distinct feet can round equal when p is far above
   a mesh. Recheck candidates in the seed's query box in physical input
   coordinates: |q-p|² - |s-p|² = (q-s).((q-p)+(s-p)). For a tie the
   original face index decides, as it does in the nearest-point tree. */
static inline int mk_mmeas_hit_ties_(const mk_bvh *tree, const mk_mmeas_mesh *b, const double *p,
                                      const double *physical, int exponent, int *face,
                                      int *candidates, long double keep[3])
{
    int seed = *face;
    if (mk_mmeas_hit_point_(b,seed,physical,keep)) return -1;
    if (b->nt == 1) return 0;
    long double r[3];
    for (int k = 0; k < 3; ++k) r[k] = (long double)physical[k]-keep[k];
    if (r[0] == 0 && r[1] == 0 && r[2] == 0) return 0;
    double radius = (double)scalbnl(hypotl(hypotl(r[0],r[1]),r[2]),-exponent);
    double pad = 32*DBL_EPSILON*(1+radius);
    double limit = (radius+pad)*(radius+pad);
    mk_aabb box;
    for (int k = 0; k < 3; ++k) {
        box.lo[k] = p[k]-(radius+pad);
        box.hi[k] = p[k]+(radius+pad);
    }
    int count = mk_bvh_box(tree,&box,candidates,b->nt);
    for (int j = 0; j < count; ++j) {
        int t = candidates[j];
        if (t == seed) continue;
        long double q[3], difference[3], sum[3];
        mk_aabb bounds;
        mk_tri_box_(tree->V,tree->T,t,&bounds);
        if (mk_aabb_dist2(&bounds,p) > limit) continue;
        if (mk_mmeas_hit_point_(b,t,physical,q)) return -1;
        for (int k = 0; k < 3; ++k) {
            difference[k] = q[k]-keep[k];
            sum[k] = (q[k]-(long double)physical[k]) + (keep[k]-(long double)physical[k]);
        }
        long double delta = mk_seg_dot_(difference,sum);
        if (delta < 0 || (delta == 0 && t < *face)) {
            memcpy(keep,q,3*sizeof *keep);
            *face = t;
        }
    }
    return 0;
}

/* For every vertex of a, including isolated ones, report the closest point
   and the original zero-based face index in b (ties as in mk_bvh_nearest).
   Closed oriented b gives negative distances inside (either overall winding);
   open b gives unsigned distances. A non-manifold or misoriented b is refused.
   A query with a scaled coordinate of magnitude >= 1/DBL_EPSILON in the
   target's width-one frame gives MK_MMEAS_RANGE. An unresolved nearest
   witness gives MK_MMEAS_LIMIT. hits[a->nv] and signed_target must be writable and disjoint from each other
   and the input arrays. On failure both retain their original contents. */
static inline mk_mmeas_status mk_mmeas_vertices(const mk_mmeas_mesh *a, const mk_mmeas_mesh *b,
                                                mk_mmeas_hit *hits, int *signed_target)
{
    if (!hits || !signed_target) return MK_MMEAS_INPUT;
#if defined(MK_MUTATE) && MK_MUTATE == 3458
    hits[0].triangle = -1; /* published before validating the target */
#endif
    mk_mmeas_frame_ f = {0};
    mk_bvh tree = {0};
    mk_wind wind = {0};
    double *d = NULL, *q = NULL;
    int *tri = NULL, *inside = NULL, *candidates = NULL;
    mk_mmeas_status rc = mk_mmeas_frame_make_(a,b,1,&f);
    if (rc != MK_MMEAS_OK) goto done;
    /* Distances below the frame ulp can still be recovered in the original
       units, unless the coordinate conversion collapses an entire face. */
    for (int t = 0; t < b->nt; ++t) {
        const int *ix = b->T+3*t;
        if (mk_mmeas_face_(f.v[1]+3*ix[0],f.v[1]+3*ix[1],f.v[1]+3*ix[2]) != MK_MMEAS_OK) {
            rc = MK_MMEAS_RANGE;
            goto done;
        }
    }
    rc = mk_mmeas_topology_(b);
    if (rc != MK_MMEAS_OK && rc != MK_MMEAS_OPEN) goto done;
    int closed = rc == MK_MMEAS_OK;
    size_t n = (size_t)a->nv;
    rc = MK_MMEAS_MEMORY;
    if (mk_bvh_build(&tree,f.v[1],b->T,b->nt)) goto done;
    d = malloc(n*sizeof *d);
    q = malloc(3*n*sizeof *q);
    tri = malloc(n*sizeof *tri);
    candidates = malloc((size_t)b->nt*sizeof *candidates);
    if (!d || !q || !tri || !candidates) goto done;
    if (closed) {
        inside = malloc(n*sizeof *inside);
        if (!inside || mk_wind_build(&wind,&tree)) goto done;
        mk_wind_inside_many(&wind,f.v[0],a->nv,inside);
    }
    mk_bvh_nearest_many(&tree,f.v[0],a->nv,DBL_MAX,d,tri,NULL);
    rc = MK_MMEAS_RANGE;
    for (size_t i = 0; i < n; ++i) {
        if (tri[i] < 0 || !(d[i] >= 0) || !isfinite(d[i])) goto done;
        const double *p = f.v[0] + 3*i, *point[3] = {p,p,p};
        long double keep[3], delta[3];
        if (mk_mmeas_hit_ties_(&tree,b,p,a->V+3*i,f.exponent,&tri[i],candidates,keep)) {
            rc = MK_MMEAS_LIMIT;
            goto done;
        }
        for (int k = 0; k < 3; ++k) {
            q[3*i+k] = (double)keep[k];
            delta[k] = (long double)a->V[3*i+k]-keep[k];
            if (!isfinite(q[3*i+k])) goto done;
        }
        long double dist = hypotl(hypotl(delta[0],delta[1]),delta[2]);
        d[i] = (double)dist;
        if (!isfinite(d[i])) goto done;
        /* A sliver can give poor nearest coordinates. Check the published
           witness against target supports in the common frame. */
        double u0 = (double)scalbnl(dist,-f.exponent), u[3] = {u0,u0,u0};
        double support_pad = 128*DBL_EPSILON*(1+u0);
        if (mk_mmeas_gap_(&tree,point,u,p,support_pad) > support_pad) {
            rc = MK_MMEAS_LIMIT;
            goto done;
        }
#if !(defined(MK_MUTATE) && MK_MUTATE == 3444)
        if (d[i] > 0 && closed && inside[i]) d[i] = -d[i];
#endif
    }
    for (size_t i = 0; i < n; ++i) {
        memset(&hits[i],0,sizeof hits[i]); /* includes struct padding */
        hits[i].distance = d[i];
        memcpy(hits[i].point,q+3*i,sizeof hits[i].point);
        hits[i].triangle = tri[i];
#if defined(MK_MUTATE) && MK_MUTATE == 3445
        hits[i].triangle = 0;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3446
        memcpy(hits[i].point,f.v[0]+3*i,sizeof hits[i].point);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3456
        if (i >= MK_GEOM_QBLK) hits[i].distance = 0;
#endif
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3447
    closed = 1;
#endif
    *signed_target = closed;
    rc = MK_MMEAS_OK;
done:
    free(candidates); free(inside); free(tri); free(q); free(d);
    mk_wind_free(&wind);
    mk_bvh_free(&tree);
    mk_mmeas_frame_free_(&f);
    return rc;
}

typedef struct {
    long double area, first, second;
    double lo, hi;
} mk_mmeas_integrals_;

/* Arclengths are in the normalized frame. The padding bounds frame rounding,
   normalized dot products and norms, clamped convex witnesses, and at most
   one midpoint rounding per level on the path back to the original tile. */
static inline mk_mmeas_status mk_mmeas_tile_(const mk_bvh *tree, const double *const p[3],
                                             long double area, double tol, size_t *left,
                                             int depth, mk_mmeas_integrals_ *s)
{
    if (!*left) {
#if defined(MK_MUTATE) && MK_MUTATE == 3454
        return MK_MMEAS_RANGE;
#else
        return MK_MMEAS_LIMIT;
#endif
    }
    --*left;
    double pad = (48.0 + 4.0*depth)*DBL_EPSILON, allowed = tol-2*pad;
    if (!(allowed > 0)) return MK_MMEAS_LIMIT;
    double center[3], q[3], u[3];
    for (int k = 0; k < 3; ++k) center[k] = (p[0][k]+p[1][k]+p[2][k])/3;
    int t;
    (void)mk_bvh_nearest(tree,center,DBL_MAX,&t,q);
    if (t < 0) return MK_MMEAS_RANGE;
    const double *v[3] = {mk_bvh_v_(tree,t,0),mk_bvh_v_(tree,t,1),mk_bvh_v_(tree,t,2)};
    for (int i = 0; i < 3; ++i) {
        u[i] = sqrt(mk_lod_witness_(p[i],v[0],v[1],v[2]));
#if defined(MK_MUTATE) && MK_MUTATE == 3448
        u[i] = sqrt(mk_bvh_nearest(tree,p[i],DBL_MAX,&t,q)); /* different target faces */
#endif
        if (!isfinite(u[i])) return MK_MMEAS_RANGE;
    }
    double gap = mk_mmeas_gap_(tree,p,u,center,allowed);
#if defined(MK_MUTATE) && MK_MUTATE == 3449
    gap = 0; /* trust the chosen target face without bounding the other faces */
#endif
    if (gap <= allowed) {
        double top = fmax(u[0],fmax(u[1],u[2]));
        s->lo = fmax(s->lo,top-gap-pad);
        s->hi = fmax(s->hi,top+pad);
        long double x = (long double)u[0], y = (long double)u[1], z = (long double)u[2];
        long double mean = (x+y+z)/3;
        long double square = (x*x+y*y+z*z+x*y+y*z+z*x)/6;
#if defined(MK_MUTATE) && MK_MUTATE == 3453
        square = mean*mean;
#endif
        s->area += area;
        s->first += area*mean;
        s->second += area*square;
        return MK_MMEAS_OK;
    }
    /* Beyond binary64 significand depth the padding dominates the diameter. */
    if (depth >= DBL_MANT_DIG) return MK_MMEAS_LIMIT;
    double mid[3][3];
    for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k)
        mid[i][k] = 0.5*(p[i][k] + p[(i+1)%3][k]);
    const double *children[4][3] = {
        {p[0],mid[0],mid[2]}, {mid[0],p[1],mid[1]}, {mid[2],mid[1],p[2]}, {mid[0],mid[1],mid[2]}
    };
    for (int j = 0; j < 4; ++j) {
        mk_mmeas_status rc = mk_mmeas_tile_(tree,children[j],area/4,tol,left,depth+1,s);
        if (rc != MK_MMEAS_OK) return rc;
    }
    return MK_MMEAS_OK;
}

/* Use original edge differences for area: small triangles retain their
   weights even when far from the common frame origin. Twice the area
   suffices since each integral is divided by total area. */
static inline long double mk_mmeas_twice_area_(const mk_mmeas_mesh *m, int t, int exponent)
{
    const double *v[3];
    for (int i = 0; i < 3; ++i) v[i] = m->V+3*m->T[3*t+i];
    long double a[3][3], e[3], et[3], h[3], ht[3], normal[3];
    for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k)
        a[i][k] = scalbnl((long double)v[i][k],-exponent);
    const long double *etail = mk_seg_sub_(a[1],a[0],e,et);
    const long double *htail = mk_seg_sub_(a[2],a[0],h,ht);
    mk_seg_cross_(e,etail,h,htail,normal);
    return hypotl(hypotl(normal[0],normal[1]),normal[2]);
}

static inline mk_mmeas_status mk_mmeas_pass_(const mk_mmeas_frame_ *f, int direction,
                                              const mk_mmeas_mesh *original, double tol,
                                              size_t cells, mk_mmeas_integrals_ *s)
{
    const mk_mmeas_mesh *a = &f->m[direction], *b = &f->m[1-direction];
    mk_bvh tree = {0};
    if (mk_bvh_build(&tree,b->V,b->T,b->nt)) return MK_MMEAS_MEMORY;
    mk_mmeas_status rc = MK_MMEAS_OK;
    for (int t = 0; t < a->nt; ++t) {
        const double *p[3] = {a->V+3*a->T[3*t],a->V+3*a->T[3*t+1],a->V+3*a->T[3*t+2]};
        long double area = mk_mmeas_twice_area_(original,t,f->exponent);
        if (!(area > 0) || !isfinite(area)) { rc = MK_MMEAS_RANGE; break; }
#if defined(MK_MUTATE) && MK_MUTATE == 3452
        area = 1;
#endif
        rc = mk_mmeas_tile_(&tree,p,area,tol,&cells,0,s);
        if (rc != MK_MMEAS_OK) break;
    }
    mk_bvh_free(&tree);
    return rc;
}

static inline mk_mmeas_status mk_mmeas_compare_(const mk_mmeas_mesh *a, const mk_mmeas_mesh *b,
                                                double tol, size_t max_cells, int both,
                                                mk_mmeas_distance *out)
{
    if (!out || !(tol > 0) || !isfinite(tol) || !max_cells) return MK_MMEAS_INPUT;
#if defined(MK_MUTATE) && MK_MUTATE == 3455
    memset(out,0,sizeof *out); /* partial public update */
#endif
    mk_mmeas_frame_ f = {0};
#if defined(MK_MUTATE) && MK_MUTATE == 3459
    mk_mmeas_status rc = mk_mmeas_frame_make_(a,b,1,&f); /* include isolated source points */
#else
    mk_mmeas_status rc = mk_mmeas_frame_make_(a,b,0,&f);
#endif
    mk_mmeas_integrals_ s = {0}, r = {0};
    if (rc != MK_MMEAS_OK) goto done;
    double scaled = scalbn(tol,-f.exponent);
    rc = mk_mmeas_pass_(&f,0,a,scaled,max_cells,&s);
    if (rc != MK_MMEAS_OK) goto done;
    if (both) {
        rc = mk_mmeas_pass_(&f,1,b,scaled,max_cells,&r);
        if (rc != MK_MMEAS_OK) goto done;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3450)
        s.lo = fmax(s.lo,r.lo);
        s.hi = fmax(s.hi,r.hi);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3451
        s.first = s.first/s.area + r.first/r.area;
        s.second = s.second/s.area + r.second/r.area;
        s.area = 2;
#else
        s.first += r.first;
        s.second += r.second;
        s.area += r.area;
#endif
    }
    mk_mmeas_distance result;
    result.hausdorff_lower = nextafter(scalbn(s.lo,f.exponent),0);
    result.hausdorff_upper = nextafter(scalbn(s.hi,f.exponent),HUGE_VAL);
    result.mean = (double)scalbnl(s.first/s.area,f.exponent);
    result.rms = (double)scalbnl(sqrtl(s.second/s.area),f.exponent);
#if defined(MK_MUTATE) && MK_MUTATE == 3457
    result.mean = (double)(s.first/s.area);
#endif
    if (!isfinite(result.hausdorff_upper) || !isfinite(result.mean) || !isfinite(result.rms)) {
        rc = MK_MMEAS_RANGE;
        goto done;
    }
    if ((long double)result.hausdorff_upper - (long double)result.hausdorff_lower > (long double)tol) {
        rc = MK_MMEAS_LIMIT;
        goto done;
    }
    *out = result;
done:
    mk_mmeas_frame_free_(&f);
    return rc;
}

/* Enclose the directed surface Hausdorff distance to absolute width tol in
   input length units. The area mean and RMS use the piecewise affine distance
   field certified on the same tiles, each within tol (plus integral summation
   roundoff). All three cover face interiors. max_cells counts visited source
   triangles, including the original faces, per direction. Lack of budget or
   tolerance below floating-point resolution returns MK_MMEAS_LIMIT. */
static inline mk_mmeas_status mk_mmeas_directed(const mk_mmeas_mesh *a, const mk_mmeas_mesh *b,
                                                double tol, size_t max_cells, mk_mmeas_distance *out)
{
    return mk_mmeas_compare_(a,b,tol,max_cells,0,out);
}

/* Maximum of the two directed Hausdorff intervals. Mean and RMS integrate
   over both surfaces and divide by their combined area. */
static inline mk_mmeas_status mk_mmeas_symmetric(const mk_mmeas_mesh *a, const mk_mmeas_mesh *b,
                                                 double tol, size_t max_cells, mk_mmeas_distance *out)
{
    return mk_mmeas_compare_(a,b,tol,max_cells,1,out);
}

#endif
