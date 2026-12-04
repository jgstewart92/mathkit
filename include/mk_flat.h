/* mathkit: flatten a triangulated disk. xyz[3*nv] and tri[3*nf] use zero-based vertex indices.
   mk_flatten returns a map in the units of xyz, or a status described by mk_flat_reason. Initialize the
   output to {0}. Success replaces it, failure leaves it untouched. Release it with mk_flat_free.
   LSCM minimizes the area-weighted squared Cauchy-Riemann residual with two distinct points pinned.
   Specify both vertex indices and both desired planar positions, or leave pin = {-1,-1}: two vertices
   roughly half a boundary apart set the frame, and the sum of the flat boundary lengths sets the scale
   to that of the original rim. arap_steps > 0 then fits proper rotations to the triangles and solves
   for their common vertices, up to that many times. Prescribed pins stay fixed. The automatic mode
   keeps only the origin fixed during ARAP, so the best rigid fit is free to change the scale.
   uv[2*nv] is interleaved. area_ratio[nf] is signed flat / original area in the orientation of the
   first face, angle_error[nf] is the largest absolute corner-angle change in radians. The directed
   boundary[nb] omits its repeated endpoint; stretch[i] is flat / original length to the next vertex,
   including the closing edge. Energies are in squared length units. lscm_energy is measured at the
   LSCM solution. arap_energy uses the closest proper rotation on each face of the delivered map.
   A positive area ratio on every face does not test global overlap. No cuts or darts are inserted.
   See Lévy et al. (2002), sections 2.3-2.5, and Liu et al. (2008), sections 4.1-4.5. */
#ifndef MK_FLAT_H
#define MK_FLAT_H
#include "mk_band.h"
#include "mk_fem.h"
#include "mk_flat_topo.h"
#include <float.h>

typedef struct { int arap_steps, pin[2]; double pin_uv[4]; } mk_flat_opts;
typedef struct {
    double *uv, *area_ratio, *angle_error, *stretch;
    int *boundary, nb, iterations;
    double lscm_energy, arap_energy;
} mk_flat_map;

static inline mk_flat_opts mk_flat_defaults(void) { return (mk_flat_opts){0, {-1,-1}, {0,0,0,0}}; }
static inline void mk_flat_free(mk_flat_map *m)
{
    if (!m) return;
    free(m->uv); free(m->area_ratio); free(m->angle_error); free(m->stretch); free(m->boundary);
    *m = (mk_flat_map){0};
}

typedef struct { double base, along, height, area; } mk_flat_face_;
typedef struct { double ux, uy, vx, vy; } mk_flat_j_;

static inline int mk_flat_frames_(const double *xyz, int nf, const int *tri, mk_flat_face_ *face)
{
    for (int t = 0; t < nf; t++) {
        const int *v = tri + 3*t;
        const mk_v3 p = mk_fem_v_(xyz + 3L*v[0]);
        mk_v3 e[] = {mk_v3_sub(mk_fem_v_(xyz + 3L*v[1]), p), mk_v3_sub(mk_fem_v_(xyz + 3L*v[2]), p)};
        const int s = mk_fem_scale_(e, 2);
        const double base = mk_v3_len(e[0]), cross = mk_v3_len(mk_v3_cross(e[0], e[1]));
        if (!isfinite(cross) || !isfinite(base)) return MK_FLAT_RANGE;
        if (cross == 0 || base == 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 3542
            return MK_FLAT_ARGUMENT; /* lose the geometric reason */
#else
            return MK_FLAT_DEGENERATE;
#endif
        }
        face[t] = (mk_flat_face_){scalbn(base, s), scalbn(mk_v3_dot(e[0], e[1]) / base, s),
                                  scalbn(cross / base, s), scalbn(0.5 * cross, 2*s)};
#if defined(MK_MUTATE) && MK_MUTATE == 3544
        face[t].height = fabs(e[1].y); /* measure height on a fixed spatial axis */
#endif
        if (!(face[t].height > 0 && face[t].area > 0) || !isfinite(face[t].area) ||
            !isfinite(face[t].along) || !isfinite(face[t].height) || !isfinite(face[t].base)) return MK_FLAT_RANGE;
    }
    return MK_FLAT_OK;
}

/* Across a shared side, express the new corner in that side's oriented frame. The two indexed sides
   of a cut stay independent even when their original coordinates coincide. Cycles are checked below. */
static inline void mk_flat_develop_(int nv, int nf, const mk_flat_topo_ *top, const mk_flat_face_ *face, double *uv)
{
    for (int i = 0; i < 2*nv; i++) uv[i] = (double)NAN;
    const int *v = top->tri;
    uv[2*v[0]] = 0; uv[2*v[0]+1] = 0;
    uv[2*v[1]] = face[0].base; uv[2*v[1]+1] = 0;
    uv[2*v[2]] = face[0].along; uv[2*v[2]+1] = face[0].height;
    for (int m = 1; m < nf; m++) {
        const int t = top->order[m];
        v = top->tri + 3*t;
        int k = 0;
        while (k < 3 && !isnan(uv[2*v[k]])) k++;
        if (k == 3) continue;
        const int a = (k+1)%3, b = (k+2)%3;
        const double x[] = {0, face[t].base, face[t].along}, y[] = {0, 0, face[t].height};
        const double ex = x[b]-x[a], ey = y[b]-y[a], el = hypot(ex, ey);
        const double dx = uv[2*v[b]]-uv[2*v[a]], dy = uv[2*v[b]+1]-uv[2*v[a]+1], dl = hypot(dx,dy);
        double c = 1, s = 0;
        if (dl > 0) {
            c = (dx/dl)*(ex/el) + (dy/dl)*(ey/el);
            s = (dy/dl)*(ex/el) - (dx/dl)*(ey/el);
        }
        const double px = x[k]-x[a], py = y[k]-y[a];
        uv[2*v[k]] = uv[2*v[a]] + (c*px - s*py);
        uv[2*v[k]+1] = uv[2*v[a]+1] + (s*px + c*py);
    }
}

static inline mk_flat_j_ mk_flat_jac_(const mk_flat_face_ *f, const int *v, const double *uv)
{
    const double *a = uv + 2*v[0], *b = uv + 2*v[1], *c = uv + 2*v[2];
    const double ux = (b[0]-a[0])/f->base, vx = (b[1]-a[1])/f->base;
    return (mk_flat_j_){ux, ((c[0]-a[0])-f->along*ux)/f->height,
                        vx, ((c[1]-a[1])-f->along*vx)/f->height};
}

/* A triangle is rigid to coordinate roundoff if its two columns form a positively oriented
   orthonormal pair. The cap prevents a very thin face accepting a macroscopic strain. */
static inline int mk_flat_rigid_(int nf, const int *tri, const mk_flat_face_ *face, const double *uv)
{
    for (int t = 0; t < nf; t++) {
        const int *v = tri + 3*t;
        const mk_flat_j_ j = mk_flat_jac_(face+t, v, uv);
        const double place = fmax(fabs(uv[2*v[0]]), fabs(uv[2*v[0]+1]));
        /* MADE UP roundoff allowance for accumulation along the unfolding tree. */
        const double tol = fmin(1e-10, 128*DBL_EPSILON*(1 + (place + fabs(face[t].along) + face[t].base) /
                                                                fmin(face[t].base, face[t].height)));
        if (!(fabs(j.uy+j.vx) <= tol && fabs(j.vy-j.ux) <= tol && fabs(j.ux*j.ux+j.vx*j.vx-1) <= tol)) return 0;
    }
    return 1;
}

static inline double mk_flat_edge3_(const double *xyz, int a, int b)
{
    return mk_v3_dist(mk_fem_v_(xyz+3L*a), mk_fem_v_(xyz+3L*b));
}
static inline double mk_flat_edge2_(const double *uv, int a, int b)
{
    return hypot(uv[2*a]-uv[2*b], uv[2*a+1]-uv[2*b+1]);
}

/* Use a local origin throughout the solves. The caller's translation and rotation are applied once. */
static inline int mk_flat_axis_(int nv, double *uv, int a, int b, double length)
{
    const double x0 = uv[2*a], y0 = uv[2*a+1], dx = uv[2*b]-x0, dy = uv[2*b+1]-y0, d = hypot(dx,dy);
    if (!(d > 0) || !isfinite(d) || !isfinite(length/d)) return 0;
    const double c = dx/d, s = dy/d, scale = length/d;
    for (int i = 0; i < nv; i++) {
        const double x = uv[2*i]-x0, y = uv[2*i+1]-y0;
        uv[2*i] = (c*x+s*y)*scale;
        uv[2*i+1] = (c*y-s*x)*scale;
        if (!isfinite(uv[2*i]) || !isfinite(uv[2*i+1])) return 0;
    }
    uv[2*a] = uv[2*a+1] = uv[2*b+1] = 0;
    uv[2*b] = length;
    return 1;
}

typedef struct {
    mk_csr a;
    mk_ic0_ ic;
    int have_ic, used;
    double *fixed;
    double *band, *work;
    int width;
} mk_flat_sys_;

static inline void mk_flat_sys_free_(mk_flat_sys_ *s)
{
    if (s->have_ic) mk_ic0_free_(&s->ic);
    mk_csr_free(&s->a); free(s->fixed); free(s->band); free(s->work);
    *s = (mk_flat_sys_){0};
}

/* A naturally narrow ordering needs little fill. Limit the band's storage to eight times
   the sparse values (MADE UP storage budget). A wide ordering or a failed Cholesky factor uses CG. */
static inline void mk_flat_factor_(mk_flat_sys_ *s)
{
    const mk_csr *a = &s->a;
    int width = 0;
    for (int i = 0; i < a->n; i++) {
        const int first = a->col[a->rowptr[i]];
        if (i-first > width) width = i-first;
    }
    const size_t stride = (size_t)width+1;
    const uint64_t entries = (uint64_t)a->n*stride;
    if (entries <= 8ULL*(unsigned)s->used && entries <= SIZE_MAX/sizeof(double) &&
        (size_t)a->n <= SIZE_MAX/sizeof(double)/2) {
        s->band = calloc((size_t)entries,sizeof(double));
        s->work = malloc(2*(size_t)a->n*sizeof(double));
        if (s->band && s->work) {
            for (int i = 0; i < a->n; i++)
                for (int e = a->rowptr[i]; e < a->rowptr[i+1] && a->col[e] <= i; e++) {
                    const int j = a->col[e];
                    s->band[(size_t)j*stride + (size_t)(i-j)] += a->val[e];
                }
            if (!mk_band_chol(s->band,a->n,width,a->n)) { s->width = width; return; }
        }
        free(s->band); free(s->work); s->band = s->work = NULL;
    }
    s->have_ic = !mk_ic0_build_(&s->ic,a);
}

/* Eliminate prescribed columns into the right side. Stiffness columns arrive sorted; only the
   two boundary area entries can require insertion into the row. */
static inline void mk_flat_entry_(mk_flat_sys_ *s, int row, int col, double value, int p, int q, double length)
{
    if (col/2 == p || col/2 == q) {
        if (col/2 == q && col%2 == 0) s->fixed[row] -= value*length;
        return;
    }
    if (value == 0) return;
    int i = s->used++;
    while (i > s->a.rowptr[row] && s->a.col[i-1] > col) {
        s->a.col[i] = s->a.col[i-1]; s->a.val[i] = s->a.val[i-1]; i--;
    }
    s->a.col[i] = col; s->a.val[i] = value;
}

/* E_LSCM = u' K u + v' K v - sum_rim (u_i v_j - u_j v_i). Interior oriented edges cancel.
   K is the kit's positive triangle stiffness. For ARAP only K is needed, once for each component. */
static inline int mk_flat_system_(mk_flat_sys_ *s, const mk_csr *L, const mk_flat_topo_ *top,
                                  int p, int q, double length, int conformal)
{
    const int n = L->n, nd = 2*n;
    const long cap = 2L*L->rowptr[n] + (conformal ? 4L*top->nb : 0);
    if (cap > INT_MAX) return MK_FLAT_RANGE;
    s->a.n = nd;
    s->a.rowptr = malloc(((size_t)nd+1)*sizeof(int));
    s->a.col = malloc((size_t)cap*sizeof(int));
    s->a.val = malloc((size_t)cap*sizeof(double));
    s->fixed = calloc((size_t)nd, sizeof(double));
    int *rim = conformal ? calloc((size_t)n, sizeof(int)) : NULL;
    if (!s->a.rowptr || !s->a.col || !s->a.val || !s->fixed || (conformal && !rim)) { free(rim); return MK_FLAT_MEMORY; }
    if (rim) for (int i = 0; i < top->nb; i++) rim[top->boundary[i]] = i+1;
    for (int i = 0; i < n; i++) for (int d = 0; d < 2; d++) {
        const int r = 2*i+d;
        s->a.rowptr[r] = s->used;
        if (i == p || i == q) {
            s->a.col[s->used] = r; s->a.val[s->used++] = 1;
            if (i == q && d == 0) s->fixed[r] = length;
            continue;
        }
        for (int e = L->rowptr[i]; e < L->rowptr[i+1]; e++)
            mk_flat_entry_(s, r, 2*L->col[e]+d, -L->val[e], p, q, length);
        if (rim && rim[i]) {
            const int k = rim[i]-1, nb = top->nb;
            const int a = top->boundary[k == 0 ? nb-1 : k-1], b = top->boundary[k+1 == nb ? 0 : k+1];
#if defined(MK_MUTATE) && MK_MUTATE == 3530
            const double sign = d == 0 ? -0.5 : 0.5; /* reverse the oriented boundary area */
#else
            const double sign = d == 0 ? 0.5 : -0.5;
#endif
            mk_flat_entry_(s, r, 2*a+1-d, sign, p, q, length);
            mk_flat_entry_(s, r, 2*b+1-d, -sign, p, q, length);
        }
        if (s->used == s->a.rowptr[r]) { free(rim); return MK_FLAT_SOLVE; }
    }
    free(rim);
    s->a.rowptr[nd] = s->used;
    mk_flat_factor_(s);
    return MK_FLAT_OK;
}

static inline int mk_flat_pc_(void *ctx, const double *r, double *z)
{
    mk_ic0_apply_((const mk_ic0_ *)ctx, r, z);
    return 0;
}
static inline int mk_flat_solve_(mk_flat_sys_ *s, const double *rhs, double *uv, int *iterations)
{
    const int maxit = s->a.n < (INT_MAX-32)/2 ? 2*s->a.n+32 : INT_MAX;
    const double tol = 2e-12; /* MADE UP relative tolerance on the true linear residual */
    if (s->band) {
        const int n = s->a.n;
        double *x = s->work, *r = x+n;
        const double bn = mk_norm_(rhs,n);
        memcpy(x,uv,(size_t)n*sizeof *x);
        for (int pass = 0; pass <= 2 && isfinite(bn); pass++) {
            mk_csr_matvec(&s->a,x,r);
            for (int i = 0; i < n; i++) r[i] = rhs[i]-r[i];
            const double rel = mk_norm_(r,n)/(bn == 0 ? 1 : bn);
            if (rel <= tol) {
                if (pass) memcpy(uv,x,(size_t)n*sizeof *uv);
                if (iterations) *iterations = pass;
                return MK_FLAT_OK;
            }
            if (!isfinite(rel) || pass == 2) break;
            mk_band_solve(s->band,n,s->width,r);
            for (int i = 0; i < n; i++) x[i] += r[i];
        }
        free(s->band); free(s->work); s->band = s->work = NULL;
        s->have_ic = !mk_ic0_build_(&s->ic,&s->a);
    }
    double relres = 0;
    int it = 0;
    const int rc = s->have_ic ? mk_cg_pc(&s->a, rhs, uv, mk_flat_pc_, &s->ic, tol, maxit, &it, &relres)
                              : mk_cg(&s->a, rhs, uv, MK_PC_JACOBI, tol, maxit, &it, &relres);
    if (iterations) *iterations = it;
    /* CG refuses before its first residual (relres stays NaN) only when its own storage is not allocated here */
    if (rc < 0 && it == 0 && isnan(relres)) return MK_FLAT_MEMORY;
    return rc == 0 ? MK_FLAT_OK : MK_FLAT_SOLVE;
}

/* Maximizing trace(R'J) over proper planar rotations gives (cos,sin) parallel to (trace J, J21-J12).
   If both vanish all rotations are equally close. */
static inline void mk_flat_rotation_(mk_flat_j_ j, double *c, double *s)
{
    const double x = j.ux+j.vy, y = j.vx-j.uy, n = hypot(x,y);
    *c = n > 0 ? x/n : 1;
#if defined(MK_MUTATE) && MK_MUTATE == 3531
    *s = n > 0 ? -y/n : 0; /* inverse of the best-fitting face rotation */
#else
    *s = n > 0 ? y/n : 0;
#endif
}
static inline double mk_flat_sq_(double x) { return x*x; }
static inline double mk_flat_cr_(mk_flat_j_ j) { return mk_flat_sq_(j.ux-j.vy) + mk_flat_sq_(j.uy+j.vx); }

static inline int mk_flat_relax_(mk_flat_sys_ *sys, const mk_flat_topo_ *top, const mk_flat_face_ *face,
                                 int nf, int p, int q, int steps, mk_flat_map *m)
{
    double *rhs = malloc((size_t)sys->a.n*sizeof(double));
    if (!rhs) return MK_FLAT_MEMORY;
    int rc = MK_FLAT_OK;
    for (int step = 0; step < steps; step++) {
        memcpy(rhs, sys->fixed, (size_t)sys->a.n*sizeof(double));
        for (int t = 0; t < nf; t++) {
            const int *v = top->tri + 3*t;
            double c, s;
            mk_flat_rotation_(mk_flat_jac_(face+t, v, m->uv), &c, &s);
            const double gx[] = {-0.5*face[t].height, 0.5*face[t].height, 0};
            const double gy[] = {0.5*(face[t].along-face[t].base), -0.5*face[t].along, 0.5*face[t].base};
            for (int k = 0; k < 3; k++) if (v[k] != p && v[k] != q) {
                rhs[2*v[k]] += c*gx[k]-s*gy[k];
                rhs[2*v[k]+1] += s*gx[k]+c*gy[k];
            }
        }
        int it = 0;
        rc = mk_flat_solve_(sys, rhs, m->uv, &it);
        if (rc) break;
        m->iterations++;
        if (it == 0) break;
    }
    free(rhs);
    return rc;
}

static inline double mk_flat_angle_(double x, double y, double a, double b)
{
    const double s = fmax(fabs(x),fabs(y)), t = fmax(fabs(a),fabs(b));
    if (!(s > 0 && t > 0)) return (double)NAN;
    x /= s; y /= s; a /= t; b /= t;
    return atan2(fabs(x*b-y*a), x*a+y*b);
}

static inline int mk_flat_measure_(int nf, const int *tri, const mk_flat_face_ *face, mk_flat_map *m, int at_lscm)
{
    double cr = 0, energy = 0;
    for (int t = 0; t < nf; t++) {
        const int *v = tri+3*t;
        const mk_flat_j_ j = mk_flat_jac_(face+t, v, m->uv);
        double c, s;
        mk_flat_rotation_(j, &c, &s);
        cr += face[t].area*mk_flat_cr_(j);
        energy += face[t].area*(mk_flat_sq_(j.ux-c) + mk_flat_sq_(j.uy+s) + mk_flat_sq_(j.vx-s) + mk_flat_sq_(j.vy-c));
        m->area_ratio[t] = j.ux*j.vy - j.uy*j.vx;
#if defined(MK_MUTATE) && MK_MUTATE == 3537
        m->area_ratio[t] = fabs(m->area_ratio[t]); /* hide a flipped triangle */
#endif
        const double x[] = {0, face[t].base, face[t].along}, y[] = {0, 0, face[t].height};
        double err = 0;
        for (int k = 0; k < 3; k++) {
            const int a = (k+1)%3, b = (k+2)%3;
            const double *u = m->uv+2*v[k], *w = m->uv+2*v[a], *z = m->uv+2*v[b];
            const double angle = mk_flat_angle_(w[0]-u[0], w[1]-u[1], z[0]-u[0], z[1]-u[1]);
            if (!isfinite(angle)) return MK_FLAT_RANGE;
            err = fmax(err, fabs(angle-mk_flat_angle_(x[a]-x[k],y[a]-y[k],x[b]-x[k],y[b]-y[k])));
        }
#if defined(MK_MUTATE) && MK_MUTATE == 3536
        m->angle_error[t] = err * (180/acos(-1.0)); /* degrees in a field measured in radians */
#else
        m->angle_error[t] = err;
#endif
        if (!isfinite(m->area_ratio[t])) return MK_FLAT_RANGE;
    }
    if (!isfinite(cr) || !isfinite(energy)) return MK_FLAT_RANGE;
    if (at_lscm) m->lscm_energy = cr;
#if defined(MK_MUTATE) && MK_MUTATE == 3540
    m->arap_energy = 0.5*energy; /* spurious extra half in the integrated energy */
#else
    m->arap_energy = energy;
#endif
    return MK_FLAT_OK;
}

static inline int mk_flat_stiffness_(mk_fem *fem, int nv, const double *xyz, int nf, const int *tri)
{
    if (fem->L.rowptr) return MK_FLAT_OK;
    if (mk_fem_init(fem, nv, 3, nf, tri, NULL)) return MK_FLAT_MEMORY;
    return mk_fem_assemble(fem, xyz, NULL, NULL, NULL) ? MK_FLAT_RANGE : MK_FLAT_OK;
}

static inline int mk_flatten(int nv, const double *xyz, int nf, const int *tri, const mk_flat_opts *opt, mk_flat_map *out)
{
    const mk_flat_opts o = opt ? *opt : mk_flat_defaults();
    if (!out || !xyz || !tri || nv < 3 || nf < 1) return MK_FLAT_ARGUMENT;
#if !defined(MK_MUTATE) || MK_MUTATE != 3541
    if (o.arap_steps < 0) return MK_FLAT_ARGUMENT;
#endif
    if (nv > INT_MAX/2 || nv+6LL*nf > INT_MAX || (size_t)nf > SIZE_MAX/sizeof(mk_flat_face_)) return MK_FLAT_RANGE;
    if (nv > 3LL*nf) return MK_FLAT_ARGUMENT;
    int p = o.pin[0], q = o.pin[1];
    const int automatic = p == -1 && q == -1;
    double length = 0, c = 1, s = 0;
    if (!automatic) {
        if (p < 0 || p >= nv || q < 0 || q >= nv || p == q) return MK_FLAT_ARGUMENT;
        for (int i = 0; i < 4; i++) if (!isfinite(o.pin_uv[i])) return MK_FLAT_ARGUMENT;
        const double dx = o.pin_uv[2]-o.pin_uv[0], dy = o.pin_uv[3]-o.pin_uv[1];
        length = hypot(dx,dy);
        if (length == 0) return MK_FLAT_ARGUMENT;
        if (!isfinite(length)) return MK_FLAT_RANGE;
        c = dx/length; s = dy/length;
    }
    for (size_t i = 0; i < 3*(size_t)nv; i++) if (!isfinite(xyz[i])) return MK_FLAT_ARGUMENT;
    mk_flat_topo_ top = {0};
    int rc = mk_flat_topology_(nv, nf, tri, &top);
    if (rc) return rc;
    mk_flat_map m = {0};
    mk_fem fem = {0};
    mk_flat_sys_ sys = {0};
    mk_flat_face_ *face = malloc((size_t)nf*sizeof *face);
    m.uv = malloc(2*(size_t)nv*sizeof(double));
    m.angle_error = malloc((size_t)nf*sizeof(double));
    m.area_ratio = malloc((size_t)nf*sizeof(double));
    m.stretch = malloc((size_t)top.nb*sizeof(double));
    if (!face || !m.uv || !m.angle_error || !m.area_ratio || !m.stretch) { rc = MK_FLAT_MEMORY; goto done; }
    rc = mk_flat_frames_(xyz, nf, top.tri, face);
    if (rc) goto done;
    mk_flat_develop_(nv, nf, &top, face, m.uv);
    int rigid = mk_flat_rigid_(nf, top.tri, face, m.uv);
#if defined(MK_MUTATE) && MK_MUTATE == 3545
    rigid = 1; /* trust the spanning tree without checking cycle closure */
#endif
    double perimeter = 0;
    m.nb = top.nb;
    for (int i = 0; i < m.nb; i++) {
        m.stretch[i] = mk_flat_edge3_(xyz, top.boundary[i], top.boundary[(i+1)%m.nb]);
        perimeter += m.stretch[i];
    }
    if (!isfinite(perimeter) || !(perimeter > 0)) { rc = MK_FLAT_RANGE; goto done; }
    if (automatic) {
        p = top.boundary[0]; q = top.boundary[1];
        double walked = 0, best = perimeter;
        for (int i = 1; i < m.nb; i++) {
            walked += m.stretch[i-1];
            const double err = fabs(walked - 0.5*perimeter);
            if (err < best - 8*DBL_EPSILON*m.nb*perimeter) { best = err; q = top.boundary[i]; }
        }
        length = rigid ? mk_flat_edge2_(m.uv,p,q) : 0.25*perimeter;
        if (!(length > 0) || !isfinite(length)) length = 0.25*perimeter;
    }
    if (!mk_flat_axis_(nv, m.uv, p, q, length)) {
        memset(m.uv, 0, 2*(size_t)nv*sizeof(double));
        m.uv[2*q] = length;
        rigid = 0;
    }
    if (!rigid) {
        rc = mk_flat_stiffness_(&fem, nv, xyz, nf, top.tri);
        if (rc) goto done;
        rc = mk_flat_system_(&sys, &fem.L, &top, p, q, length, 1);
        if (!rc) rc = mk_flat_solve_(&sys, sys.fixed, m.uv, NULL);
        if (rc) goto done;
        mk_flat_sys_free_(&sys);
    }
    if (automatic) {
        double flat = 0;
        for (int i = 0; i < m.nb; i++) flat += mk_flat_edge2_(m.uv, top.boundary[i], top.boundary[(i+1)%m.nb]);
#if defined(MK_MUTATE) && MK_MUTATE == 3532
        const double scale = 1; (void)flat; /* omit the physical perimeter gauge */
#else
        const double scale = perimeter/flat;
#endif
        if (!(scale > 0) || !isfinite(scale)) { rc = MK_FLAT_RANGE; goto done; }
        for (int i = 0; i < 2*nv; i++) m.uv[i] *= scale;
    }
    if (o.arap_steps && !mk_flat_rigid_(nf, top.tri, face, m.uv)) {
        for (int t = 0; t < nf; t++) {
            const double cr = mk_flat_cr_(mk_flat_jac_(face+t,top.tri+3*t,m.uv));
#if defined(MK_MUTATE) && MK_MUTATE == 3535
            m.lscm_energy += cr; /* triangles counted equally regardless of area */
#else
            m.lscm_energy += face[t].area*cr;
#endif
        }
        if (!isfinite(m.lscm_energy)) { rc = MK_FLAT_RANGE; goto done; }
        rc = mk_flat_stiffness_(&fem, nv, xyz, nf, top.tri);
        if (rc) goto done;
#if defined(MK_MUTATE) && MK_MUTATE == 3534
        const int second = q; /* lock automatic scale during rigid refinement */
#else
        const int second = automatic ? -1 : q;
#endif
        rc = mk_flat_system_(&sys, &fem.L, &top, p, second, length, 0);
        if (!rc) rc = mk_flat_relax_(&sys, &top, face, nf, p, second, o.arap_steps, &m);
        if (rc) goto done;
    }
    if (!automatic) {
        for (int i = 0; i < nv; i++) {
            const double x = m.uv[2*i], y = m.uv[2*i+1];
#if defined(MK_MUTATE) && MK_MUTATE == 3533
            m.uv[2*i] = c*x-s*y; m.uv[2*i+1] = s*x+c*y; /* forget the translated origin */
#else
            m.uv[2*i] = o.pin_uv[0] + (c*x-s*y); m.uv[2*i+1] = o.pin_uv[1] + (s*x+c*y);
#endif
        }
        memcpy(m.uv+2*p,o.pin_uv,2*sizeof(double));
        memcpy(m.uv+2*q,o.pin_uv+2,2*sizeof(double));
    }
    rc = mk_flat_measure_(nf,top.tri,face,&m,m.iterations == 0);
    if (rc) goto done;
    for (int i = 0; i < m.nb; i++) {
        int k = i;
#if defined(MK_MUTATE) && MK_MUTATE == 3539
        if (i == m.nb-1) k = 0; /* reuse the opening edge at closure */
#endif
        const double flat = mk_flat_edge2_(m.uv, top.boundary[k], top.boundary[(k+1)%m.nb]);
#if defined(MK_MUTATE) && MK_MUTATE == 3538
        m.stretch[i] /= flat; /* reciprocal seam stretch */
#else
        m.stretch[i] = flat / m.stretch[i];
#endif
        if (!isfinite(m.stretch[i])) { rc = MK_FLAT_RANGE; goto done; }
    }
    m.boundary = top.boundary; top.boundary = NULL;
    mk_flat_free(out); *out = m; m = (mk_flat_map){0};
done:
#if defined(MK_MUTATE) && MK_MUTATE == 3543
    if (rc) out->iterations = -1; /* change a previous map on refusal */
#endif
    mk_flat_sys_free_(&sys); mk_fem_free(&fem); mk_flat_topo_free_(&top); mk_flat_free(&m); free(face);
    return rc;
}
#endif
