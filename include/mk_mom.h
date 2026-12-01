/* mathkit: Galerkin surface currents on oriented PEC triangles in free space, exp(+i omega t).
   An interior edge has f = +/- l (x - opposite_vertex)/(2 area), div f = +/- l/area
   (Rao, Wilton & Glisson, 1982). With G = exp(-ikR)/(4 pi R) the electric form is
   i eta [k <f,Gf> - <div f,G div f>/k]. The exterior magnetic trace gives
   eta <f, J/2 - n x curl(GJ)>. A convex combination supports closed, outward meshes.
   Self and near panels integrate the static potential, its linear moment and gradient
   on the source triangle by the planar divergence theorem; only the regular remainder
   uses source quadrature. All sizes and coordinates are SI. */
#ifndef MK_MOM_H
#define MK_MOM_H

/* Clang also diagnoses double-to-long-double promotions in the adaptive
   integration routines that share this header with the triangle rules. */
#ifdef __clang__
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdouble-promotion"
#endif
#include "mk_quad.h"
#ifdef __clang__
#pragma clang diagnostic pop
#endif
#include "mk_vec.h"
#include "mk_zlin.h"

typedef struct {
    mk_v3 v[3], c, n, tangent[3], outward[3], q[10];
    double area, radius, side[3], weight[3];
    int edge[3];
} mk_mom_face;

typedef struct { int a, b; double length; } mk_mom_edge;
typedef struct { int nt, ne, closed; mk_mom_face *face; mk_mom_edge *edge; } mk_mom_mesh;
typedef struct { int a, b, t, j, sign; } mk_mom_side_;

typedef struct { double complex x, y, z; } mk_mom_cv_;
static inline double complex mk_mom_z_(double re, double im)
{
    double parts[2] = {re,im};
    double complex z;
    memcpy(&z,parts,sizeof z);
    return z;
}
static inline mk_mom_cv_ mk_mom_addv_(mk_mom_cv_ a, mk_v3 b, double complex scale)
{
    return (mk_mom_cv_){a.x+b.x*scale, a.y+b.y*scale, a.z+b.z*scale};
}
static inline double complex mk_mom_dot_(mk_v3 a, mk_mom_cv_ b)
{
    return a.x*b.x + a.y*b.y + a.z*b.z;
}
static inline int mk_mom_vec_ok_(mk_v3 a)
{
    return isfinite(a.x) && isfinite(a.y) && isfinite(a.z);
}
static inline int mk_mom_cmp_(const void *aa, const void *bb)
{
    const mk_mom_side_ *a = aa, *b = bb;
    return a->a != b->a ? a->a - b->a : a->b - b->b;
}
static inline void mk_mom_free(mk_mom_mesh *m)
{
    if (m) {
        free(m->face);
        free(m->edge);
        *m = (mk_mom_mesh){0};
    }
}

/* Build from zero-based, consistently wound triples. Boundary edges have no normal
   flux. Outward normals on every closed conductor are the caller's responsibility.
   Start with a zero-initialized mesh. A failed rebuild preserves the previous mesh. */
static inline int mk_mom_build(mk_mom_mesh *m, int nv, const mk_v3 *vertex,
                               int nt, const int *tris)
{
    if (!m || nv < 3 || !vertex || !tris || nt < 1 || nt > INT_MAX/3 ||
        (size_t)nt > SIZE_MAX / sizeof(mk_mom_face) ||
        (size_t)nt > SIZE_MAX / 3 / sizeof(mk_mom_side_) ||
        (size_t)nt > SIZE_MAX / 3 / sizeof(mk_mom_edge)) return -1;
    mk_mom_mesh temp = { .nt = nt, .closed = 1 };
    mk_mom_side_ *sides = malloc((size_t)3 * nt * sizeof *sides);
    temp.face = calloc((size_t)nt, sizeof *temp.face);
    temp.edge = malloc((size_t)3 * nt * sizeof *temp.edge);
    if (!sides || !temp.face || !temp.edge) goto fail;
    double p[10][2], w[10];
    mk_tri_rule(2, p, w);
    mk_tri_rule(5, p+3, w+3);
    for (int t = 0; t < nt; ++t) {
        mk_mom_face *f = temp.face+t;
        const int *id = tris+3*t;
        for (int j = 0; j < 3; ++j) {
            if (id[j] < 0 || id[j] >= nv || !mk_mom_vec_ok_(vertex[id[j]])) goto fail;
            f->v[j] = vertex[id[j]];
            f->edge[j] = -1;
        }
        mk_v3 u = mk_v3_sub(f->v[1],f->v[0]), v = mk_v3_sub(f->v[2],f->v[0]);
        mk_v3 cross = mk_v3_cross(u,v);
        double twice = mk_v3_len(cross);
        if (!(twice > 0.0) || !isfinite(twice)) goto fail;
        f->area = 0.5*twice;
        f->n = mk_v3_scale(cross,1.0/twice);
        f->c = mk_v3_mad(f->v[0], mk_v3_add(u,v), 1.0/3.0);
        if (!(f->area > 0.0) || !mk_mom_vec_ok_(f->n) || !mk_mom_vec_ok_(f->c)) goto fail;
        for (int j = 0; j < 3; ++j) {
            int a = (j+1)%3, b = (j+2)%3;
            mk_v3 d = mk_v3_sub(f->v[b],f->v[a]);
            f->radius = fmax(f->radius,mk_v3_dist(f->v[j],f->c));
            f->side[j] = mk_v3_len(d);
            if (!(f->side[j] > 0.0) || !isfinite(f->side[j])) goto fail;
            f->tangent[j] = mk_v3_scale(d,1.0/f->side[j]);
            f->outward[j] = mk_v3_cross(f->tangent[j],f->n);
            int lo = id[a], hi = id[b], sign = 1;
            if (lo > hi) { lo = id[b]; hi = id[a]; sign = -1; }
            sides[3*t+j] = (mk_mom_side_){lo,hi,t,j,sign};
        }
        for (int q = 0; q < 10; ++q)
            f->q[q] = mk_v3_add(f->v[0],mk_v3_add(mk_v3_scale(u,p[q][0]),mk_v3_scale(v,p[q][1])));
    }
    qsort(sides,(size_t)3*nt,sizeof *sides,mk_mom_cmp_);
    for (int i = 0; i < 3*nt; ) {
        int end = i+1;
        while (end < 3*nt && !mk_mom_cmp_(&sides[i],&sides[end])) ++end;
        if (end-i == 1) {
            temp.closed = 0;
        } else {
            if (end-i != 2) goto fail;
#if !defined(MK_MUTATE) || MK_MUTATE != 2349
            if (sides[i].sign == sides[i+1].sign) goto fail;
#endif
            double l = temp.face[sides[i].t].side[sides[i].j];
            temp.edge[temp.ne] = (mk_mom_edge){sides[i].a,sides[i].b,l};
            for (int s = i; s < end; ++s) {
                mk_mom_face *f = temp.face+sides[s].t;
                f->edge[sides[s].j] = temp.ne;
                f->weight[sides[s].j] = 0.5*l*sides[s].sign;
#if defined(MK_MUTATE) && MK_MUTATE == 2330
                f->weight[sides[s].j] = 0.5*l;
#endif
            }
            ++temp.ne;
        }
        i = end;
    }
    free(sides);
    mk_mom_free(m);
    *m = temp;
    return 0;
fail:
    free(sides);
    mk_mom_free(&temp);
    return -1;
}

static inline int mk_mom_edge_index(const mk_mom_mesh *m, int a, int b)
{
    if (!m || !m->edge || a < 0 || b < 0) return -1;
    if (a > b) { int c = a; a = b; b = c; }
    int lo = 0, hi = m->ne;
    while (lo < hi) {
        int mid = lo+(hi-lo)/2;
        mk_mom_edge e = m->edge[mid];
        if (e.a < a || (e.a == a && e.b < b)) lo = mid+1;
        else hi = mid;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2331
    return lo < m->ne ? lo : -1;
#else
    return lo < m->ne && m->edge[lo].a == a && m->edge[lo].b == b ? lo : -1;
#endif
}

typedef struct { double complex p; mk_mom_cv_ v, grad; } mk_mom_source_;

/* Exact integrals of 1/R, (y-c)/R and grad_x(1/R). The directed solid angle uses
   the exact flat-face principal value h=0 on the testing face. */
static inline mk_mom_source_ mk_mom_static_(const mk_mom_face *f, mk_v3 x, int self, int grad)
{
    mk_v3 a[3], linear = {0}, g = {0};
    double r[3], h = self ? 0.0 : mk_v3_dot(mk_v3_sub(x,f->v[0]),f->n);
    for (int j = 0; j < 3; ++j) {
        a[j] = mk_v3_sub(f->v[j],x);
        r[j] = mk_v3_len(a[j]);
    }
    double omega = 0.0;
    if (h != 0.0) {
        double den = r[0]*r[1]*r[2] + r[0]*mk_v3_dot(a[1],a[2]) +
                     r[1]*mk_v3_dot(a[2],a[0]) + r[2]*mk_v3_dot(a[0],a[1]);
        omega = 2.0*atan2(2.0*f->area*h,den);
    }
    double u = -h*omega;
    if (grad) g = mk_v3_scale(f->n,-omega);
    for (int j = 0; j < 3; ++j) {
        int s = (j+1)%3, t = (j+2)%3;
        double d = mk_v3_dot(f->outward[j],a[s]);
        double start = mk_v3_dot(f->tangent[j],a[s]), end = start+f->side[j];
        double den = (r[s]+r[t])-f->side[j], b2 = d*d+h*h;
        double edge_log;
        if (den > 1e-6*f->side[j]) {
            edge_log = log1p(2.0*f->side[j]/den);
        } else if (b2 > 0.0) {
            double b = sqrt(b2);
            edge_log = asinh(end/b)-asinh(start/b);
        } else {
            /* On the supporting line the potential products vanish. Outside
               the segment its field still contains the finite log(Rfar/Rnear). */
            edge_log = 0.0;
#if !defined(MK_MUTATE) || MK_MUTATE != 2354
            double finish = mk_v3_dot(f->tangent[j],a[t]);
            if ((start > 0.0 && finish > 0.0) || (start < 0.0 && finish < 0.0))
                edge_log = fabs(log(r[s])-log(r[t]));
#endif
        }
        u += d*edge_log;
        linear = mk_v3_mad(linear,f->outward[j],0.5*(end*r[t]-start*r[s]+b2*edge_log));
        if (grad) g = mk_v3_mad(g,f->outward[j],-edge_log);
    }
    mk_v3 pc = mk_v3_mad(mk_v3_sub(x,f->c),f->n,-h);
    linear = mk_v3_mad(linear,pc,u);
#if defined(MK_MUTATE) && MK_MUTATE == 2332
    u *= 0.5;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2333
    linear = mk_v3_scale(linear,-1.0);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2334
    g = mk_v3_scale(g,-1.0);
#endif
    return (mk_mom_source_){u,{linear.x,linear.y,linear.z},{g.x,g.y,g.z}};
}

/* Source averages; the dynamic subtraction uses 1-cos(t)=2 sin^2(t/2)
   and a Taylor expansion for sin(t)-t cos(t) near the origin. */
static inline mk_mom_source_ mk_mom_sample_(const mk_mom_face *f, mk_v3 x, double k,
                                            int extract, int self, int grad,
                                            int first, int count, const double *w)
{
    mk_mom_source_ a = {0};
    if (extract) {
        a = mk_mom_static_(f,x,self,grad);
        double inv = 1.0/f->area;
        a.p *= inv;
        a.v.x *= inv; a.v.y *= inv; a.v.z *= inv;
        a.grad.x *= inv; a.grad.y *= inv; a.grad.z *= inv;
    }
    for (int i = first; i < first+count; ++i) {
        mk_v3 q = mk_v3_sub(x,f->q[i]);
        double r = sqrt(mk_v3_len2(q)), t = k*r;
        double complex val, deriv = 0.0;
        if (r == 0.0) {
            val = -mk_mom_z_(0.0,k);
        } else {
            double cs = cos(t), sn = sin(t);
            if (extract) {
                double half = sin(0.5*t), omc = 2.0*half*half;
                val = mk_mom_z_(-omc,-sn)/r;
                if (grad) {
                    double im = fabs(t) < 0.02 ? t*t*t*(1.0/3.0-t*t*(1.0/30.0-t*t/840.0)) : sn-t*cs;
                    deriv = mk_mom_z_(omc-t*sn,im)/(r*r*r);
                }
            } else {
                val = mk_mom_z_(cs,-sn)/r;
#if defined(MK_MUTATE) && MK_MUTATE == 2347
                val *= 0.5;
#endif
                if (grad) deriv = mk_mom_z_(-cs-t*sn,sn-t*cs)/(r*r*r);
            }
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2335
        if (extract) val = 0.0;
#endif
        double complex v = w[i]*val;
        a.p += v;
        a.v = mk_mom_addv_(a.v,mk_v3_sub(f->q[i],f->c),v);
        if (grad) a.grad = mk_mom_addv_(a.grad,q,w[i]*deriv);
    }
    return a;
}

typedef struct {
    double complex p, xy, mag[3][3];
    mk_mom_cv_ x, y;
} mk_mom_pair_;

/* Moments about the two centroids generate all nine RWG couplings together. In
   curl(G f), grad G is parallel to x-y, so y-v can be replaced by x-v. */
static inline void mk_mom_test_(mk_mom_pair_ *acc, const mk_mom_face *a, const mk_mom_face *b,
                                mk_v3 x, double wx, mk_mom_source_ v, int mag)
{
    mk_v3 delta = mk_v3_sub(x,a->c);
    double complex p = wx*v.p;
    acc->p += p;
    acc->x = mk_mom_addv_(acc->x,delta,p);
    acc->y.x += wx*v.v.x; acc->y.y += wx*v.v.y; acc->y.z += wx*v.v.z;
    acc->xy += wx*mk_mom_dot_(delta,v.v);
    if (mag) {
        double complex normal = wx*mk_mom_dot_(a->n,v.grad);
        for (int i = 0; i < 3; ++i) {
            mk_v3 test = mk_v3_sub(x,a->v[i]);
            double complex d = wx*mk_mom_dot_(test,v.grad);
            for (int j = 0; j < 3; ++j) {
                mk_v3 source = mk_v3_sub(x,b->v[j]);
                acc->mag[i][j] += normal*mk_v3_dot(test,source)-d*mk_v3_dot(a->n,source);
            }
        }
    }
}

typedef struct { double complex e[3][3], h[3][3]; } mk_mom_block_;
static inline mk_mom_block_ mk_mom_direct_(const mk_mom_face *a, const mk_mom_face *b,
                                          double k, int mag, int near, int first, int count,
                                          const double *w, int order, const double *p, const double *gw)
{
    mk_mom_pair_ c = {0};
    if (near) {
        for (int e = 0; e < 3; ++e) {
            mk_v3 a0 = a->v[e], span = mk_v3_sub(a->v[(e+1)%3],a0);
            for (int j = 0; j < order; ++j) {
                double s = p[j], along = s*s*(3.0-2.0*s);
                mk_v3 edge = mk_v3_mad(a0,span,along), inward = mk_v3_sub(a->c,edge);
                for (int i = 0; i < order; ++i) {
                    double u = p[i]*p[i];
                    mk_v3 x = mk_v3_mad(edge,inward,u);
                    double wx = gw[i]*gw[j] * (8.0*p[i]*(1.0-u)*s*(1.0-s));
                    int extract = mk_v3_len2(mk_v3_sub(x,b->c)) <= 9.0*b->radius*b->radius;
                    mk_mom_source_ v = mk_mom_sample_(b,x,k,extract,a == b,mag,3,7,w);
                    mk_mom_test_(&c,a,b,x,wx,v,mag);
                }
            }
        }
    } else {
        for (int i = first; i < first+count; ++i) {
            mk_mom_source_ v = mk_mom_sample_(b,a->q[i],k,0,0,mag,first,count,w);
            mk_mom_test_(&c,a,b,a->q[i],w[i],v,mag);
        }
    }
    mk_mom_block_ z;
    for (int i = 0; i < 3; ++i) {
        mk_v3 ai = mk_v3_sub(a->c,a->v[i]);
        for (int j = 0; j < 3; ++j) {
            mk_v3 bj = mk_v3_sub(b->c,b->v[j]);
            double scalar = 4.0/(k*k);
#if defined(MK_MUTATE) && MK_MUTATE == 2336
            scalar = -scalar;
#endif
            z.e[i][j] = c.xy + mk_mom_dot_(ai,c.y) + mk_mom_dot_(bj,c.x)
                        + (mk_v3_dot(ai,bj)-scalar)*c.p;
            z.h[i][j] = c.mag[i][j];
        }
    }
    return z;
}

static inline int mk_mom_form_ok_(const mk_mom_mesh *m, double k, double alpha)
{
    return m && m->face && m->edge && m->ne > 0 && k > 0.0 && isfinite(k) &&
           alpha >= 0.0 && alpha <= 1.0
#if !defined(MK_MUTATE) || MK_MUTATE != 2350
           && (alpha == 1.0 || m->closed)
#endif
           ;
}

/* Row-major ne by ne Galerkin matrix. alpha=1 is the EFIE; alpha=0 is the
   exterior MFIE. degree is 2 or 5 for separated panels; order (2..16) controls
   an edge-graded Gauss rule on near test panels. Refine electrically large facets.
   Treat connected, conforming, nonintersecting surfaces with nondegenerate faces. */
static inline int mk_mom_matrix_q(const mk_mom_mesh *m, double k, double eta, double alpha,
                                  int degree, int order, double complex *z)
{
    if (!mk_mom_form_ok_(m,k,alpha) || !(eta > 0.0) || !isfinite(eta) || !z ||
        (degree != 2 && degree != 5) || order < 2 || order > 16 ||
        !mk_zlin_shape_(m->ne,m->ne)) return -1;
    double p[16], gw[16], xy[10][2], w[10];
    if (mk_gauss_legendre(order,p,gw)) return -1;
    for (int i = 0; i < order; ++i) { p[i] = 0.5*(p[i]+1.0); gw[i] *= 0.5; }
    mk_tri_rule(2,xy,w);
    mk_tri_rule(5,xy+3,w+3);
    for (int i = 0; i < 10; ++i) w[i] *= 2.0;
    int first = degree == 2 ? 0 : 3, count = degree == 2 ? 3 : 7;
#if defined(MK_MUTATE) && MK_MUTATE == 2353
    first = 0; count = 3;
#endif
    int n = m->ne, magnetic = alpha != 1.0;
    double hscale = (1.0-alpha)*eta;
#if defined(MK_MUTATE) && MK_MUTATE == 2351
    hscale = (1.0-alpha*alpha)*eta;
#endif
    const double inv4pi = 0.0795774715459476678844;
    double complex escale = mk_mom_z_(0.0,alpha*eta*k*inv4pi);
    memset(z,0,(size_t)n*n*sizeof *z);
    for (int t = 0; t < m->nt; ++t) {
        const mk_mom_face *a = m->face+t;
        for (int s = t; s < m->nt; ++s) {
            const mk_mom_face *b = m->face+s;
            double limit = 1.5*(a->radius+b->radius);
            int near = mk_v3_len2(mk_v3_sub(a->c,b->c)) <= limit*limit;
            int self = t == s;
#if defined(MK_MUTATE) && MK_MUTATE == 2346
            near = 0;
#endif
            mk_mom_block_ ab = mk_mom_direct_(a,b,k,magnetic && !self,near,first,count,w,order,p,gw);
            mk_mom_block_ ba = {0};
            if (!self && (near || magnetic))
                ba = mk_mom_direct_(b,a,k,magnetic,near,first,count,w,order,p,gw);
            double variance = 0.0;
            if (self && magnetic)
                for (int i = 0; i < 3; ++i) variance += mk_v3_len2(mk_v3_sub(a->c,a->v[i]))/12.0;
            for (int i = 0; i < 3; ++i) {
                int row = a->edge[i];
                if (row < 0) continue;
                for (int j = 0; j < 3; ++j) {
                    int col = b->edge[j];
                    if (col < 0 || (self && j < i)) continue;
                    double coeff = a->weight[i]*b->weight[j];
                    double complex e = ab.e[i][j];
                    if (self) e = 0.5*(e+ab.e[j][i]);
                    else if (near) e = 0.5*(e+ba.e[j][i]);
                    e *= escale*coeff;
                    double complex h = 0.0, ht = 0.0;
                    if (magnetic && self) {
                        double mass = variance+mk_v3_dot(mk_v3_sub(a->c,a->v[i]),mk_v3_sub(a->c,a->v[j]));
                        h = hscale*0.5*coeff*mass/a->area;
#if defined(MK_MUTATE) && MK_MUTATE == 2337
                        h = 0.0;
#endif
                        ht = h;
                    } else if (magnetic) {
                        h = hscale*inv4pi*coeff*ab.h[i][j];
                        ht = hscale*inv4pi*coeff*ba.h[j][i];
#if defined(MK_MUTATE) && MK_MUTATE == 2348
                        h = -h; ht = -ht;
#endif
                    }
                    z[row*n+col] += e+h;
                    if (!self || i != j) z[col*n+row] += e+ht;
                }
            }
        }
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2338
    if (n > 1) z[1] += eta;
#endif
    return mk_zlin_finite_(z,n*n) ? 0 : -1;
}

static inline int mk_mom_matrix(const mk_mom_mesh *m, double k, double eta, double alpha,
                                double complex *z)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2352
    return mk_mom_matrix_q(m,k,eta,alpha,5,2,z);
#else
    return mk_mom_matrix_q(m,k,eta,alpha,5,5,z);
#endif
}

/* The solver factors z in place using mk_zlin and replaces the tested excitation
   by RWG coefficients in A/m. Reuse the factors with mk_zlu_solve for further loads. */
static inline int mk_mom_solve(const mk_mom_mesh *m, double complex *z, double complex *rhs, int *piv)
{
    if (!m || m->ne <= 0 || !z || !rhs || !piv || mk_zlu(z,m->ne,piv)) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 2339
    return mk_zlu_solveh(z,m->ne,piv,rhs,1);
#else
    return mk_zlu_solve(z,m->ne,piv,rhs,1);
#endif
}

static inline int mk_mom_unit_(mk_v3 s)
{
    return fabs(mk_v3_len2(s)-1.0) <= 64.0*DBL_EPSILON;
}

/* Real linear polarization in V/m; dir is a unit propagation direction. For
   elliptic waves, superpose two linear loads with complex coefficients. */
static inline int mk_mom_plane(const mk_mom_mesh *m, double k, double alpha, mk_v3 dir,
                               mk_v3 pol, double complex *rhs)
{
    if (!mk_mom_form_ok_(m,k,alpha) || !rhs || !mk_mom_unit_(dir) || !mk_mom_vec_ok_(pol) ||
        fabs(mk_v3_dot(dir,pol)) > 64.0*DBL_EPSILON*mk_v3_len(pol)) return -1;
    double xy[7][2], w[7];
    mk_tri_rule(5,xy,w);
    memset(rhs,0,(size_t)m->ne*sizeof *rhs);
    for (int t = 0; t < m->nt; ++t) {
        const mk_mom_face *f = m->face+t;
        mk_v3 test = mk_v3_add(mk_v3_scale(pol,alpha),
                     mk_v3_scale(mk_v3_cross(f->n,mk_v3_cross(dir,pol)),1.0-alpha));
        for (int q = 0; q < 7; ++q) {
            mk_v3 x = f->q[q+3];
            double phase = -k*mk_v3_dot(dir,x);
#if defined(MK_MUTATE) && MK_MUTATE == 2340
            phase = -phase;
#endif
            double complex wave = (2.0*w[q])*mk_mom_z_(cos(phase),sin(phase));
            for (int j = 0; j < 3; ++j)
                if (f->edge[j] >= 0) rhs[f->edge[j]] += f->weight[j]*mk_v3_dot(mk_v3_sub(x,f->v[j]),test)*wave;
        }
    }
    return mk_zlin_finite_(rhs,m->ne) ? 0 : -1;
}

/* Ideal line voltage across one interior edge (EFIE). Positive voltage drives
   current out of the triangle whose boundary traverses the edge from the lower
   to the higher vertex index. Several port edges can be excited by superposition. */
static inline int mk_mom_gap(const mk_mom_mesh *m, int edge, double complex voltage, double complex *rhs)
{
    if (!m || !m->edge || edge < 0 || edge >= m->ne || !rhs || !mk_zlin_finite_(&voltage,1)) return -1;
    memset(rhs,0,(size_t)m->ne*sizeof *rhs);
    rhs[edge] = m->edge[edge].length*voltage;
#if defined(MK_MUTATE) && MK_MUTATE == 2341
    rhs[edge] = voltage;
#endif
    return 0;
}

static inline double complex mk_mom_impedance(const mk_mom_mesh *m, int edge, double complex voltage,
                                             const double complex *current)
{
    if (!m || !m->edge || edge < 0 || edge >= m->ne || !current || current[edge] == 0.0)
        return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 2342
    return voltage/current[edge];
#else
    return voltage/(m->edge[edge].length*current[edge]);
#endif
}

/* The linear surface-current density on one face at a point in its plane. */
static inline int mk_mom_current(const mk_mom_mesh *m, int face, mk_v3 position,
                                 const double complex *current, double complex jvec[3])
{
    if (!m || !m->face || face < 0 || face >= m->nt || !current || !jvec || !mk_mom_vec_ok_(position)) return -1;
    const mk_mom_face *f = m->face+face;
    mk_mom_cv_ j = {0};
    for (int e = 0; e < 3; ++e) {
        int index = f->edge[e];
        if (index >= 0)
            j = mk_mom_addv_(j,mk_v3_sub(position,f->v[e]),current[index]*(f->weight[e]/f->area));
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2343
    j.x = -j.x;
#endif
    jvec[0] = j.x; jvec[1] = j.y; jvec[2] = j.z;
    return mk_zlin_finite_(jvec,3) ? 0 : -1;
}

/* Cartesian far-field coefficient, E_s = field exp(-ikr)/r + O(1/r^2). */
static inline int mk_mom_far(const mk_mom_mesh *m, double k, double eta, const double complex *current,
                             mk_v3 dir, double complex field[3])
{
    if (!mk_mom_form_ok_(m,k,1.0) || !(eta > 0.0) || !isfinite(eta) || !current || !field ||
        !mk_mom_unit_(dir)) return -1;
    double xy[7][2], w[7];
    mk_tri_rule(5,xy,w);
    mk_mom_cv_ sum = {0};
    for (int t = 0; t < m->nt; ++t) {
        const mk_mom_face *f = m->face+t;
        for (int q = 0; q < 7; ++q) {
            mk_v3 x = f->q[q+3];
            double phase = k*mk_v3_dot(dir,x);
            double complex wave = 2.0*w[q]*mk_mom_z_(cos(phase),sin(phase));
            for (int j = 0; j < 3; ++j)
                if (f->edge[j] >= 0)
                    sum = mk_mom_addv_(sum,mk_v3_sub(x,f->v[j]),wave*f->weight[j]*current[f->edge[j]]);
        }
    }
    double complex longitudinal = mk_mom_dot_(dir,sum);
#if defined(MK_MUTATE) && MK_MUTATE == 2344
    longitudinal = 0.0;
#endif
    double complex scale = mk_mom_z_(0.0,-eta*k*0.0795774715459476678844);
    field[0] = scale*(sum.x-dir.x*longitudinal);
    field[1] = scale*(sum.y-dir.y*longitudinal);
    field[2] = scale*(sum.z-dir.z*longitudinal);
    return mk_zlin_finite_(field,3) ? 0 : -1;
}

/* Total polarized bistatic cross section in m^2 for the specified incident |E|. */
static inline double mk_mom_rcs(const double complex field[3], double incident_magnitude)
{
    if (!field || !(incident_magnitude > 0.0) || !isfinite(incident_magnitude)) return (double)NAN;
    double sigma = 0.0;
    for (int j = 0; j < 3; ++j) {
        double a = cabs(field[j])/incident_magnitude;
        sigma += a*a;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2345
    return sigma;
#else
    return 12.56637061435917295385*sigma;
#endif
}

#endif
