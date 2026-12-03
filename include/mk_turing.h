/* Linear growth of spatial perturbations at a homogeneous steady state, from
   the real parts of the eigenvalues of J - q D. The convention is -Delta u = q u,
   q = k^2, with angular wavenumber k and wavelength 2 pi/k. Turing (1952),
   sections 6–8; Murray, Mathematical Biology II (2003), section 2.3. */
#ifndef MK_TURING_H
#define MK_TURING_H
#include <limits.h>
#include "mk_eig.h"
#include "mk_root.h"

/* J is row-major n x n. With diagonal=1, D contains n diagonal entries;
   with diagonal=0 it is a full row-major n x n real matrix. All entries
   must be finite. The calls evaluate the supplied D, including cross diffusion. */
typedef struct { int n; const double *J, *D; int diagonal; } mk_turing_system;
typedef struct { double lo, hi; } mk_turing_band;
typedef struct { double k, wavelength, rate; int mode; } mk_turing_peak;

typedef struct {
    const mk_turing_system *s;
    double *a;
    double complex *eig;
    double sign;
} mk_turing_work_;

static inline int mk_turing_open_(const mk_turing_system *s, mk_turing_work_ *w)
{
    if (!s || s->n < 1 || !mk_re_size_(s->n) || !s->J || !s->D ||
        (s->diagonal != 0 && s->diagonal != 1)) return -1;
    w->s = s;
    w->sign = 1;
    w->a = malloc((size_t)s->n * s->n * sizeof *w->a);
    w->eig = malloc((size_t)s->n * sizeof *w->eig);
    if (w->a && w->eig) return 0;
    free(w->a);
    free(w->eig);
    return -1;
}

static inline void mk_turing_close_(mk_turing_work_ *w)
{
    free(w->eig);
    free(w->a);
}

static inline double mk_turing_eval_(mk_turing_work_ *w, double q)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2785
    q = fabs(q); /* accept a spatial eigenvalue of the wrong sign */
#endif
    if (!(q >= 0) || !isfinite(q)) return (double)NAN;
    const mk_turing_system *s = w->s;
    int n = s->n;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            int ij = i*n+j;
            double d;
            if (s->diagonal) {
#if defined(MK_MUTATE) && MK_MUTATE == 2782
                d = i == j ? s->D[0] : 0;
#else
                d = i == j ? s->D[i] : 0;
#endif
            } else {
#if defined(MK_MUTATE) && MK_MUTATE == 2781
                d = s->D[j*n+i];
#else
                d = s->D[ij];
#endif
            }
#if defined(MK_MUTATE) && MK_MUTATE == 2780
            w->a[ij] = fma(q,d,s->J[ij]);
#else
            w->a[ij] = fma(-q,d,s->J[ij]);
#endif
        }
    }
    if (mk_real_eig(w->a,n,NULL,w->eig) != 0) return (double)NAN;
    double rate = -HUGE_VAL;
    for (int j = 0; j < n; ++j) {
#if defined(MK_MUTATE) && MK_MUTATE == 2784
        double r = cabs(w->eig[j]);
#else
        double r = creal(w->eig[j]);
#endif
        if (!isfinite(r)) return (double)NAN;
        if (r > rate) rate = r;
#if defined(MK_MUTATE) && MK_MUTATE == 2783
        break; /* the Schur order is not an ordering by growth */
#endif
    }
    return rate;
}

/* q is a finite nonnegative eigenvalue of -Delta, including the constant
   mode at q=0. A positive result in *rate denotes growth. All three calls
   return -1 on an invalid argument, allocation, range or eigensolver failure.
   Disjoint input and output arrays are required. Discard outputs on -1. */
static inline int mk_turing_rate(const mk_turing_system *s, double q, double *rate)
{
    mk_turing_work_ w;
    if (!rate || mk_turing_open_(s,&w)) return -1;
    double r = mk_turing_eval_(&w,q);
    mk_turing_close_(&w);
    if (!isfinite(r)) return -1;
    *rate = r;
    return 0;
}

static inline mk_turing_peak mk_turing_peak_(double k, double r, int mode)
{
    double period = 6.28318530717958647693;
#if defined(MK_MUTATE) && MK_MUTATE == 2791
    period *= 0.5;
#endif
    double wavelength = k == 0 ? HUGE_VAL : period/k;
#if defined(MK_MUTATE) && MK_MUTATE == 2792
    if (k == 0) wavelength = 0;
#endif
    return (mk_turing_peak){k,wavelength,r,mode};
}

/* Evaluate every one of the nmodes>=1 supplied q, in the caller's order.
   rates[nmodes] is indexed by original mode; growing[nmodes] receives *count
   zero-based indices with strictly positive rate. Equal fastest rates select
   the first index. The peak is returned even if all modes decay. */
static inline int mk_turing_spectrum(const mk_turing_system *s, const double *q, int nmodes,
                                     double *rates, int *growing, int *count, mk_turing_peak *peak)
{
    mk_turing_work_ w;
    if (!q || nmodes < 1 || !rates || !growing || !count || !peak || mk_turing_open_(s,&w)) return -1;
    int ng = 0, best = 0;
    for (int i = 0; i < nmodes; ++i) {
        double v = q[i];
#if defined(MK_MUTATE) && MK_MUTATE == 2787
        v = sqrt(v);
#endif
        double r = mk_turing_eval_(&w,v);
        if (!isfinite(r)) { mk_turing_close_(&w); return -1; }
        rates[i] = r;
#if defined(MK_MUTATE) && MK_MUTATE == 2788
        if (r >= 0)
#else
        if (r > 0)
#endif
        {
#if defined(MK_MUTATE) && MK_MUTATE == 2789
            growing[ng++] = i+1;
#else
            growing[ng++] = i;
#endif
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2790
        if (r >= rates[best]) best = i;
#else
        if (r > rates[best]) best = i;
#endif
    }
    *count = ng;
    *peak = mk_turing_peak_(sqrt(q[best]),rates[best],best);
    mk_turing_close_(&w);
    return 0;
}

typedef struct { double k, r; } mk_turing_point_;

static inline int mk_turing_order_(const void *a, const void *b)
{
    double x = ((const mk_turing_point_ *)a)->k, y = ((const mk_turing_point_ *)b)->k;
    return (x > y) - (x < y);
}

static inline double mk_turing_curve_(double k, void *ctx)
{
    mk_turing_work_ *w = ctx;
    double q = k*k;
#if defined(MK_MUTATE) && MK_MUTATE == 2793
    q = k;
#endif
    if (k > 0 && q == 0) return (double)NAN;
    return w->sign * mk_turing_eval_(w,q);
}

/* det(J-qD) is a quadratic in q. Its vertex witnesses even a sub-grid
   stationary instability of a stable two-species system with positive D.
   This is only a sampling point; all growth rates come from mk_real_eig. */
static inline double mk_turing_vertex_(const mk_turing_system *s)
{
    if (s->n != 2) return -1;
    const double *row1 = s->D + (s->diagonal ? 0 : s->n);
    long double a = (long double)s->D[0], d = (long double)row1[1];
    long double b = s->diagonal ? 0.0L : (long double)s->D[1];
    long double c = s->diagonal ? 0.0L : (long double)row1[0];
    long double det = a*d-b*c;
    if (det == 0) return -1;
    long double h = (long double)s->J[0]*d + (long double)s->J[3]*a
                  - (long double)s->J[1]*c - (long double)s->J[2]*b;
    long double q = (h/det)*0.5L;
    return q > 0 && q <= (long double)DBL_MAX ? sqrt((double)q) : -1;
}

static inline int mk_turing_extreme_(mk_turing_work_ *w, double a, double b, double sign,
                                    mk_turing_point_ *nodes, size_t *used)
{
    if (nextafter(a,b) >= b) return 0;
    mk_root_opts opt = {DBL_EPSILON*(b-a),0,200};
    mk_root_out out;
    w->sign = sign;
    int status = mk_min_brent(mk_turing_curve_,w,a,b,&opt,&out);
    w->sign = 1;
    if (status != 0) return -1;
    nodes[(*used)++] = (mk_turing_point_){out.x,sign*out.fx};
    return 0;
}

/* Resolve the detected positive-rate bands on the finite angular-wavenumber
   interval [klo,khi]. The endpoints must satisfy 0 <= klo < khi, with their
   nonzero squares representable. Sample intervals>=1 equal steps; refine
   bracketed extrema, the end cells and sign changes by Brent. Sub-grid peaks,
   gaps or tangencies of a general matrix pencil can escape detection; refine
   the grid and increase the range to check coverage. Clipped bands use the
   search endpoints. A zero rate is neutral. *peak covers the entire search
   window, including decays; its mode is -1. For a diffusion-driven instability
   the homogeneous mode must decay, which mk_turing_rate(s,0,&rate) tests.
   Write up to capacity bands, always returning the total in *count on 0 or 1.
   Return 1 for insufficient capacity; capacity=0 permits bands=NULL. */
static inline int mk_turing_scan(const mk_turing_system *s, double klo, double khi, int intervals,
                                 mk_turing_band *bands, int capacity, int *count, mk_turing_peak *peak)
{
    if (!count || !peak || capacity < 0 || (capacity && !bands) || !(klo >= 0 && khi > klo) ||
        !isfinite(khi*khi) || (klo > 0 && klo*klo == 0) || intervals < 1) return -1;
    size_t n = (size_t)intervals+1;
    if (n > (SIZE_MAX/sizeof(mk_turing_point_)-6)/2 || n > (size_t)INT_MAX-5) return -1;
    mk_turing_work_ w;
    if (mk_turing_open_(s,&w)) return -1;
    mk_turing_point_ *nodes = malloc((2*n+6)*sizeof *nodes);
    int status = -1;
    if (!nodes) goto done;
    for (size_t i = 0; i < n; ++i) {
        double k = i+1 == n ? khi : klo + (khi-klo)*((double)i/intervals);
        nodes[i] = (mk_turing_point_){k,mk_turing_curve_(k,&w)};
        if (!isfinite(nodes[i].r)) goto done;
    }
    double vertex = mk_turing_vertex_(s);
#if defined(MK_MUTATE) && MK_MUTATE == 2786
    vertex = -1; /* discard the two-species determinant extremum */
#endif
    if (vertex > klo && vertex < khi) {
        nodes[n++] = (mk_turing_point_){vertex,mk_turing_curve_(vertex,&w)};
        if (!isfinite(nodes[n-1].r)) goto done;
        qsort(nodes,n,sizeof *nodes,mk_turing_order_);
    }
    size_t used = n;
    for (size_t i = 0; i < n; ++i) {
        int maximum, minimum;
        double a = nodes[i > 0 ? i-1 : 0].k, b = nodes[i+1 < n ? i+1 : i].k;
        if (i == 0 || i == n-1) maximum = minimum = 1;
        else {
            double l = nodes[i-1].r, c = nodes[i].r, r = nodes[i+1].r;
            maximum = c >= l && c >= r && (c > l || c > r);
            minimum = c <= l && c <= r && (c < l || c < r);
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2798
        maximum = 0; /* choose the sampled maximum */
#endif
        if (maximum && mk_turing_extreme_(&w,a,b,-1,nodes,&used)) goto done;
        if (minimum && mk_turing_extreme_(&w,a,b,1,nodes,&used)) goto done;
    }
    qsort(nodes,used,sizeof *nodes,mk_turing_order_);
    size_t best = 0;
    int found = 0;
    double lo = nodes[0].k;
#if defined(MK_MUTATE) && MK_MUTATE == 2795
    lo = 0; /* wrong clipping endpoint */
#endif
    for (size_t i = 1; i < used; ++i) {
        if (nodes[i].r > nodes[best].r) best = i;
        if ((nodes[i-1].r > 0) == (nodes[i].r > 0)) continue;
        mk_root_out zero;
        if (mk_root_brent(mk_turing_curve_,&w,nodes[i-1].k,nodes[i].k,NULL,&zero) != 0) goto done;
#if defined(MK_MUTATE) && MK_MUTATE == 2797
        zero.x = nodes[i-1].k + 0.5*(nodes[i].k-nodes[i-1].k);
#endif
        if (nodes[i].r > 0) lo = zero.x;
        else {
            if (found < capacity) bands[found] = (mk_turing_band){lo,zero.x};
#if defined(MK_MUTATE) && MK_MUTATE == 2794
            if (!found) ++found;
#else
            ++found;
#endif
        }
    }
    if (nodes[used-1].r > 0) {
        double hi = khi;
#if defined(MK_MUTATE) && MK_MUTATE == 2796
        hi = lo;
#endif
        if (found < capacity) bands[found] = (mk_turing_band){lo,hi};
        ++found;
    }
    *count = found;
    *peak = mk_turing_peak_(nodes[best].k,nodes[best].r,-1);
    status = found > capacity;
#if defined(MK_MUTATE) && MK_MUTATE == 2799
    status = 0; /* conceal truncation */
#endif
done:
    free(nodes);
    mk_turing_close_(&w);
    return status;
}
#endif
