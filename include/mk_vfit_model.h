/* Real impulse responses have real poles or conjugate pole-residue pairs.
   S(s) = D + sE + sum_k R_k/(s-p_k). A state per input and real pole,
   or the real and imaginary parts of a state for a complex pair, realizes
   every proper term. Entries and state-space matrices are row-major. */
#ifndef MK_VFIT_MODEL_H
#define MK_VFIT_MODEL_H

#include "mk_zlin.h"

typedef struct {
    int order, nout, nin;
    double complex *pole, *residue;
    double *d, *e;
} mk_vfit_model;

static inline int mk_vfit_shape_(const mk_vfit_model *m)
{
    if (!m || m->nin < 1 || m->nout < 1 || m->order < 0 ||
        m->nout > INT_MAX / m->nin) return 0;
    int entries = m->nout * m->nin;
    return mk_zlin_shape_(entries, m->order) &&
           (size_t)entries <= SIZE_MAX / sizeof(double complex) &&
           (!m->order || (m->pole && m->residue));
}

static inline int mk_vfit_finite_(double complex z)
{
    return isfinite(creal(z)) && isfinite(cimag(z));
}

/* Poles lie strictly in the open left half-plane. A complex pair stores the
   positive-imaginary member first, followed by its exact conjugate. Entry h
   stores residues at residue[h*order+k]. A null D or E means zero. */
static inline int mk_vfit_valid(const mk_vfit_model *m)
{
    if (!mk_vfit_shape_(m)) return 0;
    int entries = m->nout * m->nin;
    for (int h = 0; h < entries; ++h)
        if ((m->d && !isfinite(m->d[h])) || (m->e && !isfinite(m->e[h]))) return 0;
    for (int k = 0; k < m->order; ++k) {
        double complex p = m->pole[k];
        if (!mk_vfit_finite_(p) || cimag(p) < 0) return 0;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2322)
        if (creal(p) >= 0) return 0;
#endif
        int pair = cimag(p) > 0;
        if (pair && (k + 1 == m->order || m->pole[k+1] != conj(p))) return 0;
        for (int h = 0; h < entries; ++h) {
            const double complex *r = m->residue + h*m->order + k;
            if (!mk_vfit_finite_(*r) || (!pair && cimag(*r) != 0)) return 0;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2298)
            if (pair && r[1] != conj(*r)) return 0;
#endif
        }
        k += pair;
    }
    return 1;
}

static inline double complex mk_vfit_entry_(const mk_vfit_model *m, int h, double complex s)
{
    double complex value = m->d ? m->d[h] : 0;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2318)
    if (m->e) value += m->e[h]*s;
#endif
    for (int k = 0; k < m->order; ++k)
        value += m->residue[h*m->order+k] / (s - m->pole[k]);
    return value;
}

/* Evaluate all nout*nin entries. Return zero on success, -1 on invalid
   input, at a pole or on numerical overflow. All output arrays are disjoint
   from the model and from each other. */
static inline int mk_vfit_eval(const mk_vfit_model *m, double complex s, double complex *out)
{
    if (!out || !mk_vfit_valid(m) || !mk_vfit_finite_(s)) return -1;
    for (int h = 0; h < m->nout*m->nin; ++h) {
        out[h] = mk_vfit_entry_(m,h,s);
        if (!mk_vfit_finite_(out[h])) return -1;
    }
    return 0;
}

/* With n=nin*order, fill A[n*n], B[n*nin], C[nout*n], D[nout*nin].
   A proper realization requires E=0. The first three buffers may be null
   for order zero. States are grouped by input, then by pole. */
static inline int mk_vfit_state(const mk_vfit_model *m, double *a, double *b,
                                double *c, double *d)
{
    if (!mk_vfit_valid(m) || !d) return -1;
    int n = m->nin*m->order, entries = m->nout*m->nin;
    if (!mk_zlin_shape_(n,n) ||
        !mk_zlin_shape_(n,m->nin) || !mk_zlin_shape_(m->nout,n)) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2299)
    for (int h = 0; h < entries; ++h)
        if (m->e && m->e[h] != 0) return -1;
#endif
    if (n) {
        if (!a || !b || !c) return -1;
        memset(a,0,(size_t)n*n*sizeof *a);
        memset(b,0,(size_t)n*m->nin*sizeof *b);
    }
    for (int h = 0; h < entries; ++h) d[h] = m->d ? m->d[h] : 0;
    if (!n) return 0;
    for (int j = 0; j < m->nin; ++j) {
        for (int k = 0; k < m->order; ++k) {
            int x = j*m->order+k;
            double complex p = m->pole[k];
            int pair = cimag(p) > 0;
            a[x*n+x] = creal(p);
#if defined(MK_MUTATE) && MK_MUTATE == 2320
            b[x*m->nin] = 1;
#else
            b[x*m->nin+j] = 1;
#endif
            if (pair) {
                a[x*n+x+1] = -cimag(p);
                a[(x+1)*n+x] = cimag(p);
                a[(x+1)*n+x+1] = creal(p);
            }
            for (int i = 0; i < m->nout; ++i) {
                double complex r = m->residue[(i*m->nin+j)*m->order+k];
                c[i*n+x] = pair ? 2*creal(r) : creal(r);
                if (pair) {
#if defined(MK_MUTATE) && MK_MUTATE == 2319
                    c[i*n+x+1] = 2*cimag(r);
#else
                    c[i*n+x+1] = -2*cimag(r);
#endif
                    if (!isfinite(c[i*n+x]) || !isfinite(c[i*n+x+1])) return -1;
                }
            }
            k += pair;
        }
    }
    return 0;
}

/* Evaluate D+C(sI-A)^(-1)B using pivoted LU. Work arrays are lu[n*n],
   x[n*nin] and piv[n]. A singular (sI-A) or invalid input returns -1. */
static inline int mk_vfit_state_eval(int n, int nout, int nin, const double *a,
        const double *b, const double *c, const double *d, double complex s,
        double complex *out, double complex *lu, double complex *x, int *piv)
{
    if (nin < 1 || nout < 1 || !mk_zlin_shape_(n,n) || !mk_zlin_shape_(n,nin) ||
        !mk_zlin_shape_(nout,n) || !mk_zlin_shape_(nout,nin) || !out || !d ||
        !mk_vfit_finite_(s) || (n && (!a || !b || !c || !lu || !x || !piv))) return -1;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) lu[i*n+j] = -a[i*n+j];
#if defined(MK_MUTATE) && MK_MUTATE == 2321
        lu[i*n+i] -= s;
#else
        lu[i*n+i] += s;
#endif
    }
    for (int i = 0; i < n*nin; ++i) x[i] = b[i];
    if (n && (mk_zlu(lu,n,piv) || mk_zlu_solve(lu,n,piv,x,nin))) return -1;
    for (int i = 0; i < nout; ++i)
        for (int j = 0; j < nin; ++j) {
            double complex value = d[i*nin+j];
            for (int k = 0; k < n; ++k) value += c[i*n+k]*x[k*nin+j];
            if (!mk_vfit_finite_(value)) return -1;
            out[i*nin+j] = value;
        }
    return 0;
}

#endif
