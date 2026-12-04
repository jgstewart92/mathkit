/* mathkit: multiport network matrices. Each column of a network is one terminal state. Change
   coordinates on voltage and current, then solve M X = Y using the real embedding of X^T.
   Kurokawa (1965), eq. 1, defines power waves; Marks & Williams (1992), eqs. 53-56,
   define pseudo-waves (real positive modal voltage normalization). Bockelman & Eisenstadt
   (1995), eqs. 6-9, define mode voltages and
   currents. One frequency per call; matrices are row-major and currents point into the device. */
#ifndef MK_NET_H
#define MK_NET_H
#include "mk_linalg.h"
#include "mk_svd.h"
#include "mk_touchstone.h"
#include <complex.h>

typedef enum { MK_NET_S, MK_NET_Z, MK_NET_Y, MK_NET_ABCD, MK_NET_T } mk_net_kind;
typedef enum { MK_NET_POWER, MK_NET_PSEUDO } mk_net_wave;
typedef struct {
    mk_net_kind kind;
    mk_net_wave wave;
    const double complex *z0; /* one reference per port for S and T; ignored for Z, Y, ABCD */
} mk_net_basis;

static inline int mk_net_finite_(double complex z)
{
    return isfinite(creal(z)) && isfinite(cimag(z));
}

/* C11 specifies the real/imaginary layout, also on compilers without the CMPLX macro. */
static inline double complex mk_net_value_(double re, double im)
{
    const double parts[2] = { re, im };
    double complex z;
    memcpy(&z, parts, sizeof z);
    return z;
}

/* 2*n is the side of mk_lu's or mk_svd's real array, whose indexing must fit int. */
static inline int mk_net_size_(int n)
{
    return n > 0 && n <= 23170;
}

static inline void mk_net_embed_(double *m, int n, int i, int j, double x, double y)
{
    int q = 2*n, k = 2*i*q + 2*j;
    m[k] = x; m[k+1] = -y;
    m[k+q] = y; m[k+q+1] = x;
}

/* Replace B by A\B (left) or B/A (right). Factor once for all right-hand sides.
   An exact power-of-two scale per equation keeps units such as ohms and siemens independent. */
static inline int mk_net_solve_(int n, const double complex *a, double complex *b, int right)
{
    int q = 2*n;
    double *m = malloc(((size_t)q*q + q) * sizeof *m);
    int *piv = malloc((size_t)(q+n) * sizeof *piv);
    int rc = -1;
    if (!m || !piv) goto end;
    double *rhs = m + (size_t)q*q;
    int *ex = piv + q;
    for (int i = 0; i < n; ++i) {
        double scale = 0;
        for (int j = 0; j < n; ++j) {
            double complex z = right ? a[j*n+i] : a[i*n+j];
            if (!mk_net_finite_(z)) goto end;
            scale = fmax(scale, fmax(fabs(creal(z)), fabs(cimag(z))));
        }
        if (scale == 0) goto end;
        ex[i] = -ilogb(scale);
        for (int j = 0; j < n; ++j) {
            double complex z = right ? a[j*n+i] : a[i*n+j];
#if defined(MK_MUTATE) && MK_MUTATE == 2156
            if (right) z = conj(z); /* conjugate transpose in a right solve */
#endif
            mk_net_embed_(m, n, i, j, scalbn(creal(z), ex[i]), scalbn(cimag(z), ex[i]));
        }
    }
    if (mk_lu(m, q, piv)) goto end;
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            double complex z = right ? b[j*n+i] : b[i*n+j];
            rhs[2*i] = scalbn(creal(z), ex[i]);
            rhs[2*i+1] = scalbn(cimag(z), ex[i]);
        }
        if (mk_lu_solve(m, q, piv, rhs)) goto end;
        for (int i = 0; i < n; ++i)
            b[right ? j*n+i : i*n+j] = mk_net_value_(rhs[2*i], rhs[2*i+1]);
    }
    rc = 0;
end:
    free(piv); free(m);
    return rc;
}

typedef struct {
    double k;
    double complex ai, bi, va, vb, current;
} mk_net_wave_;

/* a = k V + ai I, b = k V + bi I; V = va a + vb b, I = current (a-b). */
static inline int mk_net_waves_(int n, mk_net_basis basis, mk_net_wave_ *w)
{
    if (basis.kind < MK_NET_S || basis.kind > MK_NET_T) return -1;
    if ((basis.kind == MK_NET_T || basis.kind == MK_NET_ABCD) && n % 2) return -1;
    if (basis.kind != MK_NET_S && basis.kind != MK_NET_T) return 0;
    if (!basis.z0 || (basis.wave != MK_NET_POWER && basis.wave != MK_NET_PSEUDO)) return -1;
    for (int i = 0; i < n; ++i) {
        double complex z = basis.z0[i];
        double r = creal(z), root = sqrt(fabs(r));
        if (!mk_net_finite_(z) || r == 0) return -1;
        if (basis.wave == MK_NET_POWER) {
            w[i].k = 0.5/root;
            w[i].current = copysign(1.0/root, r);
#if defined(MK_MUTATE) && MK_MUTATE == 2165
            w[i].current = 1.0/root; /* reverse-resistance ports lose their sign */
#endif
            w[i].va = conj(z)*w[i].current; w[i].vb = z*w[i].current;
            w[i].bi = -w[i].k*conj(z);
#if defined(MK_MUTATE) && MK_MUTATE == 2151
            w[i].bi = -w[i].k*z; /* reflected power wave uses the incident impedance */
#endif
        } else {
            if (r < 0) return -1;
            double mag = cabs(z);
            w[i].k = 0.5*(root/mag);
#if defined(MK_MUTATE) && MK_MUTATE == 2150
            w[i].k = 0.5/root; /* drop the per-port phase-angle normalization */
#endif
            w[i].va = w[i].vb = mag/root;
            w[i].current = (conj(z)/mag)/root;
            w[i].bi = -w[i].k*z;
        }
        w[i].ai = w[i].k*z;
        if (!(w[i].k > 0) || !mk_net_finite_(w[i].ai) || !mk_net_finite_(w[i].bi) ||
            !mk_net_finite_(w[i].current) || !mk_net_finite_(w[i].va) ||
            !mk_net_finite_(w[i].vb)) return -1;
    }
    return 0;
}

/* Unpack one excitation column into the physical terminal variables. */
static inline void mk_net_vi_(int n, int j, mk_net_kind kind, const mk_net_wave_ *w,
                              const double complex *src, double complex *v, double complex *cur)
{
    int h = n/2;
    for (int i = 0; i < n; ++i) {
        double complex a, b;
        if (kind == MK_NET_Z) {
            v[i] = src[i*n+j]; cur[i] = i == j;
        } else if (kind == MK_NET_Y) {
            v[i] = i == j; cur[i] = src[i*n+j];
#if defined(MK_MUTATE) && MK_MUTATE == 2153
            cur[i] = conj(cur[i]); /* conjugate an admittance column */
#endif
        } else if (kind == MK_NET_ABCD) {
            v[i] = i < h ? src[i*n+j] : (i-h == j);
            cur[i] = i < h ? src[(i+h)*n+j] : -(i == j);
        } else {
            if (kind == MK_NET_S) {
                a = i == j; b = src[i*n+j];
            } else if (i < h) {
                a = src[i*n+j]; b = src[(i+h)*n+j];
            } else {
                a = i == j; b = i-h == j;
            }
            v[i] = w[i].va*a + w[i].vb*b;
            cur[i] = w[i].current*(a-b);
#if defined(MK_MUTATE) && MK_MUTATE == 2152
            if (kind == MK_NET_S) cur[i] = w[i].current*(a+b);
#endif
        }
    }
}

/* Pack terminal states into the output chart's independent (x) and dependent (y) columns. */
static inline void mk_net_xy_(int n, int j, mk_net_kind kind, const mk_net_wave_ *w,
                              const double complex *v, const double complex *cur,
                              double complex *x, double complex *y)
{
    int h = n/2;
    for (int i = 0; i < n; ++i) {
        int k = i*n+j;
        if (kind == MK_NET_Z) {
            x[k] = cur[i]; y[k] = v[i];
        } else if (kind == MK_NET_Y) {
            x[k] = v[i]; y[k] = cur[i];
        } else if (kind == MK_NET_ABCD) {
            if (i < h) {
                y[k] = v[i]; y[k+h*n] = cur[i];
            } else {
                x[k-h*n] = v[i]; x[k] = -cur[i];
#if defined(MK_MUTATE) && MK_MUTATE == 2154
                x[k] = cur[i]; /* use current into the device on the far side */
#endif
            }
        } else {
            double complex a = w[i].k*v[i] + w[i].ai*cur[i];
            double complex b = w[i].k*v[i] + w[i].bi*cur[i];
            if (kind == MK_NET_S) {
                x[k] = a; y[k] = b;
            } else if (i < h) {
                y[k] = a; y[k+h*n] = b;
            } else {
                x[k-h*n] = b; x[k] = a;
#if defined(MK_MUTATE) && MK_MUTATE == 2155
                x[k-h*n] = a; x[k] = b;
#endif
            }
        }
    }
}

static inline int mk_net_pairs_(int n, const int *pair)
{
    if (!pair || n % 2) return -1;
    for (int i = 0; i < n; ++i) {
        if (pair[i] < 0 || pair[i] >= n) return -1;
        for (int j = 0; j < i; ++j) if (pair[j] == pair[i]) return -1;
    }
    return 0;
}

static inline void mk_net_modes_(int n, const int *pair, int inverse, const double complex *v,
                                 const double complex *cur, double complex *u, double complex *k)
{
    int h = n/2;
    for (int d = 0; d < h; ++d) {
        int p = pair[2*d], m = pair[2*d+1], c = d+h;
        if (inverse) {
            u[p] = v[c]+0.5*v[d]; u[m] = v[c]-0.5*v[d];
            k[p] = 0.5*cur[c]+cur[d]; k[m] = 0.5*cur[c]-cur[d];
#if defined(MK_MUTATE) && MK_MUTATE == 2158
            k[m] += 2.0*cur[d]; /* differential current flows into both terminals */
#endif
        } else {
            u[d] = v[p]-v[m]; u[c] = 0.5*(v[p]+v[m]);
            k[d] = 0.5*(cur[p]-cur[m]); k[c] = cur[p]+cur[m];
#if defined(MK_MUTATE) && MK_MUTATE == 2157
            k[d] *= 2; /* the full difference counted as differential current */
#endif
        }
    }
}

static inline int mk_net_change_(int n, mk_net_basis from, const double complex *src,
                                 mk_net_basis to, double complex *dst, const int *pair, int inverse)
{
    if (!mk_net_size_(n) || !src || !dst) return -1;
    size_t count = (size_t)n*n;
    double complex *buf = malloc((2*count + (size_t)4*n)*sizeof *buf);
    mk_net_wave_ *w = malloc((size_t)2*n*sizeof *w);
    int rc = -1;
    if (!buf || !w || mk_net_waves_(n, from, w) || mk_net_waves_(n, to, w+n)) goto end;
    double complex *x = buf, *y = x+count, *v = y+count, *cur = v+n, *u = cur+n, *k = u+n;
    for (int j = 0; j < n; ++j) {
        mk_net_vi_(n, j, from.kind, w, src, v, cur);
        if (pair) mk_net_modes_(n, pair, inverse, v, cur, u, k);
        mk_net_xy_(n, j, to.kind, w+n, pair ? u : v, pair ? k : cur, x, y);
    }
    if (mk_net_solve_(n, x, y, 1)) goto end;
    memcpy(dst, y, count*sizeof *dst);
    rc = 0;
end:
    free(w); free(buf);
    return rc;
}

/* Z: V=ZI. Y: I=YV. S: b=Sa. For even n, left ports precede right ports:
   [Vl;Il]=ABCD[Vr;-Ir], [al;bl]=T[br;ar]. For renormalization choose S twice with the
   desired old and new references/waves. Z or Y need not exist to change between two other
   charts. Returns 0 or -1 on invalid data, an unavailable chart (mk_lu pivot rule), or
   allocation failure. dst can alias src and is unchanged on failure. */
static inline int mk_net_convert(int n, mk_net_basis from, const double complex *src,
                                 mk_net_basis to, double complex *dst)
{
    return mk_net_change_(n, from, src, to, dst, NULL, 0);
}

/* pair = {plus0, minus0, plus1, minus1, ...}, a permutation of zero-based physical ports.
   Mode ports are all differential then all common. inverse=0 maps physical to mode, 1 back.
   References in each basis are in that basis's port order. For equal real pair references R,
   2R differential and R/2 common give the familiar orthonormal wave transformation. */
static inline int mk_net_mixed(int n, const int *pair, int inverse, mk_net_basis from,
                               const double complex *src, mk_net_basis to, double complex *dst)
{
    if (!mk_net_size_(n) || (inverse != 0 && inverse != 1) || mk_net_pairs_(n, pair)) return -1;
    return mk_net_change_(n, from, src, to, dst, pair, inverse);
}

/* Connected transfer coordinates must coincide. At the join of two pseudo-wave chains
   use the same reference; for power waves use conjugate references (equal for real R).
   mk_net_convert can choose the join references before either operation. */
static inline int mk_net_cascade(int n, const double complex *left, const double complex *right,
                                 double complex *out)
{
    if (!mk_net_size_(n) || n % 2 || !left || !right || !out) return -1;
    size_t count = (size_t)n*n;
    double complex *t = malloc(count*sizeof *t);
    if (!t) return -1;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double complex z = 0;
            for (int k = 0; k < n; ++k)
#if defined(MK_MUTATE) && MK_MUTATE == 2159
                z += right[i*n+k]*left[k*n+j];
#else
                z += left[i*n+k]*right[k*n+j];
#endif
            if (!mk_net_finite_(z)) { free(t); return -1; }
            t[i*n+j] = z;
        }
    memcpy(out, t, count*sizeof *out);
    free(t);
    return 0;
}

/* measured = left * device * right. out may alias any input. */
static inline int mk_net_deembed(int n, const double complex *left, const double complex *measured,
                                 const double complex *right, double complex *out)
{
    if (!mk_net_size_(n) || n % 2 || !left || !measured || !right || !out) return -1;
    size_t bytes = (size_t)n*n*sizeof *out;
    double complex *t = malloc(bytes);
    if (!t) return -1;
    memcpy(t, measured, bytes);
    int rc = mk_net_solve_(n, left, t, 0);
#if defined(MK_MUTATE) && MK_MUTATE == 2160
    if (!rc) rc = mk_net_solve_(n, right, t, 0);
#else
    if (!rc) rc = mk_net_solve_(n, right, t, 1);
#endif
    if (!rc) memcpy(out, t, bytes);
    free(t);
    return rc;
}

typedef struct {
    double complex gamma;                  /* Np/m + i rad/m */
    double complex factor, inverse_factor; /* estimates of exp(-gamma * delta_m) */
} mk_net_two_line_result;

/* Two lengths of the same single-mode reciprocal line with the same left fixture and
   the same right fixture. S uses [S11,S12,S21,S22] in both matrices, with consistent
   wave references. delta_m is long length minus short length, in m. The closest
   complex gamma to gamma_hint chooses the traveling wave and whole phase turns
   (a line model or a preceding frequency can supply the hint). Marks (1991),
   pp. 1206-1208, eqs. 5-11 and 24-27: factor is the selected characteristic value
   of T_long / T_short, inverse_factor is the reciprocal of the other one. The
   logarithm of their arithmetic mean gives gamma, with propagation exp(-gamma*l).
   Returns -1 without changing out for invalid or unrepresentable data, isolation,
   unresolved roots (relative gap at the square-root roundoff scale), or a tied hint.
   Low-loss lines near a half-wave length difference amplify measurement errors. */
static inline int mk_net_two_line(const double complex *s_short, const double complex *s_long,
                                  double delta_m, double complex gamma_hint, mk_net_two_line_result *out)
{
    const double turn = 6.283185307179586476925286766559;
    if (!s_short || !s_long || !out || !(delta_m > 0) || !isfinite(delta_m)) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 4022
    out->gamma = 0;
#endif
    double complex hint = gamma_hint * delta_m;
    if (!mk_net_finite_(hint) || fabs(cimag(hint)) >= turn / DBL_EPSILON) return -1;
    /* det(T_long - x T_short), after clearing the transmission denominators, is
       a*x^2 - b*x + c. The six entries below are sufficient: no division by a
       weak transmission or subtraction of large transfer-matrix determinants. */
    double complex z[6] = {s_short[2],s_short[1],s_long[2],s_long[1],
                           s_long[0]-s_short[0],s_long[3]-s_short[3]};
#if defined(MK_MUTATE) && MK_MUTATE == 4012
    z[2] = s_long[1]; z[3] = s_long[2];
#endif
    double scale = 0;
    for (int i = 0; i < 6; ++i) {
        if (!mk_net_finite_(z[i]) || (i < 4 && z[i] == 0)) return -1;
        scale = fmax(scale, fmax(fabs(creal(z[i])),fabs(cimag(z[i]))));
    }
#if !(defined(MK_MUTATE) && MK_MUTATE == 4018)
    int ex = -ilogb(scale);
    for (int i = 0; i < 6; ++i)
        z[i] = mk_net_value_(scalbn(creal(z[i]),ex),scalbn(cimag(z[i]),ex));
#endif
    double complex a = z[2]*z[1], c = z[3]*z[0];
    double complex s = z[0]*z[1], l = z[2]*z[3], r = z[4]*z[5];
#if defined(MK_MUTATE) && MK_MUTATE == 4011
    r = 0;
#endif
    double complex b = s+l-r;
    /* (s-l)^2-r*(2*(s+l)-r) is b*b-4*a*c, retaining a small line difference.
       Choose the larger quadratic numerator; use the product of the roots for
       the smaller one, including when it lies many orders below unity. */
    double complex d = csqrt((s-l)*(s-l) - r*(2*(s+l)-r));
#if !(defined(MK_MUTATE) && MK_MUTATE == 4019)
    if (!(cabs(d) > sqrt(DBL_EPSILON)*(cabs(b) + 2*sqrt(cabs(a))*sqrt(cabs(c))))) return -1;
#endif
    if (cabs(b+d) < cabs(b-d)) d = -d;
    double complex q = 0.5*(b+d);
    if (q == 0 || a == 0 || c == 0) return -1;
    double complex u = c/q, v = a/q;
#if defined(MK_MUTATE) && MK_MUTATE == 4017
    u = (0.5*(b-d))/a;
#endif
    if (!mk_net_finite_(u) || !mk_net_finite_(v) || u == 0 || v == 0) return -1;
    double complex mean = 0.5*u + 0.5*v;
    if (mean == 0) return -1;
    /* In the opposite assignment the mean is (1/u+1/v)/2 = mean/(u*v).
       Compare in log coordinates before inverting either possibly tiny factor. */
    double complex g[2];
    g[0] = -clog(mean);
    g[1] = g[0] + clog(u) + clog(v);
    double dist[2], hphase = remainder(cimag(hint),turn);
    for (int k = 0; k < 2; ++k)
        dist[k] = hypot(creal(g[k])-creal(hint),remainder(cimag(g[k])-hphase,turn));
    if (!isfinite(dist[0]) || !isfinite(dist[1])) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 4020)
    if (fabs(dist[0]-dist[1]) <= 8*DBL_EPSILON*fmax(1,fmax(dist[0],dist[1]))) return -1;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 4016
    if (0) {
#else
    if (dist[1] < dist[0]) {
#endif
        u = q/a; v = q/c;
        if (!mk_net_finite_(u) || !mk_net_finite_(v)) return -1;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 4013
    mean = u;
#else
    mean = 0.5*u + 0.5*v;
#endif
    if (mean == 0) return -1;
    double complex principal = -clog(mean);
    double phase = cimag(principal);
#if !(defined(MK_MUTATE) && MK_MUTATE == 4021)
    if (0.5*turn - fabs(remainder(phase-hphase,turn)) <= 8*DBL_EPSILON*turn) return -1;
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 4014)
    phase += turn*round((cimag(hint)-phase)/turn);
#endif
    double complex gamma = mk_net_value_(creal(principal),phase);
#if defined(MK_MUTATE) && MK_MUTATE == 4024
    gamma = mk_net_value_(creal(principal),fabs(phase));
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 4015)
    gamma /= delta_m;
#endif
    if (!mk_net_finite_(gamma)) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 4023
    *out = (mk_net_two_line_result){gamma,v,u};
#else
    *out = (mk_net_two_line_result){gamma,u,v};
#endif
    return 0;
}

/* Largest singular value at one frequency. <= 1 is physical passivity for power waves
   with positive reference resistances. Convert complex pseudo-waves to that basis first. */
static inline double mk_net_passivity(int n, const double complex *s)
{
    if (!mk_net_size_(n) || !s) return (double)NAN;
    int q = 2*n;
    double *m = malloc(((size_t)q*q+q)*sizeof *m);
    if (!m) return (double)NAN;
    double *sigma = m+(size_t)q*q;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double complex z = s[i*n+j];
#if defined(MK_MUTATE) && MK_MUTATE == 2161
            mk_net_embed_(m, n, i, j, creal(z), 0);
#else
            mk_net_embed_(m, n, i, j, creal(z), cimag(z));
#endif
        }
    double value = mk_svd(m, q, q, NULL, sigma, NULL) < 0 ? (double)NAN : sigma[0];
    free(m);
    return value;
}

/* Frobenius norm of S-S^T. A reciprocal terminal network gives zero in the
   positive-resistance power basis; arbitrary complex pseudo-wave references can change it. */
static inline double mk_net_reciprocity(int n, const double complex *s)
{
    if (!mk_net_size_(n) || !s) return (double)NAN;
    double norm = 0;
    for (int i = 0; i < n; ++i) {
        if (!mk_net_finite_(s[i*n+i])) return (double)NAN;
        for (int j = 0; j < i; ++j) {
            double complex a = s[i*n+j], b = s[j*n+i];
            if (!mk_net_finite_(a) || !mk_net_finite_(b)) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 2162
            b = conj(b);
#endif
            norm = hypot(norm, cabs(a-b));
        }
    }
    return sqrt(2.0)*norm;
}

/* n-1 interval delays in s, -delta phase/(2 pi delta Hz), at the frequency midpoints.
   The continuous phase change must be less than pi per interval. A zero response has
   no phase. Returns -1 for an invalid sample or interval, leaving delay unchanged. */
static inline int mk_net_group_delay(size_t n, const double *hz, const double complex *s,
                                     double *delay)
{
    if (n < 2 || !hz || !s || !delay || n > (size_t)-1/sizeof *delay) return -1;
    const double turn = 6.283185307179586476925286766559;
    double *t = malloc((n-1)*sizeof *t);
    if (!t) return -1;
    double previous = 0;
    for (size_t j = 0; j < n; ++j) {
        if (!isfinite(hz[j]) || !mk_net_finite_(s[j])) goto fail;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2164)
        if (s[j] == 0) goto fail;
#endif
        double phase = carg(s[j]);
        if (j) {
            double df = hz[j]-hz[j-1];
            if (!(df > 0) || !isfinite(df)) goto fail;
            double dphi = phase-previous;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2163)
            dphi = remainder(dphi, turn);
#endif
            t[j-1] = (-dphi/turn)/df;
            if (!isfinite(t[j-1])) goto fail;
        }
        previous = phase;
    }
    memcpy(delay, t, (n-1)*sizeof *t);
    free(t);
    return 0;
fail:
    free(t);
    return -1;
}

#endif
