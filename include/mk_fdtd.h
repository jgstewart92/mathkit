/* mathkit: time-domain Maxwell equations on a graded Cartesian Yee grid, in SI.
   E is on primal edges at integer time; H is on primal faces half a step earlier.
   Each curl is a signed circulation divided by the receiving face area. A dual
   cell ends halfway across the adjoining primal cells, including half cells at
   walls. Conductivity uses the midpoint field. The two curl terms in each
   component have separate convolution histories in the absorbing layer.
   The line port imposes one midpoint current on all its series edges. The layout
   follows Yee (1966), Fig. 1, doi:10.1109/TAP.1966.1138693. Each CPML derivative
   integrates the decaying exponential of Roden and Gedney (2000), eqs. 8, 10–13,
   doi:10.1002/1098-2760(20001205)27:5<334::AID-MOP14>3.0.CO;2-A. The source
   extends the one-edge Ampère balance of Piket-May, Taflove and Baron (1994),
   pp. 1515, 1519–1520, doi:10.1109/22.297814, to a series path.

   Start with mk_fdtd s = {0}. mk_fdtd_init copies the geometry and material data.
   It returns 1 on success; a failed replacement preserves the former grid.
   A state owns its arrays: pass it by pointer and call mk_fdtd_free. Valid field
   entries can be seeded for initial conditions; preserve zero PEC tangential E
   and normal H. Each step requires exclusive access to its state. No allocation
   occurs in a step, source or probe. OpenMP distributes independent x slabs. */
#ifndef MK_FDTD_H
#define MK_FDTD_H

#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "mk_par.h"

#define MK_FDTD_C0 299792458.0
#define MK_FDTD_MU0 1.25663706212e-6
#define MK_FDTD_EPS0 (1.0 / (MK_FDTD_MU0 * MK_FDTD_C0 * MK_FDTD_C0))

enum { MK_FDTD_EX, MK_FDTD_EY, MK_FDTD_EZ, MK_FDTD_HX, MK_FDTD_HY, MK_FDTD_HZ };
enum { MK_FDTD_PEC, MK_FDTD_PMC, MK_FDTD_CPML };

typedef struct {
    int cells;
    double order, sigma_max, kappa_max, alpha_max; /* S/m, dimensionless, S/m */
} mk_fdtd_pml;

typedef struct {
    int n[3], face[6];            /* faces x-, x+, y-, y+, z-, z+ */
    const double *spacing[3];     /* n[a] positive cell widths (m) per axis */
    const double *eps_r, *mu_r, *sigma_e, *sigma_m; /* z-fast cells; NULL: 1,1,0,0 */
    double courant;               /* fraction of the conservative 3-D limit, (0,1] */
    mk_fdtd_pml pml[6];           /* CPML faces only; the outer wall is PEC */
} mk_fdtd_config;

typedef struct {
    int axis, start[3], count;    /* positive-axis primal edges in series */
    double resistance;            /* ohms; zero is an ideal voltage source */
} mk_fdtd_port;

typedef struct {
    mk_fdtd_port port;
    double voltage, current;      /* prescribed open-circuit volts, returned midpoint amps */
    double old_, area_, denom_;   /* scratch used by the step */
} mk_fdtd_terminal;

typedef struct {
    int component, at[3];
    double value;
    int hard;                     /* set the field, or add to it when zero */
} mk_fdtd_excitation;

typedef struct {
    double inv_k, decay, gain;
    int slot;
} mk_fdtd_profile_;

typedef struct {
    mk_fdtd_profile_ *profile;
    size_t stride[3], size;
} mk_fdtd_layer_;

typedef struct mk_fdtd mk_fdtd;

typedef struct {
    void *ctx;
    void (*step)(void *, mk_fdtd *, int);
    void (*release)(void *);
    void (*load)(const void *, const mk_fdtd *, double *);
    double (*area)(const void *, int, size_t); /* exposed fraction of an electric dual face */
    int (*edge)(const void *, int, size_t); /* tangential edge of a two-sided sheet */
} mk_fdtd_effect_;

enum { MK_FDTD_PRE_E_, MK_FDTD_POST_E_, MK_FDTD_END_ };

/* Rows with more material changes use the full coefficient arrays. */
enum { MK_FDTD_RUNS_ = 8 };
typedef struct { int end[MK_FDTD_RUNS_]; } mk_fdtd_runs_;

struct mk_fdtd {
    int n[3], face[6];
    size_t stride[3], sites;
    uint64_t steps;
    double dt;
    double *field[6];             /* V/m or A/m, common z-fast padded indexing */
    double *storage_, *geometry_, *history_, *keep_[6], *drive_[6], *d_[3], *dual_[3];
    mk_fdtd_profile_ *profiles_;
    mk_fdtd_layer_ layer_[2][3];  /* E-node / H-midpoint profiles per derivative */
    double *memory_[6][2];        /* only the selected boundary slabs */
    mk_fdtd_effect_ material_, wall_;
    double *electric_;            /* loaded E coefficients; storage_ keeps the base pair */
    int inside_lo_[3], inside_hi_[3];
    mk_fdtd_runs_ *runs_;
    mk_fdtd_effect_ metal_, sheet_;
};

static inline size_t mk_fdtd_index(const mk_fdtd *s, int i, int j, int k)
{
    return (size_t)i * s->stride[0] + (size_t)j * s->stride[1] + (size_t)k;
}

static inline void mk_fdtd_free(mk_fdtd *s)
{
    if (!s) return;
#if !defined(MK_MUTATE) || MK_MUTATE != 2446
    if (s->material_.release) s->material_.release(s->material_.ctx);
#endif
    if (s->wall_.release) s->wall_.release(s->wall_.ctx);
    if (s->metal_.release) s->metal_.release(s->metal_.ctx);
    if (s->sheet_.release) s->sheet_.release(s->sheet_.ctx);
    free(s->electric_);
    free(s->storage_);
    free(s->geometry_);
    free(s->runs_);
    free(s->profiles_);
    free(s->history_);
    *s = (mk_fdtd){0};
}

static inline void mk_fdtd_effects_(mk_fdtd *s, int phase)
{
    /* The metal law scales H by its exterior path only across the E curl. */
    if (phase == MK_FDTD_POST_E_ && s->metal_.step) s->metal_.step(s->metal_.ctx, s, phase);
    if (s->material_.step) s->material_.step(s->material_.ctx, s, phase);
#if defined(MK_MUTATE) && MK_MUTATE == 2447
    if (!s->material_.step && s->wall_.step) s->wall_.step(s->wall_.ctx, s, phase);
#else
    if (s->wall_.step) s->wall_.step(s->wall_.ctx, s, phase);
#endif
    if (s->sheet_.step) s->sheet_.step(s->sheet_.ctx, s, phase);
    if (phase != MK_FDTD_POST_E_ && s->metal_.step) s->metal_.step(s->metal_.ctx, s, phase);
}

static inline int mk_fdtd_valid_(const mk_fdtd *s, int c, const int q[3])
{
    if (!s || !s->storage_ || c < 0 || c >= 6) return 0;
    for (int a = 0; a < 3; ++a) {
        int midpoint = c < 3 ? a == c : a != c - 3;
        if (q[a] < 0 || q[a] > s->n[a] - midpoint) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 2075
        if (q[a] == s->n[a]) return 0; /* lose the last physical node */
#endif
    }
    return 1;
}

static inline int mk_fdtd_fixed_(const mk_fdtd *s, int c, const int q[3])
{
    for (int a = 0; a < 3; ++a) {
        if ((c < 3 && c != a) || c == a + 3) {
            if (q[a] == 0 && s->face[2*a] != MK_FDTD_PMC) return 1;
#if !defined(MK_MUTATE) || MK_MUTATE != 2057
            if (q[a] == s->n[a] && s->face[2*a+1] != MK_FDTD_PMC) return 1;
#endif
        }
    }
    return 0;
}

static inline int mk_fdtd_positive_(double x) { return x > 0.0 && isfinite(x); }
static inline int mk_fdtd_passive_(double x) { return x >= 0.0 && isfinite(x); }

static inline int mk_fdtd_profile_make_(mk_fdtd *s, const mk_fdtd_config *cfg, int a, int t)
{
    int n = s->n[a], slots = 0;
    mk_fdtd_layer_ *l = &s->layer_[t][a];
    if (!l->profile) return 1;
    for (int u = 0; u <= n; ++u) l->profile[u].slot = -1;
    for (int side = 0; side < 2; ++side) {
        int f = 2*a + side;
        if (s->face[f] != MK_FDTD_CPML) continue;
        const mk_fdtd_pml *p = &cfg->pml[f];
        double thickness = 0.0, depth = 0.0;
        for (int j = 0; j < p->cells; ++j)
            thickness += s->d_[a][side ? n-1-j : j];
        if (!isfinite(thickness)) return 0;
        /* Walk from the layer interface towards its termination. */
        for (int j = 0; j < p->cells; ++j) {
            int cell = side ? n-p->cells+j : p->cells-1-j;
            int index = t ? cell : cell + side;
            double width = s->d_[a][cell];
            double r = (depth + (t ? 0.5 : 1.0)*width) / thickness;
            r = fmin(1.0, r);
            depth += width;
#if defined(MK_MUTATE) && MK_MUTATE == 2061
            r = 1.0; /* abrupt interface */
#endif
            double power = pow(r, p->order);
            double sigma = p->sigma_max * power;
            double kappa = 1.0 + (p->kappa_max - 1.0) * power;
            double alpha = p->alpha_max * (1.0 - r);
#if defined(MK_MUTATE) && MK_MUTATE == 2062
            kappa = 1.0;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2063
            alpha = 0.0;
#endif
            double rate = sigma / kappa + alpha;
            double arg = -rate * (s->dt / MK_FDTD_EPS0);
            mk_fdtd_profile_ *v = &l->profile[index];
            v->inv_k = 1.0 / kappa;
            v->decay = exp(arg);
            v->gain = rate > 0.0 ? ((sigma / kappa) / rate) / kappa * expm1(arg) : 0.0;
            if (!isfinite(v->gain) || !isfinite(v->decay)) return 0;
            v->slot = slots++;
        }
    }
    size_t extent[3];
    for (int d = 0; d < 3; ++d) extent[d] = d == a ? (size_t)slots : (size_t)s->n[d] + 1;
    l->stride[2] = 1;
    l->stride[1] = extent[2];
    l->stride[0] = extent[1] * extent[2];
    l->size = extent[0] * l->stride[0];
    return 1;
}

/* Half widths weight the cell portions attached to an edge or a face. */
static inline double mk_fdtd_material_(const mk_fdtd *s, const double *v,
                                        int c, const int q[3], double fallback)
{
    if (!v) return fallback;
    int lo[3], hi[3];
    double lower[3];
    for (int a = 0; a < 3; ++a) {
        int on_node = c < 3 ? a != c : a == c - 3;
        int split = on_node && q[a] > 0 && q[a] < s->n[a];
        hi[a] = q[a] == s->n[a] ? q[a]-1 : q[a];
        lo[a] = split ? q[a]-1 : hi[a];
        lower[a] = split ? (0.5 * s->d_[a][lo[a]]) / s->dual_[a][q[a]] : 1.0;
#if defined(MK_MUTATE) && MK_MUTATE == 2052
        if (split) lower[a] = 0.5;
#endif
    }
    double sum = 0.0;
    for (int i = lo[0]; i <= hi[0]; ++i)
        for (int j = lo[1]; j <= hi[1]; ++j)
            for (int k = lo[2]; k <= hi[2]; ++k) {
                double w = (i == lo[0] ? lower[0] : 1.0-lower[0]) *
                           (j == lo[1] ? lower[1] : 1.0-lower[1]) *
                           (k == lo[2] ? lower[2] : 1.0-lower[2]);
                size_t id = ((size_t)i * (size_t)s->n[1] + (size_t)j) * (size_t)s->n[2] + (size_t)k;
                sum += w * v[id];
            }
    return sum;
}

static inline int mk_fdtd_init(mk_fdtd *state, const mk_fdtd_config *cfg)
{
    mk_fdtd s = {0};
    if (!state || !cfg || !mk_fdtd_positive_(cfg->courant)) return 0;
#if !defined(MK_MUTATE) || MK_MUTATE != 2074
    if (cfg->courant > 1.0) return 0;
#endif
    double shortest[3], epsmin = HUGE_VAL, mumin = HUGE_VAL;
    size_t sites = 1;
    for (int a = 2; a >= 0; --a) {
        int n = cfg->n[a];
        if (n < 1 || n == INT_MAX || !cfg->spacing[a]) goto fail;
        size_t extent = (size_t)n + 1;
        if (extent > SIZE_MAX / sites || extent > SIZE_MAX / (2 * sizeof(double))) goto fail;
        s.n[a] = n;
        s.stride[a] = sites;
        sites *= extent;
    }
    if (sites > SIZE_MAX / (18 * sizeof(double))) goto fail;
    size_t geometry = 0, profiles = 0, history = 0;
    int depths[3];
    for (int a = 0; a < 3; ++a) {
        int n = s.n[a], pml_cells = 0;
        for (int side = 0; side < 2; ++side) {
            int f = 2*a + side, wall = cfg->face[f];
            if (wall < MK_FDTD_PEC || wall > MK_FDTD_CPML) goto fail;
            s.face[f] = wall;
            if (wall == MK_FDTD_CPML) {
                const mk_fdtd_pml *p = &cfg->pml[f];
                if (p->cells < 1 || p->cells > n-pml_cells || !mk_fdtd_positive_(p->order) ||
                    !mk_fdtd_positive_(p->sigma_max) || !(isfinite(p->kappa_max) && p->kappa_max >= 1.0) ||
                    !mk_fdtd_passive_(p->alpha_max)) goto fail;
                pml_cells += p->cells;
            }
        }
        depths[a] = pml_cells;
        s.inside_lo_[a] = s.face[2*a] == MK_FDTD_CPML ? cfg->pml[2*a].cells : 1;
        s.inside_hi_[a] = n - (s.face[2*a+1] == MK_FDTD_CPML ? cfg->pml[2*a+1].cells : 0);
#if defined(MK_MUTATE) && MK_MUTATE == 3100
        if (s.inside_lo_[a] > 1) --s.inside_lo_[a];
#elif defined(MK_MUTATE) && MK_MUTATE == 3101
        if (s.inside_hi_[a] < n) ++s.inside_hi_[a];
#endif
        size_t extent = (size_t)n+1;
        geometry += 2*extent;
        if (pml_cells) {
            profiles += 2*extent;
            history += 4*(sites/extent)*(size_t)pml_cells;
        }
    }
    s.geometry_ = malloc(geometry*sizeof(double));
    if (profiles) s.profiles_ = calloc(profiles, sizeof *s.profiles_);
    if (history) s.history_ = calloc(history, sizeof *s.history_);
    if (!s.geometry_ || (profiles && !s.profiles_) || (history && !s.history_)) goto fail;
    geometry = profiles = history = 0;
    for (int a = 0; a < 3; ++a) {
        int n = s.n[a];
        size_t extent = (size_t)n+1;
        s.d_[a] = s.geometry_ + geometry;
        geometry += 2*extent;
        s.dual_[a] = s.d_[a] + n + 1;
        if (depths[a])
            for (int t = 0; t < 2; ++t) {
                s.layer_[t][a].profile = s.profiles_ + profiles;
                profiles += extent;
            }
        shortest[a] = HUGE_VAL;
        for (int j = 0; j < n; ++j) {
            double h = cfg->spacing[a][j];
            if (!mk_fdtd_positive_(h)) goto fail;
            s.d_[a][j] = h;
            shortest[a] = fmin(shortest[a], h);
        }
        s.d_[a][n] = 0.0;
        for (int j = 0; j <= n; ++j) {
            s.dual_[a][j] = 0.5 * s.d_[a][j] + (j ? 0.5 * s.d_[a][j-1] : 0.0);
#if defined(MK_MUTATE) && MK_MUTATE == 2051
            if (j == 0 || j == n) s.dual_[a][j] *= 2.0;
#endif
            if (!mk_fdtd_positive_(s.dual_[a][j])) goto fail;
        }
    }
    size_t cells = (size_t)s.n[0] * (size_t)s.n[1] * (size_t)s.n[2];
    for (size_t j = 0; j < cells; ++j) {
        double e = cfg->eps_r ? cfg->eps_r[j] : 1.0, m = cfg->mu_r ? cfg->mu_r[j] : 1.0;
        if (!mk_fdtd_positive_(e) || !mk_fdtd_positive_(m) ||
            (cfg->sigma_e && !mk_fdtd_passive_(cfg->sigma_e[j])) ||
            (cfg->sigma_m && !mk_fdtd_passive_(cfg->sigma_m[j]))) goto fail;
        epsmin = fmin(epsmin, e);
        mumin = fmin(mumin, m);
    }
    double hmin = fmin(shortest[0], fmin(shortest[1], shortest[2]));
    double norm = hypot(hmin/shortest[0], hypot(hmin/shortest[1], hmin/shortest[2]));
#if defined(MK_MUTATE) && MK_MUTATE == 2050
    norm = 1.0;
#endif
    s.dt = (cfg->courant * hmin / norm / MK_FDTD_C0) * sqrt(epsmin) * sqrt(mumin);
    if (!mk_fdtd_positive_(s.dt)) goto fail;
    s.sites = sites;
    s.storage_ = calloc(18 * sites, sizeof(double));
    if (!s.storage_) goto fail;
    for (int t = 0; t < 2; ++t)
        for (int a = 0; a < 3; ++a)
            if (!mk_fdtd_profile_make_(&s, cfg, a, t)) goto fail;
    for (int c = 0; c < 6; ++c) {
        int t = c / 3, a = c % 3;
        s.field[c] = s.storage_ + (size_t)c * sites;
        s.keep_[c] = s.storage_ + (size_t)(6+c) * sites;
        s.drive_[c] = s.storage_ + (size_t)(12+c) * sites;
        for (int term = 0; term < 2; ++term) {
            size_t len = s.layer_[t][(a+1+term)%3].size;
            if (len) {
                s.memory_[c][term] = s.history_ + history;
                history += len;
            }
        }
        int end[3];
        for (int d = 0; d < 3; ++d) end[d] = s.n[d] + (t ? d == a : d != a);
        for (int i = 0; i < end[0]; ++i)
            for (int j = 0; j < end[1]; ++j)
                for (int k = 0; k < end[2]; ++k) {
                    int q[3] = {i,j,k};
                    if (mk_fdtd_fixed_(&s, c, q)) continue;
                    double mass = mk_fdtd_material_(&s, t ? cfg->mu_r : cfg->eps_r, c, q, 1.0) *
                                  (t ? MK_FDTD_MU0 : MK_FDTD_EPS0);
                    double loss = mk_fdtd_material_(&s, t ? cfg->sigma_m : cfg->sigma_e, c, q, 0.0);
#if defined(MK_MUTATE) && MK_MUTATE == 2053
                    if (!t) loss = 0.0;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2054
                    if (t) loss = 0.0;
#endif
                    double half = 0.5 * s.dt * loss, denom = mass + half;
                    size_t id = mk_fdtd_index(&s,i,j,k);
                    if (!mk_fdtd_positive_(mass) || !mk_fdtd_positive_(denom)) goto fail;
                    s.keep_[c][id] = (mass-half) / denom;
                    s.drive_[c][id] = s.dt / denom;
                    if (!mk_fdtd_positive_(s.drive_[c][id])) goto fail;
                }
    }
    if (s.n[0] > 1 && s.n[1] > 1 && s.n[2] >= MK_FDTD_RUNS_) {
        size_t rows = (size_t)(s.n[0]-1)*(size_t)(s.n[1]-1);
        s.runs_ = calloc(6*rows,sizeof *s.runs_); /* optional; a dense row needs no extra storage */
    }
    mk_fdtd_free(state);
    *state = s;
    return 1;
fail:
    mk_fdtd_free(&s);
    return 0;
}

typedef struct {
    const mk_fdtd_profile_ *p;
    double *psi;
} mk_fdtd_strip_;

static inline mk_fdtd_strip_ mk_fdtd_strip_make_(mk_fdtd *s, int c, int term, int d, int i, int j)
{
    const mk_fdtd_layer_ *l = &s->layer_[c/3][d];
    if (!l->profile) return (mk_fdtd_strip_){0};
    int q[3] = {i,j,0};
    const mk_fdtd_profile_ *p = l->profile+q[d];
    if (d != 2) {
        if (p->slot < 0) return (mk_fdtd_strip_){0};
#if defined(MK_MUTATE) && MK_MUTATE == 3118
        q[d] = 0;
#else
        q[d] = p->slot;
#endif
    }
    size_t u = (size_t)q[0]*l->stride[0] + (size_t)q[1]*l->stride[1];
    return (mk_fdtd_strip_){p,s->memory_[c][term]+u};
}

static inline double mk_fdtd_strip_value_(mk_fdtd_strip_ strip, int d, int k, double derivative)
{
    const mk_fdtd_profile_ *p = strip.p;
    if (!p) return derivative;
    if (d == 2) {
        p += k;
        if (p->slot < 0) return derivative;
#if defined(MK_MUTATE) && MK_MUTATE == 3119
        k = 0;
#else
        k = p->slot;
#endif
    }
    double *psi = strip.psi+k;
    *psi = p->decay * (*psi) + p->gain * derivative;
#if defined(MK_MUTATE) && MK_MUTATE == 2060
    return derivative; /* drop the complete coordinate stretch */
#elif defined(MK_MUTATE) && MK_MUTATE == 2064
    return p->inv_k * derivative + p->gain * derivative; /* forget earlier samples */
#else
    return p->inv_k * derivative + *psi;
#endif
}

static inline double mk_fdtd_stretch_(mk_fdtd *s, int c, int term, int d, const int q[3],
                                      double derivative)
{
    return mk_fdtd_strip_value_(mk_fdtd_strip_make_(s,c,term,d,q[0],q[1]),d,q[2],derivative);
}

static inline double mk_fdtd_difference_(double plus, double minus, double width)
{
    return (plus-minus)/width;
}

static inline double mk_fdtd_advance_(int magnetic, double old, double keep, double drive,
                                      double db, double dd)
{
    double curl = magnetic ? dd-db : db-dd;
#if defined(MK_MUTATE) && MK_MUTATE == 2055
    if (magnetic) curl = -curl;
#elif defined(MK_MUTATE) && MK_MUTATE == 2056
    if (!magnetic) curl *= 0.97;
#endif
    double value = keep*old + drive*curl;
#if defined(MK_MUTATE) && MK_MUTATE == 2059
    if (!magnetic) value *= 0.99999;
#endif
    return value;
}

static inline void mk_fdtd_boundary_row_(mk_fdtd *s, int magnetic, int a, int i, int j,
                                          int first, int end)
{
    int c = 3*magnetic+a, b = (a+1)%3, d = (a+2)%3;
    const double *vb = s->field[3*(1-magnetic)+b], *vd = s->field[3*(1-magnetic)+d];
    mk_fdtd_strip_ bs = mk_fdtd_strip_make_(s,c,0,b,i,j), ds = mk_fdtd_strip_make_(s,c,1,d,i,j);
    for (int k = first; k < end; ++k) {
        size_t u = mk_fdtd_index(s,i,j,k);
        if (s->drive_[c][u] == 0.0) {
            s->field[c][u] = 0.0;
            continue;
        }
        int q[3] = {i,j,k};
        double db, dd;
        if (magnetic) {
            db = mk_fdtd_difference_(vd[u+s->stride[b]],vd[u],s->d_[b][q[b]]);
            dd = mk_fdtd_difference_(vb[u+s->stride[d]],vb[u],s->d_[d][q[d]]);
        } else {
            double bplus = q[b] < s->n[b] ? vd[u] : 0.0;
            double bminus = q[b] > 0 ? vd[u-s->stride[b]] : 0.0;
            double dplus = q[d] < s->n[d] ? vb[u] : 0.0;
            double dminus = q[d] > 0 ? vb[u-s->stride[d]] : 0.0;
#if defined(MK_MUTATE) && MK_MUTATE == 2058
            if (q[b] == 0) bplus = 0.0; /* suppress the PMC half-cell flux */
#endif
            db = mk_fdtd_difference_(bplus,bminus,s->dual_[b][q[b]]);
            dd = mk_fdtd_difference_(dplus,dminus,s->dual_[d][q[d]]);
        }
        db = mk_fdtd_strip_value_(bs,b,k,db);
        dd = mk_fdtd_strip_value_(ds,d,k,dd);
        s->field[c][u] = mk_fdtd_advance_(magnetic,s->field[c][u],s->keep_[c][u],s->drive_[c][u],db,dd);
    }
}

static inline void mk_fdtd_runs_make_(mk_fdtd_runs_ *r, const double *keep, const double *drive,
                                       int first, int end)
{
    int count = 0;
    for (int k = first + 1; k < end; ++k) {
        int same_keep = memcmp(keep+k,keep+first,sizeof *keep) == 0;
        int same_drive = memcmp(drive+k,drive+first,sizeof *drive) == 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3110
        same_keep = 1;
#elif defined(MK_MUTATE) && MK_MUTATE == 3111
        same_drive = 1;
#endif
        if (same_keep && same_drive) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 3113
        if (++count == MK_FDTD_RUNS_) { r->end[0] = end; return; }
#else
        if (++count == MK_FDTD_RUNS_) { r->end[0] = -1; return; }
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3112
        r->end[count-1] = k+1;
#else
        r->end[count-1] = k;
#endif
        first = k;
    }
    r->end[count] = end;
}

static inline void mk_fdtd_interior_row_(mk_fdtd *s, int magnetic, int a, int i, int j,
                                          int first, int end, int shared)
{
    int c = 3*magnetic+a, b = (a+1)%3, d = (a+2)%3;
    size_t u = mk_fdtd_index(s,i,j,0);
    int q[3] = {i,j,0};
    const double *vb = s->field[3*(1-magnetic)+b]+u, *vd = s->field[3*(1-magnetic)+d]+u;
    const double *bp = magnetic ? vd+s->stride[b] : vd;
    const double *bm = magnetic ? vd : vd-s->stride[b];
#if defined(MK_MUTATE) && MK_MUTATE == 3106
    if (magnetic) bp = bm;
#endif
    const double *dp = magnetic ? vb+s->stride[d] : vb;
    const double *dm = magnetic ? vb : vb-s->stride[d];
#if defined(MK_MUTATE) && MK_MUTATE == 3107
    if (!magnetic) dm = dp;
#endif
    const double *bw = (magnetic ? s->d_[b] : s->dual_[b])+q[b];
    const double *dw = (magnetic ? s->d_[d] : s->dual_[d])+q[d];
#if defined(MK_MUTATE) && MK_MUTATE == 3108
    if (!magnetic) bw = s->d_[b]+q[b];
#elif defined(MK_MUTATE) && MK_MUTATE == 3109
    if (magnetic && d == 2) dw = s->dual_[d]+q[d];
#endif
    double *restrict field = s->field[c]+u;
    const double *keep = s->keep_[c]+u, *drive = s->drive_[c]+u;
    if (shared) {
        double gain = drive[first], retention = keep[first];
#if defined(MK_MUTATE) && MK_MUTATE == 3116
        retention = 0.0;
#elif defined(MK_MUTATE) && MK_MUTATE == 3117
        gain *= 0.5;
#endif
        if (gain == 0.0) {
#if defined(MK_MUTATE) && MK_MUTATE == 3114
            for (int k = first; k < end; ++k) field[k] = -0.0;
#else
            for (int k = first; k < end; ++k) field[k] = 0.0;
#endif
        } else {
            MK_OMP_(omp simd)
            for (int k = first; k < end; ++k) {
                /* Begin generated uniform body. */
                double db = mk_fdtd_difference_(bp[k],bm[k],bw[b == 2 ? k : 0]);
                double dd = mk_fdtd_difference_(dp[k],dm[k],dw[d == 2 ? k : 0]);
                field[k] = mk_fdtd_advance_(magnetic,field[k],retention,gain,db,dd);
                /* End generated uniform body. */
            }
        }
    } else {
        for (int k = first; k < end; ++k) {
#if defined(MK_MUTATE) && MK_MUTATE == 3115
            if (drive[k] == 0.0) { field[k] = -0.0; continue; }
#else
            if (drive[k] == 0.0) { field[k] = 0.0; continue; }
#endif
            /* Begin per-site body. */
            double db = mk_fdtd_difference_(bp[k],bm[k],bw[b == 2 ? k : 0]);
            double dd = mk_fdtd_difference_(dp[k],dm[k],dw[d == 2 ? k : 0]);
            field[k] = mk_fdtd_advance_(magnetic,field[k],keep[k],drive[k],db,dd);
            /* End per-site body. */
        }
    }
}

static inline void mk_fdtd_rows_(mk_fdtd *s, int magnetic, int a, int i, int begin, int limit)
{
    int mid_x = magnetic ? a != 0 : a == 0;
    int end_y = s->n[1] + (magnetic ? a == 1 : a != 1);
    int end_z = s->n[2] + (magnetic ? a == 2 : a != 2);
    if (i > s->n[0]-mid_x) return;
    if (limit < end_y) end_y = limit;
    for (int j = begin; j < end_y; ++j) {
        int low = a == 2 ? 0 : s->inside_lo_[2];
        int high = a == 2 ? end_z : s->inside_hi_[2];
        /* The curl never differentiates along the component's own axis. */
        if (i == 0 || i == s->n[0] || j == 0 || j == s->n[1] || low >= high ||
            (a != 0 && (i < s->inside_lo_[0] || i >= s->inside_hi_[0])) ||
            (a != 1 && (j < s->inside_lo_[1] || j >= s->inside_hi_[1]))) {
            mk_fdtd_boundary_row_(s,magnetic,a,i,j,0,end_z);
        } else {
#if defined(MK_MUTATE) && MK_MUTATE == 3104
            mk_fdtd_boundary_row_(s,magnetic,a,i,j,0,low-1);
#else
            mk_fdtd_boundary_row_(s,magnetic,a,i,j,0,low);
#endif
            int first = low, end = high;
#if defined(MK_MUTATE) && MK_MUTATE == 3102
            ++first;
#elif defined(MK_MUTATE) && MK_MUTATE == 3103
            --end;
#endif
            mk_fdtd_runs_ *r = NULL;
            if (s->runs_) {
                int c = 3*magnetic+a;
                size_t x = (size_t)(s->n[0]-1), y = (size_t)(s->n[1]-1);
                r = s->runs_ + ((size_t)c*x+(size_t)(i-1))*y+(size_t)(j-1);
                /* Sheets and material loads are installed before the first step. */
                if (!r->end[0] || s->steps == 0) {
                    size_t u = mk_fdtd_index(s,i,j,0);
                    mk_fdtd_runs_make_(r,s->keep_[c]+u,s->drive_[c]+u,first,end);
                }
            }
            if (!r || r->end[0] < 0) {
                mk_fdtd_interior_row_(s,magnetic,a,i,j,first,end,0);
            } else {
                for (int n = 0; first < end; ++n) {
                    mk_fdtd_interior_row_(s,magnetic,a,i,j,first,r->end[n],1);
                    first = r->end[n];
                }
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3105
            mk_fdtd_boundary_row_(s,magnetic,a,i,j,high < end_z ? high+1 : high,end_z);
#else
            mk_fdtd_boundary_row_(s,magnetic,a,i,j,high,end_z);
#endif
        }
    }
}

static inline void mk_fdtd_phase_(mk_fdtd *s, int magnetic)
{
    /* Separate outlined loops keep the difference direction fixed in each sweep. */
    if (magnetic) {
        MK_OMP_(omp parallel for schedule(static) if(s->sites >= 4096 && s->n[0] > 1))
        for (int i = 0; i <= s->n[0]; ++i) {
            mk_fdtd_rows_(s,1,0,i,0,s->n[1]+1);
            mk_fdtd_rows_(s,1,1,i,0,s->n[1]+1);
            mk_fdtd_rows_(s,1,2,i,0,s->n[1]+1);
        }
    } else {
        MK_OMP_(omp parallel for schedule(static) if(s->sites >= 4096 && s->n[0] > 1))
        for (int i = 0; i <= s->n[0]; ++i) {
            mk_fdtd_rows_(s,0,0,i,0,s->n[1]+1);
            mk_fdtd_rows_(s,0,1,i,0,s->n[1]+1);
            mk_fdtd_rows_(s,0,2,i,0,s->n[1]+1);
        }
    }
}

static inline double mk_fdtd_point(const mk_fdtd *s, int c, int i, int j, int k)
{
    const int q[3] = {i,j,k};
    if (!mk_fdtd_valid_(s,c,q)) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 2080
    c %= 3;
#endif
    return s->field[c][mk_fdtd_index(s,i,j,k)];
}

/* Set (hard != 0) or add a field sample in the current state. For driving
   either kind of field within a step, use mk_fdtd_step_sources. */
static inline int mk_fdtd_source(mk_fdtd *s, int c, int i, int j, int k, double value, int hard)
{
    const int q[3] = {i,j,k};
    if (!mk_fdtd_valid_(s,c,q) || !isfinite(value) || mk_fdtd_fixed_(s,c,q)) return 0;
    double *p = s->field[c] + mk_fdtd_index(s,i,j,k);
#if defined(MK_MUTATE) && MK_MUTATE == 2065
    if (hard) *p += value;
#else
    if (hard) *p = value;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2066
    else *p = value;
#else
    else *p += value;
#endif
    return 1;
}

/* Integral of E along positive primal edges (volts), NAN for an invalid line. */
static inline double mk_fdtd_voltage(const mk_fdtd *s, int a, int i, int j, int k, int count)
{
    int q[3] = {i,j,k};
    if (a < 0 || a >= 3 || !mk_fdtd_valid_(s,a,q) || count < 1 || count > s->n[a]-q[a]) return (double)NAN;
    size_t u = mk_fdtd_index(s,i,j,k);
    double v = 0.0;
    for (int t = 0; t < count; ++t) {
#if defined(MK_MUTATE) && MK_MUTATE == 2067
        v += s->field[a][u] * s->d_[a][q[a]];
#else
        v += s->field[a][u] * s->d_[a][q[a]+t];
#endif
        u += s->stride[a];
    }
    return v;
}

/* Positive right-hand circulation of H (A) around a dual rectangle. Start
   at cell center (i,j,k), travel nb cells on (a+1)%3, then nc on (a+2)%3.
   Its time is (steps-1/2)*dt; the enclosed current includes displacement. */
static inline double mk_fdtd_current(const mk_fdtd *s, int a, int i, int j, int k, int nb, int nc)
{
    int q[3] = {i,j,k};
    if (!s || !s->storage_ || a < 0 || a >= 3 || nb < 1 || nc < 1) return (double)NAN;
    for (int d = 0; d < 3; ++d) if (q[d] < 0 || q[d] >= s->n[d]) return (double)NAN;
    int b = (a+1)%3, c = (a+2)%3;
    if (nb >= s->n[b]-q[b] || nc >= s->n[c]-q[c]) return (double)NAN;
    size_t u = mk_fdtd_index(s,i,j,k);
    size_t db = (size_t)nb*s->stride[b], dc = (size_t)nc*s->stride[c];
    double total = 0.0;
    for (int l = 1; l <= nb; ++l) {
        size_t v = u + (size_t)l*s->stride[b];
        total += (s->field[3+b][v] - s->field[3+b][v+dc]) * s->dual_[b][q[b]+l];
    }
    for (int l = 1; l <= nc; ++l) {
        size_t v = u + (size_t)l*s->stride[c];
#if defined(MK_MUTATE) && MK_MUTATE == 2068
        total -= (s->field[3+c][v+db] - s->field[3+c][v]) * s->dual_[c][q[c]+l];
#else
        total += (s->field[3+c][v+db] - s->field[3+c][v]) * s->dual_[c][q[c]+l];
#endif
    }
    return total;
}

/* One leapfrog step for any number of ports on disjoint electric edges. Paths
   may meet at a vertex or cross in different directions. Each terminal supplies
   its open-circuit voltage and receives its midpoint current, positive when
   delivered into the field. A load has voltage=0. The port voltages and magnetic
   drives are specified at (steps+1/2)*dt, electric drives at (steps+1)*dt.
   Magnetic drives act before Ampère's update, electric drives after the ports.
   Coincident drives of the same field act in list order. A refused call preserves
   the field state and returned currents. Terminal scratch is caller-owned. */
/* Check every terminal and fill its area and circuit constant. */
static inline int mk_fdtd_ports_ready_(const mk_fdtd *s, mk_fdtd_terminal *ports, size_t np)
{
    for (size_t e = 0; e < np; ++e) {
        mk_fdtd_terminal *terminal = &ports[e];
        const mk_fdtd_port *port = &terminal->port;
        int a = port->axis;
        const int *q = port->start;
        if (a < 0 || a >= 3 || !mk_fdtd_valid_(s,a,q) || port->count < 1 ||
            port->count > s->n[a]-q[a] || mk_fdtd_fixed_(s,a,q) ||
            !mk_fdtd_passive_(port->resistance) || !isfinite(terminal->voltage)) return 0;
        int b = (a+1)%3, c = (a+2)%3;
#if !defined(MK_MUTATE) || MK_MUTATE != 2082
        for (size_t j = 0; j < e; ++j) {
            const mk_fdtd_port *p = &ports[j].port;
            if (p->axis == a && p->start[b] == q[b] && p->start[c] == q[c] &&
                p->start[a] < q[a]+port->count && q[a] < p->start[a]+p->count) return 0;
        }
#endif
        double area = s->dual_[b][q[b]] * s->dual_[c][q[c]];
        if (!mk_fdtd_positive_(area)) return 0;
        size_t start = mk_fdtd_index(s,q[0],q[1],q[2]);
        double response = 0.0;
        for (int j = 0; j < port->count; ++j) {
            size_t u = start + (size_t)j*s->stride[a];
            response += (s->drive_[a][u]/area)*s->d_[a][q[a]+j];
        }
        terminal->area_ = area;
        terminal->denom_ = port->resistance + 0.5 * response;
        if (!mk_fdtd_positive_(terminal->denom_)) return 0;
    }
    return 1;
}
static inline int mk_fdtd_step_ports_(mk_fdtd *s, mk_fdtd_terminal *ports, size_t np,
                                      const mk_fdtd_excitation *sources, size_t count,
                                      void (*distributed)(mk_fdtd *, void *), void *context)
{
    if (!s || !s->storage_ || s->steps == UINT64_MAX || (count && !sources) || (np && !ports)) return 0;
    for (size_t j = 0; j < count; ++j) {
        const mk_fdtd_excitation *v = &sources[j];
        if (!mk_fdtd_valid_(s,v->component,v->at) || mk_fdtd_fixed_(s,v->component,v->at)) return 0;
#if !defined(MK_MUTATE) || MK_MUTATE != 2078
        if (!isfinite(v->value)) return 0;
#endif
    }
    if (!mk_fdtd_ports_ready_(s,ports,np)) return 0;
    for (size_t e = 0; e < np; ++e) {
        const mk_fdtd_port *port = &ports[e].port;
        ports[e].old_ = mk_fdtd_voltage(s,port->axis,port->start[0],port->start[1],port->start[2],port->count);
    }
    mk_fdtd_phase_(s,1);
#if !defined(MK_MUTATE) || MK_MUTATE != 2076
    for (size_t j = 0; j < count; ++j) {
        const mk_fdtd_excitation *v = &sources[j];
        if (v->component >= 3)
            mk_fdtd_source(s,v->component,v->at[0],v->at[1],v->at[2],v->value,v->hard);
    }
#endif
    mk_fdtd_effects_(s,MK_FDTD_PRE_E_);
    mk_fdtd_phase_(s,0);
    mk_fdtd_effects_(s,MK_FDTD_POST_E_);
    for (size_t e = 0; e < np; ++e) {
        mk_fdtd_terminal *terminal = &ports[e];
        const mk_fdtd_port *port = &terminal->port;
        const int *q = port->start;
        int a = port->axis;
        size_t start = mk_fdtd_index(s,q[0],q[1],q[2]);
        double free_v = mk_fdtd_voltage(s,a,q[0],q[1],q[2],port->count);
        double current = (terminal->voltage - (0.5*terminal->old_ + 0.5*free_v)) / terminal->denom_;
#if defined(MK_MUTATE) && MK_MUTATE == 2069
        current *= 0.5;
#elif defined(MK_MUTATE) && MK_MUTATE == 2070
        current = (terminal->voltage-free_v) / terminal->denom_;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2081
        if (e > 0) current = 0.0;
#endif
        for (int j = 0; j < port->count; ++j) {
            size_t u = start + (size_t)j*s->stride[a];
            s->field[a][u] += (s->drive_[a][u]/terminal->area_) * current;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2083
        terminal->current = -current;
#else
        terminal->current = current;
#endif
    }
    if (distributed) distributed(s,context);
    for (size_t j = 0; j < count; ++j) {
        const mk_fdtd_excitation *v = &sources[j];
        if (v->component < 3)
#if defined(MK_MUTATE) && MK_MUTATE == 2077
            mk_fdtd_source(s,v->component,v->at[0],v->at[1],v->at[2],v->value,0);
#else
            mk_fdtd_source(s,v->component,v->at[0],v->at[1],v->at[2],v->value,v->hard);
#endif
    }
    mk_fdtd_effects_(s,MK_FDTD_END_);
    ++s->steps;
    return 1;
}

static inline int mk_fdtd_step_ports(mk_fdtd *s, mk_fdtd_terminal *ports, size_t np,
                                     const mk_fdtd_excitation *sources, size_t count)
{
    return mk_fdtd_step_ports_(s,ports,np,sources,count,NULL,NULL);
}

static inline int mk_fdtd_step_sources(mk_fdtd *s, const mk_fdtd_port *port, double voltage,
                                       const mk_fdtd_excitation *sources, size_t count)
{
    if (!port) return mk_fdtd_step_ports(s,NULL,0,sources,count);
    mk_fdtd_terminal t = {.port=*port,.voltage=voltage};
    return mk_fdtd_step_ports(s,&t,1,sources,count);
}

static inline int mk_fdtd_step(mk_fdtd *s, const mk_fdtd_port *port, double voltage)
{
    return mk_fdtd_step_sources(s,port,voltage,NULL,0);
}

static inline int mk_fdtd_band_(const double *freq, size_t nf, double time)
{
    if (!freq || nf == 0 || !isfinite(time)) return 0;
    for (size_t j = 0; j < nf; ++j)
#if defined(MK_MUTATE) && MK_MUTATE == 2079
        if (!isfinite(freq[j]*time)) return 0;
#else
        if (!mk_fdtd_passive_(freq[j]) || !isfinite(freq[j]*time)) return 0;
#endif
    return 1;
}

static inline double mk_fdtd_angle_(double f, double t)
{
    return 6.283185307179586476925286766559 * remainder(f*t, 1.0);
}

/* Rectangular time integral of sample*exp(-i*2*pi*f*time), per frequency
   (Hz). Caller owns disjoint, initially zero re/im sums. Supply H or loop
   current at its half-step time and voltage or E at its integer time. */
static inline int mk_fdtd_dft(const double *freq, size_t nf, double time, double dt,
                               double sample, double *re, double *im)
{
    if (!re || !im || re == im || !isfinite(sample) || !mk_fdtd_positive_(dt) ||
        !mk_fdtd_band_(freq,nf,time)) return 0;
    for (size_t j = 0; j < nf; ++j) {
        double angle = mk_fdtd_angle_(freq[j],time);
        re[j] += (dt*sample) * cos(angle);
#if defined(MK_MUTATE) && MK_MUTATE == 2071
        im[j] += (dt*sample) * sin(angle);
#else
        im[j] -= (dt*sample) * sin(angle);
#endif
    }
    return 1;
}

/* Sample at cell centers: four parallel E edges, or two parallel H faces. */
static inline double mk_fdtd_center_(const mk_fdtd *s, int c, size_t u)
{
    int a = c%3;
    const double *v = s->field[c];
    if (c >= 3) return 0.5*v[u] + 0.5*v[u+s->stride[a]];
    size_t b = s->stride[(a+1)%3], d = s->stride[(a+2)%3];
#if defined(MK_MUTATE) && MK_MUTATE == 2072
    return 0.5*v[u] + 0.5*v[u+b+d];
#else
    return 0.25*(v[u]+v[u+b]) + 0.25*(v[u+d]+v[u+b+d]);
#endif
}

/* Accumulate one component on a cell-center plane normal to axis a, slice
   0..n[a]-1. Layout [frequency][(a+1)%3][(a+2)%3], last index fastest.
   All six components share physical points. E/H use their own sample clock.
   Sample once after each wanted step; output has field units times seconds. */
static inline int mk_fdtd_dft_plane(const mk_fdtd *s, int a, int slice, int c,
                                     const double *freq, size_t nf, double *re, double *im)
{
    if (!s || !s->storage_ || a < 0 || a >= 3 || slice < 0 || slice >= s->n[a] ||
        c < 0 || c >= 6 || !re || !im || re == im) return 0;
    int b = (a+1)%3, d = (a+2)%3;
    size_t plane = (size_t)s->n[b]*(size_t)s->n[d];
    double time = ((double)s->steps - (c >= 3 ? 0.5 : 0.0))*s->dt;
#if defined(MK_MUTATE) && MK_MUTATE == 2073
    time = (double)s->steps * s->dt;
#endif
    if (nf > SIZE_MAX / sizeof(double) / plane || !mk_fdtd_band_(freq,nf,time)) return 0;
    for (size_t f = 0; f < nf; ++f) {
        double angle = mk_fdtd_angle_(freq[f],time);
        double wre = s->dt*cos(angle), wim = -s->dt*sin(angle);
        for (int i = 0; i < s->n[b]; ++i)
            for (int j = 0; j < s->n[d]; ++j) {
                size_t u = (size_t)slice*s->stride[a] + (size_t)i*s->stride[b] + (size_t)j*s->stride[d];
                size_t h = f*plane + (size_t)i*(size_t)s->n[d] + (size_t)j;
                double v = mk_fdtd_center_(s,c,u);
                re[h] += wre*v;
                im[h] += wim*v;
            }
    }
    return 1;
}
#endif
