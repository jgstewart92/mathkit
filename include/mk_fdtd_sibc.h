/* The decaying Maxwell diffusion solution in a good-conductor half-space
   gives the tangential sheet current K = sqrt(sigma/(mu*s)) E in Laplace
   frequency s. In a boundary dual cell, Ampere's circulation loses one
   sheet current per normal dual width. The two sides have the same damping
   sign because K = H x n uses the outward normal n on each face. A positive
   quadrature of 1/sqrt(s) gives passive first-order currents. Their midpoint
   sums and the original Yee fluxes share one implicit electric-edge solve.

   Initialize the faces to be coated as MK_FDTD_PMC (open circulation, active
   tangential E and normal H). Supply positive sigma [S/m] and relative mu on
   those faces, zero sigma elsewhere, a fitting band [Hz], and a pole count.
   Set or clear (NULL) before stepping. Failure preserves the previous law.
   Pole histories initially vanish. The half-space assumes a locally planar,
   thick conductor with negligible displacement current in the fitted band. */
#ifndef MK_FDTD_SIBC_H
#define MK_FDTD_SIBC_H

#include "mk_fdtd_load.h"

typedef struct {
    double f_min, f_max;
    int poles;
    double sigma[6], mu_r[6];     /* x-, x+, y-, y+, z-, z+ */
} mk_fdtd_sibc_config;

typedef struct {
    double average, keep, gain;
} mk_fdtd_sibc_pole_;

typedef struct {
    size_t site;
    int component;
    double weight, old_e;
} mk_fdtd_sibc_edge_;

typedef struct {
    size_t count;
    int poles;
    double mass;
    mk_fdtd_sibc_edge_ *edge;
    mk_fdtd_sibc_pole_ *pole;
    double *current;
} mk_fdtd_sibc_;

static inline void mk_fdtd_sibc_free_(void *context)
{
    mk_fdtd_sibc_ *w = context;
    free(w->current);
    free(w->pole);
    free(w->edge);
    free(w);
}

static inline void mk_fdtd_sibc_load_(const void *context, const mk_fdtd *s, double *mass)
{
    const mk_fdtd_sibc_ *w = context;
    for (size_t i = 0; i < w->count; ++i) {
        const mk_fdtd_sibc_edge_ *e = w->edge+i;
        size_t k = (size_t)e->component*s->sites + e->site;
#if defined(MK_MUTATE) && MK_MUTATE == 2425
        mass[k] += 0.5 * w->mass * e->weight;
#else
        mass[k] += w->mass * e->weight;
#endif
    }
}

static inline void mk_fdtd_sibc_step_(void *context, mk_fdtd *s, int phase)
{
    mk_fdtd_sibc_ *w = context;
    for (size_t i = 0; i < w->count; ++i) {
        mk_fdtd_sibc_edge_ *e = w->edge+i;
        double *field = s->field[e->component] + e->site;
        double *q = w->current + i*(size_t)w->poles;
        if (phase == MK_FDTD_PRE_E_) {
            e->old_e = *field;
#if defined(MK_MUTATE) && MK_MUTATE == 2426
            e->old_e = 0.0;
#endif
        } else if (phase == MK_FDTD_POST_E_) {
            double history = 0.0;
            for (int j = 0; j < w->poles; ++j)
                history += w->pole[j].average*q[j];
#if defined(MK_MUTATE) && MK_MUTATE == 2427
            history = 0.0;
#endif
            *field -= (s->drive_[e->component][e->site]*e->weight)*history;
        } else if (phase == MK_FDTD_END_) {
            double sum_e = e->old_e + *field;
            for (int j = 0; j < w->poles; ++j) {
                const mk_fdtd_sibc_pole_ *p = w->pole+j;
#if defined(MK_MUTATE) && MK_MUTATE == 2428
                q[j] = p->gain*sum_e;
#else
                q[j] = p->keep*q[j] + p->gain*sum_e;
#endif
            }
        }
    }
}

static inline int mk_fdtd_sibc_poles_(mk_fdtd_sibc_ *w, double dt,
                                      const mk_fdtd_sibc_config *cfg)
{
    const double pi = 3.14159265358979323846;
    double omega = 2.0*pi*sqrt(cfg->f_min)*sqrt(cfg->f_max);
    double h = 0.5*dt, hw = h*omega;
    double nodes = 2.0*cfg->poles - 1.0;
    if (!mk_fdtd_positive_(hw) || (size_t)cfg->poles > SIZE_MAX/sizeof *w->pole) return 0;
    w->poles = cfg->poles;
    w->pole = malloc((size_t)w->poles * sizeof *w->pole);
    if (!w->pole) return 0;
    double sum = 0.0;
    for (int j = 0; j < w->poles; ++j) {
        double theta = pi*((double)j/nodes);
        double cs = cos(theta), sn = sin(theta);
        double a = cs*cs, b = hw*sn*sn, denom = a+b;
        double weight = (j ? 2.0 : 1.0)/nodes;
#if defined(MK_MUTATE) && MK_MUTATE == 2429
        weight = 1.0/nodes;          /* lose the conjugate angular node */
#endif
        mk_fdtd_sibc_pole_ *p = w->pole+j;
        p->average = a/denom;
        p->keep = (a-b)/denom;
        p->gain = weight*(h*sqrt(omega))/denom;
#if defined(MK_MUTATE) && MK_MUTATE == 2430
        p->average = 1.0;
#endif
        if (!mk_fdtd_positive_(p->gain)) return 0;
        sum += p->gain;
    }
    w->mass = h*sum;
    return mk_fdtd_positive_(w->mass);
}

static inline int mk_fdtd_set_sibc(mk_fdtd *s, const mk_fdtd_sibc_config *cfg)
{
    if (!s || !s->storage_ || s->steps) return 0;
    if (!cfg) return mk_fdtd_bind_(s, &s->wall_, (mk_fdtd_effect_){0});
    double strength[6] = {0.0};
    size_t capacity = 0;
    for (int f = 0; f < 6; ++f) {
        if (!mk_fdtd_passive_(cfg->sigma[f])) return 0;
        if (cfg->sigma[f] == 0.0) continue;
        if (!mk_fdtd_positive_(cfg->mu_r[f])) return 0;
#if !defined(MK_MUTATE) || MK_MUTATE != 2431
        if (s->face[f] != MK_FDTD_PMC) return 0;
#endif
        int a = f/2;
        double width = s->dual_[a][f%2 ? s->n[a] : 0];
#if defined(MK_MUTATE) && MK_MUTATE == 2432
        width *= 2.0;                /* use a full cell at the wall */
#endif
        strength[f] = (sqrt(cfg->sigma[f])/sqrt(MK_FDTD_MU0))/sqrt(cfg->mu_r[f])/width;
#if defined(MK_MUTATE) && MK_MUTATE == 2433
        strength[f] *= sqrt(cfg->mu_r[f]);
#endif
        if (!mk_fdtd_positive_(strength[f])) return 0;
        int b = (a+1)%3, d = (a+2)%3;
        /* Each term is at most s->sites, already bounded by the core. */
        capacity += (size_t)s->n[b]*((size_t)s->n[d]+1) + (size_t)s->n[d]*((size_t)s->n[b]+1);
    }
    if (!capacity) {
#if defined(MK_MUTATE) && MK_MUTATE == 2436
        return 1;                    /* leave the old wall attached */
#else
        return mk_fdtd_bind_(s, &s->wall_, (mk_fdtd_effect_){0});
#endif
    }
    if (!mk_fdtd_positive_(cfg->f_min) || !mk_fdtd_positive_(cfg->f_max) ||
#if defined(MK_MUTATE) && MK_MUTATE == 2437
        cfg->f_max < cfg->f_min ||
#else
        cfg->f_max <= cfg->f_min ||
#endif
        cfg->poles < 1 || capacity > SIZE_MAX/sizeof(mk_fdtd_sibc_edge_))
        return 0;
    mk_fdtd_sibc_ *w = calloc(1, sizeof *w);
    if (!w) return 0;
    if (!mk_fdtd_sibc_poles_(w,s->dt,cfg)) goto fail;
    w->edge = malloc(capacity*sizeof *w->edge);
    if (!w->edge) goto fail;
    for (int f = 0; f < 6; ++f) {
        if (strength[f] == 0.0) continue;
        int a = f/2, q[3];
        q[a] = f%2 ? s->n[a] : 0;
#if defined(MK_MUTATE) && MK_MUTATE == 2434
        q[a] = 0;
#endif
        for (int t = 0; t < 2; ++t) {
            int c = (a+1+t)%3, b = 3-a-c;
            for (q[c] = 0; q[c] < s->n[c]; ++q[c]) {
                for (q[b] = 0; q[b] <= s->n[b]; ++q[b]) {
                    int other = q[b] == 0 ? 2*b : q[b] == s->n[b] ? 2*b+1 : -1;
                    double weight = strength[f];
                    if (other >= 0 && strength[other] > 0.0) {
                        if (other < f) continue;
#if !defined(MK_MUTATE) || MK_MUTATE != 2435
                        weight += strength[other];
#endif
                    }
                    if (!mk_fdtd_positive_(w->mass*weight)) goto fail;
                    size_t u = mk_fdtd_index(s,q[0],q[1],q[2]);
                    if (s->drive_[c][u] == 0.0) continue; /* adjoining PEC */
                    if (s->metal_.area) {
                        weight *= s->metal_.area(s->metal_.ctx,c,u);
                        if (!mk_fdtd_positive_(w->mass*weight)) goto fail;
                    }
                    w->edge[w->count++] = (mk_fdtd_sibc_edge_){u,c,weight,0.0};
                }
            }
        }
    }
    if (w->count) {
        if ((size_t)w->poles > SIZE_MAX/sizeof *w->current/w->count) goto fail;
        w->current = calloc(w->count*(size_t)w->poles, sizeof *w->current);
        if (!w->current) goto fail;
    }
    mk_fdtd_effect_ next = {.ctx=w,.step=mk_fdtd_sibc_step_,.release=mk_fdtd_sibc_free_,
                            .load=mk_fdtd_sibc_load_};
    if (mk_fdtd_bind_(s,&s->wall_,next)) return 1;
fail:
    mk_fdtd_sibc_free_(w);
    return 0;
}

#endif
