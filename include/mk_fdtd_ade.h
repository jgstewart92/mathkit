/* Electric polarization poles on the Yee grid. Put the high-frequency relative
   permittivity in cfg.eps_r. Integrate the material ODEs by the midpoint rule.
   In units P/eps0, each increment is a*p + b*u + k*(Eold+Enew), with
   u=dt*J/(2*eps0). Eliminate the last term into the Ampere coefficient before
   a line port solves for its current. Advance the material with the actual
   final E, including applied currents and field excitations. Debye and Lorentz
   continuum laws: Joseph, Hagness and Taflove (1991), p. 1413, eqs. 5, 7–11,
   doi:10.1364/OL.16.001412. */
#ifndef MK_FDTD_ADE_H
#define MK_FDTD_ADE_H

#include "mk_fdtd_load.h"

enum { MK_FDTD_DEBYE, MK_FDTD_LORENTZ, MK_FDTD_DRUDE };

typedef struct {
    int kind;
    double delta_eps, tau, omega, gamma;
    /* Debye: increment delta_eps and relaxation time tau (s).
       Lorentz: delta_eps, resonance omega (rad/s), damping gamma (1/s).
       Drude: plasma omega (rad/s), collision rate gamma (1/s).
       Other scalar fields are ignored. fraction is an optional z-fast array
       of cell volume fractions in [0,1]; NULL fills the whole grid. */
    const double *fraction;
} mk_fdtd_pole;

typedef struct {
    double a, b, k;
} mk_fdtd_ade_coeff_;

typedef struct {
    const mk_fdtd_ade_coeff_ *coeff;
    double k, p, u;
} mk_fdtd_ade_term_;

typedef struct {
    int axis;
    size_t site, begin, end;
    double mass, old_e, history;
} mk_fdtd_ade_edge_;

typedef struct {
    mk_fdtd_ade_coeff_ *coeff;
    mk_fdtd_ade_edge_ *edge;
    mk_fdtd_ade_term_ *term;
    size_t edges, terms;
} mk_fdtd_ade_;

static inline int mk_fdtd_ade_coeff_make_(mk_fdtd_ade_coeff_ *out,
                                           const mk_fdtd_pole *p, double dt)
{
    if (p->kind < MK_FDTD_DEBYE || p->kind > MK_FDTD_DRUDE) return 0;
    double h = 0.5*dt, delta = p->kind == MK_FDTD_DRUDE ? 0.0 : p->delta_eps;
#if defined(MK_MUTATE) && MK_MUTATE == 2408
    delta = fabs(delta);
#endif
    if (p->kind == MK_FDTD_DEBYE) {
        if (!mk_fdtd_passive_(delta) || !mk_fdtd_positive_(p->tau)) return 0;
        double tau = p->tau;
#if defined(MK_MUTATE) && MK_MUTATE == 2400
        tau *= 2.0;
#endif
        double r = h < tau ? (h/tau)/(1.0+h/tau) : 1.0/(1.0+tau/h);
        *out = (mk_fdtd_ade_coeff_){-2.0*r, 0.0, delta*r};
    } else {
        if (!mk_fdtd_passive_(p->gamma)) return 0;
        if (p->kind == MK_FDTD_LORENTZ) {
            if (!mk_fdtd_passive_(delta) || !mk_fdtd_positive_(p->omega)) return 0;
        } else if (!mk_fdtd_passive_(p->omega)) return 0;
        double z = h*p->omega, d = h*p->gamma;
        if (!isfinite(z) || !isfinite(d)) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 2403
        d *= 0.5;
#endif
        double radius = sqrt(1.0+d);
        if (p->kind == MK_FDTD_LORENTZ) radius = hypot(radius,z);
        double inverse = 1.0/radius, t = z/radius, ratio = t*t;
        out->b = (2.0*inverse)*inverse;
        out->a = p->kind == MK_FDTD_LORENTZ ? -2.0*ratio : 0.0;
        out->k = p->kind == MK_FDTD_LORENTZ ? delta*ratio : ratio;
#if defined(MK_MUTATE) && MK_MUTATE == 2401
        out->a *= 0.5;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2402
        if (p->kind == MK_FDTD_DRUDE) out->k *= 0.5;
#endif
        if (!(out->b > 0.0)) return 0;
    }
    return mk_fdtd_passive_(out->k);
}

static inline void mk_fdtd_ade_free_(void *context)
{
    mk_fdtd_ade_ *m = context;
    if (!m) return;
    free(m->edge);
    free(m->term);
    free(m->coeff);
    free(m);
}

static inline void mk_fdtd_ade_load_(const void *context, const mk_fdtd *s, double *mass)
{
    const mk_fdtd_ade_ *m = context;
    for (size_t j = 0; j < m->edges; ++j) {
        const mk_fdtd_ade_edge_ *e = &m->edge[j];
        mass[(size_t)e->axis*s->sites+e->site] += e->mass;
    }
}

static inline void mk_fdtd_ade_step_(void *context, mk_fdtd *s, int phase)
{
    mk_fdtd_ade_ *m = context;
    MK_OMP_(omp parallel for schedule(static) if(m->edges >= 4096))
    for (size_t j = 0; j < m->edges; ++j) {
        mk_fdtd_ade_edge_ *e = &m->edge[j];
        double *field = &s->field[e->axis][e->site];
        if (phase == MK_FDTD_PRE_E_) {
            e->old_e = *field;
            e->history = 0.0;
            for (size_t n = e->begin; n < e->end; ++n) {
                const mk_fdtd_ade_term_ *t = &m->term[n];
                e->history += t->coeff->a*t->p + t->coeff->b*t->u;
            }
        } else if (phase == MK_FDTD_POST_E_) {
            double weight = (MK_FDTD_EPS0*s->drive_[e->axis][e->site])/s->dt;
#if defined(MK_MUTATE) && MK_MUTATE == 2405
            weight = -weight;
#endif
            *field -= weight*e->history;
        } else {
            double sum_e = e->old_e + *field;
#if defined(MK_MUTATE) && MK_MUTATE == 2404
            sum_e = 2.0 * *field;
#endif
            for (size_t n = e->begin; n < e->end; ++n) {
                mk_fdtd_ade_term_ *t = &m->term[n];
                double dp = t->coeff->a*t->p + t->coeff->b*t->u + t->k*sum_e;
                if (t->coeff->b != 0.0) t->u = dp - t->u;
                if (t->coeff->a != 0.0) t->p += dp;
            }
        }
    }
}

/* Count the active edge-pole pairs, then fill the exact storage they need. */
static inline int mk_fdtd_ade_edges_(mk_fdtd_ade_ *m, const mk_fdtd *s,
                                     const mk_fdtd_pole *poles, size_t count, int fill)
{
    size_t edges = 0, terms = 0;
    for (int a = 0; a < 3; ++a)
        for (int i = 0; i <= s->n[0]-(a == 0); ++i)
            for (int j = 0; j <= s->n[1]-(a == 1); ++j)
                for (int k = 0; k <= s->n[2]-(a == 2); ++k) {
                    size_t site = mk_fdtd_index(s,i,j,k);
                    if (s->drive_[a][site] == 0.0) continue;
                    int q[3] = {i,j,k};
                    size_t begin = terms;
                    double mass = 0.0;
                    for (size_t n = 0; n < count; ++n) {
                        if (m->coeff[n].k == 0.0) continue;
                        double fraction = mk_fdtd_material_(s,poles[n].fraction,a,q,1.0);
#if defined(MK_MUTATE) && MK_MUTATE == 2407
                        if (fraction > 0.0) fraction = 1.0;
#endif
                        double gain = m->coeff[n].k * fraction;
                        if (gain == 0.0) continue;
                        if (terms >= SIZE_MAX/sizeof *m->term) return 0;
                        if (fill) {
                            m->term[terms].coeff = &m->coeff[n];
                            m->term[terms].k = gain;
                        }
#if defined(MK_MUTATE) && MK_MUTATE == 2406
                        mass = MK_FDTD_EPS0*gain;
#else
                        mass += MK_FDTD_EPS0*gain;
#endif
                        ++terms;
                    }
                    if (terms == begin) continue;
                    if (edges >= SIZE_MAX/sizeof *m->edge || !isfinite(mass)) return 0;
                    if (fill) m->edge[edges] = (mk_fdtd_ade_edge_){
                        .axis=a, .site=site, .begin=begin, .end=terms, .mass=mass
                    };
                    ++edges;
                }
    m->edges = edges;
    m->terms = terms;
    return 1;
}

/* Replace the electric poles before the grid's first step. Coefficients and
   spatial weights are copied. Start each polarization and polarization current
   at zero. A zero count clears the set. A refused replacement preserves it. */
static inline int mk_fdtd_set_poles(mk_fdtd *s, const mk_fdtd_pole *poles, size_t count)
{
    if (!s || !s->storage_ || s->steps || (count && !poles) ||
        count > SIZE_MAX/sizeof(mk_fdtd_ade_coeff_) ||
        count > SIZE_MAX/sizeof(mk_fdtd_pole)) return 0;
    if (count == 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 2410
        return 1;
#else
        return mk_fdtd_bind_(s,&s->material_,(mk_fdtd_effect_){0});
#endif
    }
    mk_fdtd_ade_ *m = calloc(1,sizeof *m);
    if (!m) return 0;
    m->coeff = malloc(count*sizeof *m->coeff);
    if (!m->coeff) goto fail;
    size_t cells = (size_t)s->n[0]*(size_t)s->n[1]*(size_t)s->n[2];
    for (size_t n = 0; n < count; ++n) {
        if (!mk_fdtd_ade_coeff_make_(&m->coeff[n],&poles[n],s->dt)) goto fail;
        if (poles[n].fraction)
            for (size_t j = 0; j < cells; ++j) {
                double f = poles[n].fraction[j];
#if defined(MK_MUTATE) && MK_MUTATE == 2409
                if (!(f >= 0.0 && isfinite(f))) goto fail;
#else
                if (!(f >= 0.0 && f <= 1.0)) goto fail;
#endif
            }
    }
    if (!mk_fdtd_ade_edges_(m,s,poles,count,0)) goto fail;
    if (!m->edges) {
        mk_fdtd_ade_free_(m);
        return mk_fdtd_bind_(s,&s->material_,(mk_fdtd_effect_){0});
    }
    m->edge = malloc(m->edges*sizeof *m->edge);
    m->term = calloc(m->terms,sizeof *m->term);
    if (!m->edge || !m->term || !mk_fdtd_ade_edges_(m,s,poles,count,1)) goto fail;
    if (!mk_fdtd_bind_(s,&s->material_,(mk_fdtd_effect_){
            .ctx=m, .step=mk_fdtd_ade_step_, .release=mk_fdtd_ade_free_, .load=mk_fdtd_ade_load_
        })) goto fail;
    return 1;
fail:
    mk_fdtd_ade_free_(m);
    return 0;
}

#endif
