/* At an E edge, a passive midpoint current contributes K(Enew+Eold)
   to the integrated Ampère balance. Sum K from all attached laws before
   dividing. The original grid coefficients remain available for rebinding. */
#ifndef MK_FDTD_LOAD_H
#define MK_FDTD_LOAD_H

#include "mk_fdtd.h"

static inline int mk_fdtd_bind_(mk_fdtd *s, mk_fdtd_effect_ *slot, mk_fdtd_effect_ next)
{
    if (!s || !s->storage_ || s->steps != 0) return 0;
    const mk_fdtd_effect_ *bulk = slot == &s->material_ ? &next : &s->material_;
    const mk_fdtd_effect_ *wall = slot == &s->wall_ ? &next : &s->wall_;
    const mk_fdtd_effect_ *metal = slot == &s->metal_ ? &next : &s->metal_;
    size_t n = 3 * s->sites;
    double *pair = NULL;
    if (bulk->load || wall->load || metal->load) {
        pair = calloc(2*n, sizeof *pair);
        if (!pair) return 0;
        double *mass = pair + n;
        if (bulk->load) bulk->load(bulk->ctx, s, mass);
#if defined(MK_MUTATE) && MK_MUTATE == 2443
        if (wall->load && slot != &s->material_) wall->load(wall->ctx, s, mass);
#else
        if (wall->load) wall->load(wall->ctx, s, mass);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3879
        if (metal->load && slot == &s->metal_) metal->load(metal->ctx, s, mass);
#else
        if (metal->load) metal->load(metal->ctx, s, mass);
#endif
        const double *base_keep = s->storage_ + 6*s->sites;
        const double *base_drive = s->storage_ + 12*s->sites;
        for (size_t i = 0; i < n; ++i) {
            double k = mass[i];
#if !defined(MK_MUTATE) || MK_MUTATE != 2445
            if (!mk_fdtd_passive_(k)) { free(pair); return 0; }
#endif
            pair[i] = base_keep[i];
            mass[i] = base_drive[i];
#if defined(MK_MUTATE) && MK_MUTATE == 2448
            if (k == 0.0) pair[i] = 0.0;
#endif
            if (k == 0.0 || base_drive[i] == 0.0) continue;
            double base = s->dt / base_drive[i];
            double scale = fmax(base,k);
            double b = base/scale, p = k/scale;
            pair[i] = (b*base_keep[i] - p)/(b+p);
#if defined(MK_MUTATE) && MK_MUTATE == 2444
            pair[i] = (b*base_keep[i] + p)/(b+p);
#endif
            mass[i] = base_drive[i] * (b/(b+p));
            if (!mk_fdtd_positive_(mass[i])) { free(pair); return 0; }
        }
    }
    if (slot->release) slot->release(slot->ctx);
    *slot = next;
    free(s->electric_);
    s->electric_ = pair;
    for (int c = 0; c < 3; ++c) {
        size_t u = (size_t)c*s->sites;
        s->keep_[c] = pair ? pair+u : s->storage_+6*s->sites+u;
        s->drive_[c] = pair ? pair+n+u : s->storage_+12*s->sites+u;
    }
    return 1;
}

#endif
