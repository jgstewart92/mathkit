/* Adaptive frequency selection for expensive response samples. Fit the same
   order to nested observations. At each step query the unmeasured frequency
   with the largest entrywise disagreement between successive fits. A fresh
   prediction error and the residual on all data guard the stopping decision. */
#ifndef MK_VFIT_ADAPTIVE_H
#define MK_VFIT_ADAPTIVE_H

#include "mk_vfit_fit.h"

/* The callback fills nout*nin row-major entries at omega in rad/s.
   A nonzero return aborts the fit. */
typedef int (*mk_vfit_sample)(double omega, double complex *out, void *context);

typedef struct {
    int used;
    double change, prediction, residual;
} mk_vfit_sampling;

static inline int mk_vfit_take_(int index, const double *grid, int ngrid, int entries,
        mk_vfit_sample sample, void *context, int *indices, int *position,
        double *omega, double complex *data, double *distance, int *used)
{
    int row = *used;
    if (position[index]) return -1;
    double complex *value = data+(size_t)row*entries;
    if (sample(grid[index],value,context)) {
#if defined(MK_MUTATE) && MK_MUTATE == 2328
        for (int h = 0; h < entries; ++h) value[h] = 0;
#else
        return -1;
#endif
    }
    if (!mk_zlin_finite_(value,entries)) return -1;
    indices[row] = index;
    position[index] = row+1;
    omega[row] = grid[index];
    for (int g = 0; g < ngrid; ++g)
        distance[g] = fmin(distance[g],fabs(grid[g]-grid[index]));
    *used = row+1;
    return 0;
}

/* The departure from the secant of the predicted response exposes curvature
   between adjacent observations. An independent sample there tests a location
   that successive fits can agree on while both miss the response. */
static inline int mk_vfit_witness_(const double *grid, int ngrid, int entries,
        const int *position, const double complex *value, const double *distance)
{
    int left = 0, pick = -1;
    double best = -1;
    for (int right = 1; right < ngrid; ++right) if (position[right]) {
        for (int g = left+1; g < right; ++g) {
            double t = (grid[g]-grid[left])/(grid[right]-grid[left]), score = 0;
            for (int h = 0; h < entries; ++h) {
                double complex chord = (1-t)*value[(size_t)left*entries+h] +
                                          t*value[(size_t)right*entries+h];
                score = fmax(score,cabs(value[(size_t)g*entries+h]-chord));
            }
            if (score > best || (score == best && (pick < 0 || distance[g] > distance[pick]))) {
                best = score;
                pick = g;
            }
        }
        left = right;
    }
    return pick;
}

/* The grid is strictly increasing and nonnegative. Initial points are uniform
   in grid index and include the endpoints. Bootstrap and exact ties choose
   the point farthest in angular frequency from any measurement. Each fit uses
   the supplied initial m->pole; d/e storage enables those fitted terms.
   A successful final withheld sample is counted and kept out of training.
   indices[limit] records successful acquisitions in order, including on
   failure. The report gives absolute entrywise maxima. Return 0 if the
   observed residual, model change and a withheld sample at the largest
   secant departure meet tolerance. On a fully observed grid the measured
   residual alone decides. A missing change or prediction is +infinity.
   Return 1 on budget exhaustion (both statuses publish the latest fit),
   -1 on error (model preserved). A finite
   candidate grid and two agreeing models cannot certify unsampled behavior. */
static inline int mk_vfit_adaptive(mk_vfit_model *m, const double *grid, int ngrid,
        int initial, int limit, int steps, int relaxed, double tolerance,
        mk_vfit_sample sample, void *context, int *indices, mk_vfit_sampling *report)
{
    if (!report) return -1;
    *report = (mk_vfit_sampling){0, HUGE_VAL, HUGE_VAL, HUGE_VAL};
    if (!mk_vfit_shape_(m) || !grid || !indices || !sample || initial < 2 ||
        initial > limit || limit > ngrid || !isfinite(tolerance) || tolerance < 0 ||
        steps < 0 || (relaxed != 0 && relaxed != 1)) return -1;
    int entries = m->nout*m->nin;
    if (!mk_zlin_shape_(ngrid,entries)) return -1;
    for (int g = 0; g < ngrid; ++g)
        if (!isfinite(grid[g]) || grid[g] < 0 ||
#if defined(MK_MUTATE) && MK_MUTATE == 2329
            (g && grid[g] < grid[g-1])) return -1;
#else
            (g && grid[g] <= grid[g-1])) return -1;
#endif

    mk_vfit_work work = {0};
    if (mk_vfit_work_init(&work,m,limit)) return -1;
    int status = -1;
    int *position = calloc((size_t)ngrid,sizeof *position);
    double *distance = malloc((size_t)ngrid*sizeof *distance);
    double *omega = malloc((size_t)limit*sizeof *omega);
    double complex *data = malloc((size_t)limit*entries*sizeof *data);
    double complex *last = malloc((size_t)ngrid*entries*sizeof *last);
    mk_vfit_model next = {m->order,m->nout,m->nin,NULL,NULL,NULL,NULL};
    if (m->order) {
        next.pole = malloc((size_t)m->order*sizeof *next.pole);
        next.residue = malloc((size_t)m->order*entries*sizeof *next.residue);
    }
    if (m->d) next.d = malloc((size_t)entries*sizeof *next.d);
    if (m->e) next.e = malloc((size_t)entries*sizeof *next.e);
    if (!position || !distance || !omega || !data || !last ||
        (m->order && (!next.pole || !next.residue)) || (m->d && !next.d) ||
        (m->e && !next.e)) goto finish;

    for (int g = 0; g < ngrid; ++g) distance[g] = HUGE_VAL;
    for (int j = 0; j < initial; ++j) {
        int index = (int)(((uint64_t)j*(ngrid-1)+(initial-1)/2)/(initial-1));
        if (mk_vfit_take_(index,grid,ngrid,entries,sample,context,indices,position,
                          omega,data,distance,&report->used)) goto finish;
    }
    for (;;) {
        int used = report->used, have_last = used > initial;
        if (m->order) memcpy(next.pole,m->pole,(size_t)m->order*sizeof *m->pole);
        if (mk_vfit_fit(&next,used,omega,data,steps,relaxed,&work)) goto finish;
        int pick = -1;
        double best = -HUGE_VAL, change = 0, residual = 0;
        for (int g = 0; g < ngrid; ++g) {
            double discrepancy = 0;
            for (int h = 0; h < entries; ++h) {
                double complex value = mk_vfit_entry_(&next,h,(double complex)I*grid[g]);
                if (!mk_vfit_finite_(value)) goto finish;
                size_t j = (size_t)g*entries+h;
                if (have_last) discrepancy = fmax(discrepancy,cabs(value-last[j]));
                last[j] = value;
                if (position[g]) {
                    size_t obs = (size_t)(position[g]-1)*entries+h;
                    residual = fmax(residual,cabs(value-data[obs]));
                }
            }
            change = fmax(change,discrepancy);
            if (position[g]) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 2323
            discrepancy = -discrepancy;
#endif
            if (discrepancy > best || (discrepancy == best &&
                                      (pick < 0 || distance[g] > distance[pick]))) {
                best = discrepancy;
                pick = g;
            }
        }
        report->change = have_last ? change : HUGE_VAL;
        report->residual = residual;
        int converged = used == ngrid || (have_last && change <= tolerance &&
                                         report->prediction <= tolerance);
#if defined(MK_MUTATE) && MK_MUTATE == 2324
        converged = 1;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2325
        (void)residual;
#else
        converged = converged && residual <= tolerance;
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 2326)
        if (converged && used < ngrid) {
            converged = 0;
            if (used < limit) {
                int check = mk_vfit_witness_(grid,ngrid,entries,position,last,distance);
                if (check < 0 || mk_vfit_take_(check,grid,ngrid,entries,sample,context,
                        indices,position,omega,data,distance,&report->used)) goto finish;
                double observed = 0;
                for (int h = 0; h < entries; ++h)
                    observed = fmax(observed,cabs(last[(size_t)check*entries+h]-
                                                 data[(size_t)used*entries+h]));
                report->prediction = observed;
                report->residual = fmax(residual,observed);
                if (observed > tolerance) continue;
                converged = 1;
            }
        }
#endif
        if (converged || used == limit) {
#if defined(MK_MUTATE) && MK_MUTATE == 2327
            status = 0;
#else
            status = converged ? 0 : 1;
#endif
            if (m->order) {
                memcpy(m->pole,next.pole,(size_t)m->order*sizeof *m->pole);
                memcpy(m->residue,next.residue,(size_t)m->order*entries*sizeof *m->residue);
            }
            if (m->d) memcpy(m->d,next.d,(size_t)entries*sizeof *m->d);
            if (m->e) memcpy(m->e,next.e,(size_t)entries*sizeof *m->e);
            break;
        }
        if (pick < 0 || mk_vfit_take_(pick,grid,ngrid,entries,sample,context,
                indices,position,omega,data,distance,&report->used)) goto finish;
        double prediction = 0;
        for (int h = 0; h < entries; ++h)
            prediction = fmax(prediction,cabs(last[(size_t)pick*entries+h]-
                                              data[(size_t)used*entries+h]));
        report->prediction = prediction;
    }
finish:
    free(next.e); free(next.d); free(next.residue); free(next.pole);
    free(last); free(data); free(omega); free(distance); free(position);
    mk_vfit_work_free(&work);
    return status;
}

#endif
