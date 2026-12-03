/* Compare refactoring every step with reusing the factor from the same circuit.
   All circuit values and drive signals here are MADE UP numerical fixtures.
   The last node is resistive. Closing its shunt changes the load without
   imposing a voltage jump across a capacitor. */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static size_t requests, releases, factors;
static inline void *count_malloc(size_t n) { ++requests; return malloc(n); }
static inline void *count_calloc(size_t n, size_t width) { ++requests; return calloc(n, width); }
static inline void *count_realloc(void *p, size_t n) { ++requests; return realloc(p, n); }
static inline void count_free(void *p) { ++releases; free(p); }
#define malloc count_malloc
#define calloc count_calloc
#define realloc count_realloc
#define free count_free
#include "../include/mk_linalg.h"
static int count_lu(double *a, int n, int *piv)
{
    ++factors;
    return mk_lu(a, n, piv);
}
#define mk_lu count_lu
#include "../include/mk_mna.h"
#undef mk_lu
#undef free
#undef realloc
#undef calloc
#undef malloc

enum { max_nodes = 50, max_parts = 2 * max_nodes };
typedef struct {
    mk_mna_element part[max_parts];
    unsigned char sw[max_parts];
    int count, shunt;
    double offset, frequency;
} ladder;

static const double base_h = 0x1p-16;
static volatile mk_mna_report sample_report;

static double drive(double t, void *context)
{
    const ladder *l = context;
    const double tau = 6.2831853071795864769;
    return l->offset + 0.78 * sin(tau * l->frequency * t) + 0.31 * cos(tau * 83.0 * t);
}

/* The two plans get precisely these same connections, values and source. */
static void make_ladder(ladder *l, int nodes, int held)
{
    *l = (ladder){0};
    l->offset = held ? 0.81 : 1.29;
    l->frequency = held ? 811.0 : 337.0;
    l->part[l->count++] = (mk_mna_element){.kind = MK_MNA_V, .p = 1, .wave = drive, .ctx = l};
    for (int p = 2; p <= nodes; ++p) {
        const double r = (33.0 + 7.0 * (p % 9)) * (held ? 1.25 : 1.0);
        l->part[l->count++] = (mk_mna_element){.kind = MK_MNA_R, .p = p - 1, .n = p, .value = r};
        if (p != nodes) {
            const double c = (1.0 + 0.5 * (p % 5)) * (held ? 0.8e-6 : 1.0e-6);
            l->part[l->count++] = (mk_mna_element){.kind = MK_MNA_C, .p = p, .value = c};
        }
    }
    l->part[l->count++] = (mk_mna_element){.kind = MK_MNA_R, .p = nodes, .value = 120.0};
    l->shunt = l->count;
    l->part[l->count++] = (mk_mna_element){.kind = MK_MNA_SWITCH, .p = nodes};
}

static const char *method_name(int method)
{
    return method == MK_MNA_TRAP ? "trap" : "bdf2";
}

static int start(mk_mna *s, int nodes, ladder *l, int backend)
{
    const int init = mk_mna_init(s, nodes, l->part, l->count, backend);
    if (init) return init;
    return mk_mna_dc(s, 0.0, NULL);
}

static double seconds(clockid_t clock)
{
    struct timespec ts;
    if (clock_gettime(clock, &ts)) { perror("clock_gettime"); exit(2); }
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int timing(int nodes, int method, int backend, int steps)
{
    ladder l;
    mk_mna s = {0};
    mk_mna_report rep;
    make_ladder(&l, nodes, 0);
    const size_t before_setup = requests;
    int rc = start(&s, nodes, &l, backend);
    const size_t before_steps = requests, free_start = releases;
    double sum = 0.0;
    for (int i = 0; !rc && i < 8; ++i)
        rc = mk_mna_step(&s, base_h, method, l.sw, 0, NULL, &rep);
    const size_t factor_start = factors;
    const double wall0 = seconds(CLOCK_MONOTONIC), cpu0 = seconds(CLOCK_PROCESS_CPUTIME_ID);
    for (int i = 0; !rc && i < steps; ++i) {
        rc = mk_mna_step(&s, base_h, method, l.sw, 0, NULL, &rep);
        if (!rc) {
            sample_report = rep;
            sum += s.x[nodes - 1] + s.current[0];
        }
    }
    const double cpu = seconds(CLOCK_PROCESS_CPUTIME_ID) - cpu0, wall = seconds(CLOCK_MONOTONIC) - wall0;
    const size_t timed_factors = factors - factor_start;
    const size_t setup = before_steps - before_setup, alloc = requests - before_steps, freed = releases - free_start;
    mk_mna_free(&s);
    if (rc || !setup || alloc || freed || !isfinite(sum) || !(wall > 0.0) || !(cpu > 0.0)) {
        fprintf(stderr, "timing failed at %d nodes, %s, status %d, allocation calls %zu/%zu, frees %zu\n",
                nodes, method_name(method), rc, setup, alloc, freed);
        return 1;
    }
    printf("TIME\t%d\t%s\t%s\t%d\t%.17g\t%.3f\t%.3f\t%zu\t%zu\t%zu\t%zu\t%.17g\n",
           nodes, method_name(method), backend == MK_MNA_FIXED ? "fixed" : "dense",
           steps, base_h, 1e9 * wall / steps, 1e9 * cpu / steps, setup, alloc, freed, timed_factors, sum);
    return 0;
}

typedef struct {
    double vmin, vmax, imin, imax, dv, di;
} errors;

static int compare_values(const mk_mna *dense, const mk_mna *fixed, int nodes, const ladder *l, errors *e)
{
    for (int p = 0; p < nodes; ++p) {
        const double a = dense->x[p], b = fixed->x[p];
        if (!isfinite(a) || !isfinite(b)) return 1;
        e->dv = fmax(e->dv, fabs(a - b));
        e->vmin = fmin(e->vmin, a);
        e->vmax = fmax(e->vmax, a);
    }
    for (int k = 0; k < l->count; ++k) {
        const double a = dense->current[k], b = fixed->current[k];
        if (!isfinite(a) || !isfinite(b)) return 1;
        e->di = fmax(e->di, fabs(a - b));
        e->imin = fmin(e->imin, a);
        e->imax = fmax(e->imax, a);
    }
    return 0;
}

static int accuracy(int nodes, int method, int held)
{
    enum { steps = 257 };
    ladder l;
    mk_mna a = {0}, b = {0};
    mk_mna_report rep;
    make_ladder(&l, nodes, held);
    int ra = start(&a, nodes, &l, MK_MNA_DENSE);
    int rb = start(&b, nodes, &l, MK_MNA_FIXED);
    const size_t alloc_start = requests, free_start = releases;
    errors e = {INFINITY, -INFINITY, INFINITY, -INFINITY, 0.0, 0.0};
    int bad = ra || rb, events = 0;
    size_t dense_factors = 0, fixed_factors = 0;
    double hmin = INFINITY, hmax = 0.0;
    for (int i = 0; i < steps && !bad; ++i) {
        const double hs[4] = {0.5, 1.0, 2.0, 1.0};
        const double h = held ? base_h * hs[(i / 7) % 4] : base_h;
        hmin = fmin(hmin, h);
        hmax = fmax(hmax, h);
        int event = 0;
        if (held && i % 41 == 19) {
            l.sw[l.shunt] ^= 1u;
            event = 1;
        }
        if (held && i % 59 == 23) {
            l.offset = 0.81 + (i % 2 ? 0.42 : -0.16);
            event = 1;
        }
        events += event;
        const size_t before = factors;
        ra = mk_mna_step(&a, h, method, l.sw, event, NULL, &rep);
        const size_t middle = factors;
        rb = mk_mna_step(&b, h, method, l.sw, event, NULL, &rep);
        dense_factors += middle - before;
        fixed_factors += factors - middle;
        bad = ra || rb || compare_values(&a, &b, nodes, &l, &e);
    }
    const size_t alloc = requests - alloc_start, freed = releases - free_start;
    mk_mna_free(&b);
    mk_mna_free(&a);
    if (bad || alloc || freed || (held && !events)) {
        fprintf(stderr, "comparison failed at %d nodes, %s, dense status %d, fixed status %d, allocations %zu, frees %zu\n",
                nodes, method_name(method), ra, rb, alloc, freed);
        return 1;
    }
    printf("ERROR\t%d\t%s\t%s\t%d\t%d\t%d\t%zu\t%zu\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n",
           nodes, method_name(method), held ? "held" : "uniform", steps, l.count, events, dense_factors, fixed_factors,
           hmin, hmax, e.vmin, e.vmax, e.imin, e.imax, e.dv, e.di);
    /* A reused factor is the same floating-point factor of the same matrix. */
    return e.dv != 0.0 || e.di != 0.0;
}

int main(int argc, char **argv)
{
    setvbuf(stdout, NULL, _IOLBF, 0);
    int steps = 3000;
    if (argc > 2) return 2;
    if (argc == 2) {
        char *end;
        errno = 0;
        const long n = strtol(argv[1], &end, 10);
        if (errno || *end || n < 1 || n > INT_MAX) return 2;
        steps = (int)n;
    }
    const int sizes[] = {10, 50}, methods[] = {MK_MNA_TRAP, MK_MNA_BDF2};
    for (int j = 0; j < 2; ++j) {
        for (int k = 0; k < 2; ++k) {
            const int nodes = sizes[j], method = methods[k];
            if (accuracy(nodes, method, 0) || accuracy(nodes, method, 1) ||
                timing(nodes, method, MK_MNA_DENSE, steps) || timing(nodes, method, MK_MNA_FIXED, steps)) return 1;
        }
    }
    return 0;
}
