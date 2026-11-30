/* Full Ozaki call against two plain FP64 loop orders. Plan and allocation are outside the timers; encoding,
   integer products, CRT reconstruction and final rounding are inside. No speed threshold. */
#define _POSIX_C_SOURCE 200809L
#include "../include/mk_ozaki.h"
#include <errno.h>
#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/utsname.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#ifndef BENCH_FLAGS
#define BENCH_FLAGS "unspecified"
#endif

static double seconds(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) { perror("clock_gettime"); exit(2); }
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static void fp64_ijk(size_t n, const double *a, const double *b, double *c)
{
    MK_OMP_(omp parallel for schedule(static))
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            double s = 0;
            for (size_t k = 0; k < n; k++) s += a[i * n + k] * b[k * n + j];
            c[i * n + j] = s;
        }
    }
}

static void fp64_ikj(size_t n, const double *a, const double *b, double *c)
{
    MK_OMP_(omp parallel for schedule(static))
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) c[i * n + j] = 0;
        for (size_t k = 0; k < n; k++) {
            const double x = a[i * n + k];
            for (size_t j = 0; j < n; j++) c[i * n + j] += x * b[k * n + j];
        }
    }
}

static double sample(uint64_t *state)
{
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    return (double)(*state >> 11) * 0x1p-52 - 1;
}

static uint64_t hash(const double *x, size_t n)
{
    uint64_t h = UINT64_C(14695981039346656037);
    for (size_t i = 0; i < n; i++) {
        uint64_t bits;
        memcpy(&bits, x + i, sizeof bits);
        h = (h ^ bits) * UINT64_C(1099511628211);
    }
    return h;
}

static size_t argument(const char *s)
{
    char *end;
    errno = 0;
    const unsigned long long value = strtoull(s, &end, 10);
    if (errno || *s == '-' || !*s || *end || value > SIZE_MAX) {
        fprintf(stderr, "invalid integer argument: %s\n", s);
        exit(2);
    }
    return (size_t)value;
}

int main(int argc, char **argv)
{
    if (argc > 4) { fprintf(stderr, "usage: %s [n [threads [repeats]]]\n", argv[0]); return 2; }
    const size_t n = argc > 1 ? argument(argv[1]) : 256;
    const size_t requested = argc > 2 ? argument(argv[2]) : 0;
    const size_t repeats = argc > 3 ? argument(argv[3]) : 2;
    if (!n || n > 4096 || requested > 1024 || !repeats || repeats > 10) {
        fprintf(stderr, "n must be 1..4096, threads 0..1024, repeats 1..10\n"); return 2;
    }
    int threads = 1;
#ifdef _OPENMP
    omp_set_dynamic(0);
    if (requested) omp_set_num_threads((int)requested);
    threads = omp_get_max_threads();
#else
    if (requested > 1) { fprintf(stderr, "multiple threads need -fopenmp\n"); return 2; }
#endif
    int actual = 1;
    MK_OMP_(omp parallel)
    {
        MK_OMP_(omp single)
        {
#ifdef _OPENMP
            actual = omp_get_num_threads();
#endif
        }
    }
    struct utsname host;
    if (uname(&host)) { perror("uname"); return 2; }
    printf("# state=MEASURED host=%s arch=%s compiler=%s flags=%s requested_threads=%d actual_threads=%d\n",
           host.nodename, host.machine, __VERSION__, BENCH_FLAGS, threads, actual);
    printf("# input=deterministic_uniform[-1,1) seed=88172645463325252 allocation=excluded plan=excluded workspace=excluded zeroing_and_all_call_phases=included\n");
    printf("# mk_linalg_product=not_available\n");
    FILE *cpu = fopen("/proc/cpuinfo", "r");
    if (cpu) {
        char line[512];
        while (fgets(line, sizeof line, cpu)) {
            if (!strncmp(line, "model name", 10)) { printf("# cpu=%s", line); break; }
        }
        fclose(cpu);
    }
    mk_ozaki_plan plan;
    if (mk_ozaki_make_plan(&plan, n)) { fprintf(stderr, "plan failed\n"); return 2; }
    const size_t count = n * n;
    const size_t bytes = mk_ozaki_work_size(&plan, n, n, n, 0);
    double *a = malloc(count * sizeof *a), *b = malloc(count * sizeof *b);
    double *oz = malloc(count * sizeof *oz), *ijk = malloc(count * sizeof *ijk), *ikj = malloc(count * sizeof *ikj);
    void *work = bytes == SIZE_MAX ? NULL : malloc(bytes ? bytes : 1);
    if (!a || !b || !oz || !ijk || !ikj || !work) {
        fprintf(stderr, "allocation or workspace size failed\n");
        free(a); free(b); free(oz); free(ijk); free(ikj); free(work); return 2;
    }
    printf("# channels=%d k_max=%zu workspace_bytes=%zu total_allocated_bytes=%zu\n",
           plan.nmod, plan.k_max, bytes, bytes + 5 * count * sizeof *a);
    uint64_t state = UINT64_C(88172645463325252);
    for (size_t i = 0; i < count; i++) { a[i] = sample(&state); b[i] = sample(&state); }
    const size_t warm = n < 32 ? n : 32;
    fp64_ijk(warm, a, b, ijk);
    fp64_ikj(warm, a, b, ikj);
    if (mk_ozaki_dgemm(&plan, warm, warm, warm, a, warm, b, warm, oz, warm, 0, NULL, NULL, work, bytes)) {
        fprintf(stderr, "warmup failed\n"); free(a); free(b); free(oz); free(ijk); free(ikj); free(work); return 2;
    }
    puts("state\thost\tn\tthreads\trepeat\tmethod\tseconds\tuseful_gflops\tchecksum\tmax_abs_diff_fp64_ijk");
    fflush(stdout);
    uint64_t previous = 0;
    int fail = 0;
    for (size_t rep = 0; rep < repeats; rep++) {
        double elapsed[3];
        for (int step = 0; step < 3; step++) {
            const int which = rep % 2 ? 2 - step : step;
            const double t0 = seconds();
            if (which == 0) fp64_ijk(n, a, b, ijk);
            else if (which == 2) fp64_ikj(n, a, b, ikj);
            else if (mk_ozaki_dgemm(&plan, n, n, n, a, n, b, n, oz, n, 0, NULL, NULL, work, bytes)) {
                fprintf(stderr, "Ozaki call failed\n"); fail = 1; break;
            }
            elapsed[which] = seconds() - t0;
        }
        if (fail) break;
        double error[3] = {0, 0, 0};
        for (size_t i = 0; i < count; i++) {
            if (!isfinite(oz[i]) || !isfinite(ijk[i]) || !isfinite(ikj[i])) fail = 1;
            if (fabs(oz[i] - ijk[i]) > error[1]) error[1] = fabs(oz[i] - ijk[i]);
            if (fabs(ikj[i] - ijk[i]) > error[2]) error[2] = fabs(ikj[i] - ijk[i]);
        }
        const uint64_t bits[3] = {hash(ijk, count), hash(oz, count), hash(ikj, count)};
        if (rep && bits[1] != previous) fail = 1;
        previous = bits[1];
        if (error[1] > 4 * (double)n * (double)n * DBL_EPSILON || bits[0] != bits[2]) fail = 1;
        const char *names[3] = {"fp64_ijk", "ozaki", "fp64_ikj"};
        for (int method = 0; method < 3; method++) {
            printf("MEASURED\t%s\t%zu\t%d\t%zu\t%s\t%.9f\t%.6f\t%016" PRIx64 "\t%.17g\n",
                   host.nodename, n, actual, rep + 1, names[method], elapsed[method],
                   2e-9 * (double)n * (double)n * (double)n / elapsed[method], bits[method], error[method]);
        }
        fflush(stdout);
    }
    fprintf(stderr, "%s benchmark computations; timing is report-only\n", fail ? "FAIL" : "PASS");
    free(a); free(b); free(oz); free(ijk); free(ikj); free(work);
    return fail;
}
