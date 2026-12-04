/* Field pack and the zstd CLI, each in a fresh single-threaded process.
   Build: cc -O3 -std=c23 -ffp-contract=off test/bench_fpack.c -lm -o bench_fpack
   Run: ./bench_fpack [all|smooth|noisy|mostly-zero|shock|decimal [repeats [seed]]]
   All sizes, signals, bounds and seeds are MADE UP benchmark fixtures. Pass 0
   is a warm-up. Timers include process startup, reading and writing. Generation
   and full decoded-data checks are outside both timers. Linux uses RAM files;
   other POSIX systems use temporary files in the working directory. */
#define _GNU_SOURCE
#define _POSIX_C_SOURCE 200809L
#include "../include/mk_fpack.h"
#include "../include/mk_lod_sha256.h"
#include "../include/mk_rng.h"
#include <errno.h>
#include <fcntl.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <spawn.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef __linux__
#include <sys/mman.h>
#endif
#include <sys/stat.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

extern char **environ;

enum { SMOOTH, NOISY, SPARSE, SHOCK, DECIMAL, NFIELDS };
enum { EXACT, ABSOLUTE, RELATIVE, ZSTD_1, ZSTD_3, ZSTD_19, NMETHODS };
static const struct fixture { char *name; int type, ndim; size_t shape[3]; } fields[NFIELDS] = {
    {"smooth",     MK_FPACK_F64, 3, {64, 64, 64}},
    {"noisy",      MK_FPACK_F32, 3, {128, 64, 64}},
    {"mostly-zero",MK_FPACK_F64, 2, {512, 512, 1}},
    {"shock",      MK_FPACK_F32, 2, {1024, 512, 1}},
    {"decimal",    MK_FPACK_F64, 1, {262144, 1, 1}}
};
static char *const methods[] = {"fpack-exact", "fpack-abs", "fpack-rel", "zstd-1", "zstd-3", "zstd-19"};

static void fail(const char *s) { fprintf(stderr, "%s\n", s); exit(2); }
static void sysfail(const char *s) { perror(s); exit(2); }

static size_t count(const struct fixture *f) { return f->shape[0] * f->shape[1] * f->shape[2]; }
static size_t width(const struct fixture *f) { return f->type == MK_FPACK_F64 ? sizeof(double) : sizeof(float); }
static double bound(int method) { return method == ABSOLUTE || method == RELATIVE ? 1e-3 : 0.0; }

static void generate(int field, uint64_t seed, void *data)
{
    const struct fixture *f = fields + field;
    mk_rng rng;
    mk_rng_seed2(&rng, seed, (uint64_t)field);
    int cents = 2100;
    size_t i = 0;
    for (size_t z = 0; z < f->shape[2]; ++z)
        for (size_t y = 0; y < f->shape[1]; ++y)
            for (size_t x = 0; x < f->shape[0]; ++x, ++i) {
                double X = (double)x / (double)f->shape[0], Y = (double)y / (double)f->shape[1];
                double Z = (double)z / (double)f->shape[2], v;
                switch (field) {
                case SMOOTH: v = sin(4.0*X + 1.25*Y)*cos(2.0*Z) + 0.1*(X*X + Y*Z); break;
                case NOISY: v = 2.0*mk_rng_u53(&rng) - 1.0; break;
                case SPARSE:
                    if (mk_rng_below(&rng, 64) == 0) v = 2.0*mk_rng_u53(&rng) - 1.0;
                    else v = i % 1024 == 0 ? -0.0 : 0.0;
                    break;
                case SHOCK:
                    v = X < 0.25 + 0.5*Y + 0.06*sin(6.0*Y)
                        ? 0.2 + 0.05*Y - 0.025*X : 1.0 + 0.125*Y + 0.1*X;
                    break;
                default:
                    cents += (int)mk_rng_below(&rng, 5) - 2;
                    v = (double)cents / 100.0;
                    break;
                }
                if (f->type == MK_FPACK_F64) ((double *)data)[i] = v;
                else ((float *)data)[i] = (float)v;
            }
}

/* Return n on success or the first bad element. Signed zero and exceptions
   take the bitwise path in all modes. The finite comparison uses long double. */
static size_t verify(int type, int method, const void *raw, const void *decoded, size_t n,
                     long double *max_abs, long double *max_rel)
{
    size_t w = type == MK_FPACK_F64 ? sizeof(double) : sizeof(float);
    *max_abs = *max_rel = 0;
    for (size_t i = 0; i < n; ++i) {
        long double x = type == MK_FPACK_F64 ? (long double)((const double *)raw)[i]
                                              : (long double)((const float *)raw)[i];
        if (bound(method) == 0 || !isfinite(x) || x == 0) {
            if (memcmp((const char *)raw+i*w, (const char *)decoded+i*w, w)) return i;
            continue;
        }
        long double y = type == MK_FPACK_F64 ? (long double)((const double *)decoded)[i]
                                              : (long double)((const float *)decoded)[i];
        long double e = fabsl(y-x), r = e/fabsl(x);
        if (!isfinite(y) || e > (long double)bound(method) * (method == RELATIVE ? fabsl(x) : 1.0L))
            return i;
        if (e > *max_abs) *max_abs = e;
        if (r > *max_rel) *max_rel = r;
    }
    return n;
}

static size_t file_size(int fd)
{
    struct stat st;
    if (fstat(fd, &st)) sysfail("fstat");
    if (st.st_size < 0 || (uintmax_t)st.st_size > SIZE_MAX) fail("invalid file size");
    return (size_t)st.st_size;
}

static int field_file(void)
{
#ifdef __linux__
    int fd = memfd_create("field-benchmark", MFD_CLOEXEC);
    if (fd < 0) sysfail("memfd_create");
#else
    char name[] = "field-benchmark.XXXXXX";
    int fd = mkstemp(name);
    if (fd < 0 || unlink(name) || fcntl(fd, F_SETFD, FD_CLOEXEC) < 0) sysfail("temporary file");
#endif
    return fd;
}

static void codec_io(int field, int method, int encode)
{
    const struct fixture *f = fields + field;
    size_t w = width(f), bytes = count(f)*w, in_size = file_size(STDIN_FILENO);
    if (!in_size || (encode && in_size != bytes)) fail("field input length mismatch");
    void *input = malloc(in_size), *samples = encode ? input : malloc(bytes);
    if (!input || !samples) sysfail("malloc");
    if (fread(input, 1, in_size, stdin) != in_size) fail("short field input");
    mk_fpack_view v = {samples, bytes, 0, {(ptrdiff_t)w, (ptrdiff_t)(w*f->shape[0]),
                                          (ptrdiff_t)(w*f->shape[0]*f->shape[1])}};
    mk_fpack_spec spec = {f->type, f->ndim, method == RELATIVE ? MK_FPACK_REL : MK_FPACK_ABS,
                          {f->shape[0], f->shape[1], f->shape[2]}, bound(method)};
    mk_fpack_buf out = {0};
    int rc = encode ? mk_fpack_encode(&spec, &v, &out) : mk_fpack_decode(input, in_size, &v);
    if (rc) { fprintf(stderr, "field codec returned %d\n", rc); exit(2); }
    const void *output = encode ? (const void *)out.data : samples;
    size_t size = encode ? out.size : bytes;
    if (!size || fwrite(output, 1, size, stdout) != size || fflush(stdout)) fail("short field output");
    free(out.data);
    if (!encode) free(samples);
    free(input);
}

static void spawn_check(int rc)
{
    if (rc) { errno = rc; sysfail("spawn"); }
}

static double timed(char *const args[], int input, int output)
{
    if (lseek(input, 0, SEEK_SET) < 0 || lseek(output, 0, SEEK_SET) < 0 || ftruncate(output, 0))
        sysfail("rewind files");
    posix_spawn_file_actions_t io;
    spawn_check(posix_spawn_file_actions_init(&io));
    spawn_check(posix_spawn_file_actions_adddup2(&io, input, STDIN_FILENO));
    spawn_check(posix_spawn_file_actions_adddup2(&io, output, STDOUT_FILENO));
    struct timespec a, b;
    pid_t child, ended;
    int status;
    if (clock_gettime(CLOCK_MONOTONIC, &a)) sysfail("clock_gettime");
    spawn_check(posix_spawnp(&child, args[0], &io, NULL, args, environ));
    do { ended = waitpid(child, &status, 0); } while (ended < 0 && errno == EINTR);
    if (ended != child) sysfail("waitpid");
    if (clock_gettime(CLOCK_MONOTONIC, &b)) sysfail("clock_gettime");
    if (!WIFEXITED(status) || WEXITSTATUS(status)) fail("codec process failed");
    spawn_check(posix_spawn_file_actions_destroy(&io));
    return (double)(b.tv_sec-a.tv_sec) + 1e-9*(double)(b.tv_nsec-a.tv_nsec);
}

static void measure(char *program, int field, int repeats, uint64_t seed)
{
    const struct fixture *f = fields + field;
    size_t n = count(f), bytes = n*width(f);
    int raw = field_file(), packed = field_file(), decoded = field_file();
    void *src = malloc(bytes), *dst = malloc(bytes);
    if (!src || !dst) sysfail("malloc");
    generate(field, seed, src);
    if (pwrite(raw, src, bytes, 0) != (ssize_t)bytes) fail("short fixture write");
    unsigned char digest[32];
    char hex[65];
    mk_lod_digest_(src, bytes, digest);
    for (size_t i = 0; i < sizeof digest; ++i) snprintf(hex+2*i, 3, "%02x", (unsigned)digest[i]);
    char pledge[64];
    snprintf(pledge, sizeof pledge, "--stream-size=%zu", bytes);
    char *levels[] = {"-1", "-3", "-19"};
    for (int pass = 0; pass <= repeats; ++pass) {
        for (int j = 0; j < NMETHODS; ++j) {
            int m = (pass % NMETHODS + j) % NMETHODS;
            char *fc[] = {program, "--encode", f->name, methods[m], NULL};
            char *fd[] = {program, "--decode", f->name, methods[m], NULL};
            char *zc[] = {"zstd", "-q", "-c", "--single-thread", pledge, NULL, NULL};
            char *zd[] = {"zstd", "-q", "-d", "-c", "--single-thread", NULL};
            if (m >= ZSTD_1) zc[5] = levels[m-ZSTD_1];
            double enc = timed(m < ZSTD_1 ? fc : zc, raw, packed);
            size_t stored = file_size(packed);
            if (!stored) fail("empty encoded file");
            double dec = timed(m < ZSTD_1 ? fd : zd, packed, decoded);
            if (file_size(decoded) != bytes || pread(decoded, dst, bytes, 0) != (ssize_t)bytes)
                fail("decoded length mismatch");
            long double max_abs, max_rel;
            size_t ok = verify(f->type, m, src, dst, n, &max_abs, &max_rel);
            if (ok != n) {
                fprintf(stderr, "%s %s pass %d FAIL at element %zu of %zu\n", f->name, methods[m], pass, ok, n);
                exit(1);
            }
            double mib = (double)bytes / 1048576.0;
            printf("%s\t%s\t%zux%zux%zu\t%" PRIu64 "\t%s\t%s\t%.9g\t%d\t%zu\t%zu\t%.9g\t"
                   "%.9f\t%.9f\t%.4f\t%.4f\t%zu\t%.21Lg\t%.21Lg\n",
                   f->name, f->type == MK_FPACK_F64 ? "f64" : "f32",
                   f->shape[0], f->shape[1], f->shape[2], seed, hex, methods[m], bound(m), pass, bytes, stored,
                   (double)bytes/(double)stored, enc, dec, mib/enc, mib/dec, ok, max_abs, max_rel);
            if (fflush(stdout)) sysfail("benchmark output");
        }
    }
    free(src); free(dst);
    if (close(raw) || close(packed) || close(decoded)) sysfail("close");
}

static uint64_t number(const char *s)
{
    char *end;
    errno = 0;
    uintmax_t v = strtoumax(s, &end, 0);
    if (errno || *s < '0' || *s > '9' || *end || v > UINT64_MAX) fail("invalid unsigned integer");
    return (uint64_t)v;
}

int main(int argc, char **argv)
{
    int codec_call = argc == 4 && (!strcmp(argv[1], "--encode") || !strcmp(argv[1], "--decode"));
    char *wanted = argc > 1 ? argv[codec_call ? 2 : 1] : "all";
    int field = 0;
    while (field < NFIELDS && strcmp(wanted, fields[field].name)) ++field;
    if (codec_call && field < NFIELDS) {
        int m = 0;
        while (m < ZSTD_1 && strcmp(argv[3], methods[m])) ++m;
        if (m == ZSTD_1) fail("unknown field pack mode");
        codec_io(field, m, !strcmp(argv[1], "--encode"));
        return 0;
    }
    if (argc > 4 || (field == NFIELDS && strcmp(wanted, "all")))
        fail("usage: bench_fpack [all|smooth|noisy|mostly-zero|shock|decimal [repeats [seed]]]");
    uint64_t repeats = argc > 2 ? number(argv[2]) : 5, seed = argc > 3 ? number(argv[3]) : 42;
    if (!repeats || repeats >= INT_MAX) fail("repeat count out of range");
    puts("field\ttype\tshape\tseed\traw_sha256\tmethod\tbound\tpass\traw_bytes\tpacked_bytes\tratio\t"
         "encode_s\tdecode_s\tencode_MiB_s\tdecode_MiB_s\tvalues_checked\tmax_abs\tmax_rel");
    for (int i = 0; i < NFIELDS; ++i)
        if (field == i || field == NFIELDS) measure(argv[0], i, (int)repeats, seed);
    return ferror(stdout) ? 2 : 0;
}
