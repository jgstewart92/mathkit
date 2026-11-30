/* mathkit: the squared Euclidean distance transform of a float grid, in place (Felzenszwalb and Huttenlocher 2012: the
   lower envelope of parabolas along each axis, separable). Single precision with breakpoints in double, every step in
   one fixed order. GPU parity with b580kit's bk_edt3 is NOT VERIFIED for this breakpoint correction.
   A grid point's value is 0 at a source
   and a large finite value elsewhere (MK_EDT_FAR, 1e20, is the convention); the result is, per point, the least over
   sources of the squared distance in grid steps plus the source's value. Needs -ffp-contract=off and FLT_EVAL_METHOD 0
   (x86-64, aarch64). Threads (mk_par.h, with -fopenmp): lines are independent, so the grid is the same bit for bit at
   any thread count. Header only, C23.

   mk_edt1_f32         one line.
   mk_edt3_f32         an nx x ny x nz grid (z fastest in memory: point (i ny + j) nz + k) in place, along z, then y, then x.
                       A 2-D grid is nx 1, a 1-D one nx and ny 1; mathkit's own grids, x fastest, n0 x n1 x n2, are
                       mk_edt3_f32(D, n2, n1, n0).
   mk_edt3_label_f32   the same distances, and with each point a label (lab_size bytes: 1, 2, 4 or 8) taken from the source
                       its distance came from: a part or class number for a Voronoi split, or each source's own index for
                       the nearest source's index. Where sources tie, one of them.
   mk_edt3_signed_f32  the signed distance of a mask, negative inside: inside points -(r - 1/2) h, outside points
                       +(r - 1/2) h, r the distance in grid steps to the nearest point of the other kind, so the surface lies
                       halfway between the centres of an inside and an outside point. -INFINITY inside and +INFINITY outside
                       when the grid has no point of the other kind.

   Exactness: each breakpoint is formed in double as (q + v)/2 + (g[q] - g[v])/(2(q - v)), without subtracting
   rounded squares of large indices, and a line
   longer than 4096 also takes its results in double, each rounded to float once.
   With sources at 0, every result under 2^24 is the exact least squared distance, in one, two or three dimensions;
   past 2^24, each pass's result is the nearest float to that pass's exact value. A grid with no source keeps
   MK_EDT_FAR at every point (sides under 2^21). Each grid call returns 0, or -1 for a bad argument (a negative side, a
   NULL array with a point to hold, a value that is not finite: an infinity gives wrong breakpoints and a NaN spreads,
   so use MK_EDT_FAR for "far"; a lab_size other than 1, 2, 4 or 8; h not positive and finite) with the arrays untouched,
   or -1 when scratch memory is refused part way (D and lab then partly transformed); a grid with a zero side returns 0
   whatever its arrays. mk_edt1_f32 returns nothing. In the signed form an h so large or small that a distance leaves
   float's range gives +-infinity or +-0: test h against the grid's size before reading an infinity as "no point of the
   other kind". */
#ifndef MK_EDT_H
#define MK_EDT_H
#include "mk_par.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define MK_EDT_FAR 1e20f /* the value of a point that is not a source */

static inline double mk_edt_bound_(const float *g, int q, int vk)
{
#if defined(MK_MUTATE) && MK_MUTATE == 620
    return ((g[q] + (float)q * q) - (g[vk] + (float)vk * vk)) / (2.0f * q - 2.0f * vk);
#else
    return 0.5 * ((double)q + vk) + ((double)g[q] - (double)g[vk]) / (2.0 * ((double)q - vk));
#endif
}
/* the lower envelope of one line g[0 .. n-1] (n >= 1) and its distances into d (d may not be g); src (n ints, or NULL)
   takes the source each point's distance came from. Scratch: v n ints, z n + 1 floats. Recompute bounds for decisions
   in double, so the public float scratch does not round a crossing onto an integer query. */
static inline void mk_edt_line_(const float *g, float *d, int n, int *v, float *z, int *src)
{
    int k = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 621
    const int wide = 0; /* planted fault: the float result on lines past 4096 */
#else
    const int wide = n > 4096;
#endif
    v[0] = 0, z[0] = -INFINITY, z[1] = INFINITY;
    for (int q = 1; q < n; q++) {
        double s;
        for (;;) {
            const int vk = v[k];
            s = mk_edt_bound_(g, q, vk);
            if (k > 0 && s <= mk_edt_bound_(g, vk, v[k - 1])) k--;
            else break;
        }
        k++, v[k] = q, z[k] = (float)s, z[k + 1] = INFINITY;
    }
    const int last = k;
    k = 0;
    double bound = k < last ? mk_edt_bound_(g, v[k + 1], v[k]) : (double)INFINITY;
    for (int q = 0; q < n; q++) {
#if defined(MK_MUTATE) && MK_MUTATE == 1055
        (void)bound;
        while (z[k + 1] < q) k++; /* planted fault 1055: the walk on the float breakpoints */
#else
        while (bound < (double)q) {
            k++;
            bound = k < last ? mk_edt_bound_(g, v[k + 1], v[k]) : (double)INFINITY;
        }
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 455
        d[q] = (!wide ? (float)(q - v[k]) * (q - v[k]) + g[v[k]] : (float)((double)(q - v[k]) * (q - v[k]) + (double)g[v[k]])) + (q == n / 2 ? 1.0f : 0.0f); /* planted fault: one more mid-line */
#else
        d[q] = !wide ? (float)(q - v[k]) * (q - v[k]) + g[v[k]] : (float)((double)(q - v[k]) * (q - v[k]) + (double)g[v[k]]);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 457
        if (src) src[q] = v[k > 0 ? k - 1 : 0]; /* planted fault: the label of the parabola before */
#else
        if (src) src[q] = v[k];
#endif
    }
}

/* one line: f[0 .. n-1] into d[0 .. n-1] (d may be f). Scratch: g n floats, v n ints, z n + 1 floats. */
static inline void mk_edt1_f32(const float *f, float *d, int n, float *g, int *v, float *z)
{
    if (n <= 0) return;
    for (int q = 0; q < n; q++) g[q] = f[q];
    mk_edt_line_(g, d, n, v, z, NULL);
}

/* one label of ls bytes (1, 2, 4 or 8) */
static inline void mk_edt_lcopy_(unsigned char *to, const unsigned char *from, size_t ls)
{
#if defined(MK_MUTATE) && MK_MUTATE == 458
    if (ls == 2) ls = 1; /* planted fault: two-byte labels lose their high byte */
#endif
    switch (ls) {
    case 1: *to = *from; break;
    case 2: memcpy(to, from, 2); break;
    case 4: memcpy(to, from, 4); break;
    default: memcpy(to, from, 8); break;
    }
}

/* lines of length n, line l starting at (l / per) s1 + (l % per) s2, its points st apart; with lab, each point's label
   (ls bytes) goes with its distance. 1 if scratch was refused. */
static inline int mk_edt_pass_(float *D, unsigned char *lab, size_t ls, long lines, int n, long per, long s1, long s2, long st)
{
    int bad = 0;
    MK_OMP_(omp parallel reduction(| : bad))
    {
        float *w = malloc(sizeof(float) * (3 * (size_t)n + 1)); /* the distances, the line's values, the envelope's bounds */
        int *v = malloc(sizeof(int) * (lab ? 2 : 1) * (size_t)n);
        unsigned char *lw = lab ? malloc(ls * (size_t)n) : NULL;
        if (!w || !v || (lab && !lw)) bad = 1;
        MK_OMP_(omp for schedule(static))
        for (long l = 0; l < lines; l++) {
            if (bad) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 464
            /* planted fault: the lines cut into as many pieces as there are threads, each piece's last line left out */
            {
                const long t_ = MK_PAR_NTHREADS_(), c_ = (lines + t_ - 1) / t_;
                if (l % c_ == c_ - 1 || l == lines - 1) continue;
            }
#endif
            const long o = (l / per) * s1 + (l % per) * s2;
            float *b = D + o, *g = w + n;
            for (int q = 0; q < n; q++) g[q] = b[q * st];
            if (!lab) {
                mk_edt_line_(g, w, n, v, w + 2 * n, NULL);
                for (int q = 0; q < n; q++) b[q * st] = w[q];
                continue;
            }
            unsigned char *lb = lab + o * ls;
            for (int q = 0; q < n; q++) mk_edt_lcopy_(lw + q * ls, lb + q * st * ls, ls);
            int *src = v + n;
            mk_edt_line_(g, w, n, v, w + 2 * n, src);
#if defined(MK_MUTATE) && MK_MUTATE == 469
            for (int q = 0; q < n; q++) b[q * st] = g[src[q]], mk_edt_lcopy_(lb + q * st * ls, lw + src[q] * ls, ls); /* planted fault: the source's value without its distance */
#else
            for (int q = 0; q < n; q++) b[q * st] = w[q], mk_edt_lcopy_(lb + q * st * ls, lw + src[q] * ls, ls);
#endif
        }
        free(w), free(v), free(lw);
    }
    return bad;
}

/* the three passes over an nx x ny x nz grid, labels with them when lab is not NULL */
static inline int mk_edt3_grid_(float *D, unsigned char *lab, size_t ls, int nx, int ny, int nz)
{
    if (nx < 0 || ny < 0 || nz < 0 || (double)nx * ny * nz > 4e18) return -1;
    const long nv = (long)nx * ny * nz;
    if (!nv) return 0;
    if (!D) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 462) /* planted fault: a value that is not finite let through */
    for (long i = 0; i < nv; i++)
        if (!isfinite(D[i])) return -1;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 461
    /* planted fault: along x first and z last */
    if (mk_edt_pass_(D, lab, ls, (long)ny * nz, nx, 1, 1, 0, (long)ny * nz)) return -1;
    if (mk_edt_pass_(D, lab, ls, (long)nx * nz, ny, nz, (long)ny * nz, 1, nz)) return -1;
    return mk_edt_pass_(D, lab, ls, (long)nx * ny, nz, 1, nz, 0, 1) ? -1 : 0;
#else
    if (mk_edt_pass_(D, lab, ls, (long)nx * ny, nz, 1, nz, 0, 1)) return -1;                 /* along z */
    if (mk_edt_pass_(D, lab, ls, (long)nx * nz, ny, nz, (long)ny * nz, 1, nz)) return -1;   /* along y */
    return mk_edt_pass_(D, lab, ls, (long)ny * nz, nx, 1, 1, 0, (long)ny * nz) ? -1 : 0; /* along x */
#endif
}

/* the transform of an nx x ny x nz grid (z fastest in memory) in place, along z, then y, then x */
static inline int mk_edt3_f32(float *D, int nx, int ny, int nz) { return mk_edt3_grid_(D, NULL, 0, nx, ny, nz); }

/* mk_edt3_f32's distances, and lab (nx ny nz labels of lab_size bytes, in place): each point takes the label of the source
   its distance came from */
static inline int mk_edt3_label_f32(float *D, void *lab, size_t lab_size, int nx, int ny, int nz)
{
#if defined(MK_MUTATE) && MK_MUTATE == 463
    if (lab_size > 8) lab_size = 8; /* planted fault: a label over 8 bytes cut to 8 */
#endif
    if (lab_size != 1 && lab_size != 2 && lab_size != 4 && lab_size != 8) return -1;
    if (!lab && nx > 0 && ny > 0 && nz > 0) return -1;
    return mk_edt3_grid_(D, lab, lab_size, nx, ny, nz);
}

/* the signed distance of the mask in (nonzero inside; nx ny nz bytes, z fastest) into S, in units of the grid step h */
static inline int mk_edt3_signed_f32(const unsigned char *in, float *S, int nx, int ny, int nz, double h)
{
    if (nx < 0 || ny < 0 || nz < 0 || (double)nx * ny * nz > 4e18 || !(h > 0 && isfinite(h))) return -1;
    const long nv = (long)nx * ny * nz;
    if (!nv) return 0;
    if (!in || !S) return -1;
    float *T = malloc(sizeof(float) * (size_t)nv);
    if (!T) return -1;
    for (long i = 0; i < nv; i++) S[i] = in[i] ? MK_EDT_FAR : 0, T[i] = in[i] ? 0 : MK_EDT_FAR; /* S: to outside, T: to inside */
    if (mk_edt3_f32(S, nx, ny, nz) || mk_edt3_f32(T, nx, ny, nz)) {
        free(T);
        return -1;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 459
    const double half = 0; /* planted fault: the surface at the centres, not halfway between them */
#else
    const double half = 0.5;
#endif
    for (long i = 0; i < nv; i++) {
        const float d = in[i] ? S[i] : T[i];
#if defined(MK_MUTATE) && MK_MUTATE == 460
        const float r = (float)((sqrt((double)d) - half) * h); /* planted fault: no other kind gives a finite value */
#else
        const float r = d >= MK_EDT_FAR ? INFINITY : (float)((sqrt((double)d) - half) * h);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 456
        S[i] = r; /* planted fault: inside positive */
#else
        S[i] = in[i] ? -r : r;
#endif
    }
    free(T);
    return 0;
}
#endif
