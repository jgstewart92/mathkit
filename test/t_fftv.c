/* mk_fftv.h: against a long-double DFT within its stated bound, both directions, at every n to 520 and at chosen
   lengths to 2^20; its stored twiddles and chirps correctly rounded; refusals; the caller's scratch or its own giving the
   same bits; round trips; agreement with mk_fftm. Built with four values a vector (MK_FFTV_K 4) unless told otherwise, so
   every path runs on any machine: the first pass's lanes along j, the batch's tails. BITS lines (a hash of each length's
   result) let test/check.sh show every form gives the same bits; T_FFTV_NATIVE leaves the count to the target. */
#if !defined(MK_FFTV_K) && !defined(T_FFTV_NATIVE)
#define MK_FFTV_K 4
#endif
#include <stdlib.h>
static int t_nomem; /* the next aligned_alloc of mk_fftv.h fails, as for a caller out of memory */
static void *t_aligned_alloc(size_t al, size_t n)
{
    if (t_nomem) {
        t_nomem = 0;
        return NULL;
    }
    return aligned_alloc(al, n);
}
#define aligned_alloc(al, n) t_aligned_alloc(al, n)
#include "../include/mk_fftv.h"
#undef aligned_alloc
#include "../include/mk_fft.h"
#include "t.h"
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static const long double T_PIL = 3.141592653589793238462643383279502884L;
static long double sinpi_ld(long long j, long long n) /* sin(pi j / n) */
{
    long double sg = 1;
    j %= 2 * n;
    if (j < 0) j += 2 * n;
    if (j >= n) j -= n, sg = -1;
    if (2 * j > n) j = n - j;
    return sg * sinl(T_PIL * (long double)j / (long double)n);
}
static long double cospi_ld(long long j, long long n) { return sinpi_ld(n + 2 * j, 2 * n); }
/* X at the bins ks[0 .. nk), forward (inv 0, e^{-i}) or inverse, in long double */
static void dft_ld(const double complex *x, long n, const long *ks, long nk, int inv, long double *Xr, long double *Xi)
{
    long double *c = malloc(sizeof *c * (size_t)n), *s = malloc(sizeof *s * (size_t)n);
    for (long m = 0; m < n; m++) c[m] = cospi_ld(2 * m, n), s[m] = (inv ? 1 : -1) * sinpi_ld(2 * m, n);
    for (long q = 0; q < nk; q++) {
        long double tr = 0, ti = 0;
        for (long j = 0, idx = 0; j < n; j++, idx = idx + ks[q] < n ? idx + ks[q] : idx + ks[q] - n) {
            const long double xr = creal(x[j]), xi = cimag(x[j]);
            tr += xr * c[idx] - xi * s[idx], ti += xr * s[idx] + xi * c[idx];
        }
        Xr[q] = tr, Xi[q] = ti;
    }
    free(c), free(s);
}
/* mk_fftv at n against dft_ld at every bin (n <= 8192) or at 64 (0, 1, n - 1 and 61 drawn), each direction: r[d][0] the
   largest |error| over 2 eps (log2 n + 4) times the largest |X|, r[d][1] the rms error over eps (log2 n + 4) times the
   rms |X|. 0, or -1 (no plan or a call refused). */
static int fftv_bound(int n, double r[2][2])
{
    mk_fftv p;
    if (mk_fftv_plan(&p, n)) return -1;
    const long nk = n <= 8192 ? n : 64;
    double complex *x = malloc(sizeof *x * (size_t)n), *y = malloc(sizeof *y * (size_t)n), *w = malloc(sizeof *w * (size_t)n);
    long *ks = malloc(sizeof *ks * (size_t)nk);
    long double *Xr = malloc(sizeof *Xr * (size_t)nk), *Xi = malloc(sizeof *Xi * (size_t)nk);
    for (long q = 0; q < nk; q++) ks[q] = n <= 8192 ? q : q == 0 ? 0 : q == 1 ? 1 : q == 2 ? n - 1 : (long)((t_rand() + 1) / 2 * n) % n;
    for (int j = 0; j < n; j++) { const double vr = t_rand(), vi = t_rand(); x[j] = CMPLX(vr, vi); }
    const double b = DBL_EPSILON * (log2((double)n) + 4);
    int bad = 0;
    for (int d = 0; d < 2; d++) {
        memcpy(y, x, sizeof *x * (size_t)n);
        bad |= mk_fftv_c(&p, y, w, d);
        dft_ld(x, n, ks, nk, d, Xr, Xi);
        long double big = 0, s2 = 0, eb = 0, e2 = 0;
        for (long q = 0; q < nk; q++) {
            const long double er = creal(y[ks[q]]) - Xr[q], ei = cimag(y[ks[q]]) - Xi[q], a2 = Xr[q] * Xr[q] + Xi[q] * Xi[q];
            big = fmaxl(big, sqrtl(a2)), s2 += a2, eb = fmaxl(eb, sqrtl(er * er + ei * ei)), e2 += er * er + ei * ei;
        }
        r[d][0] = big > 0 ? (double)(eb / big) / (2 * b) : (double)eb, r[d][1] = s2 > 0 ? (double)sqrtl(e2 / s2) / b : (double)sqrtl(e2);
    }
    mk_fftv_free(&p), free(x), free(y), free(w), free(ks), free(Xr), free(Xi);
    return bad ? -1 : 0;
}
/* how far a stored value lies from e^{-i pi j / n}, in ulps of the exact parts */
static double root_ulps(double complex v, long long j, long long n)
{
    const long double c = cospi_ld(j, n), s = -sinpi_ld(j, n);
    const double uc = c == 0 ? DBL_TRUE_MIN : nextafter(fabs((double)c), INFINITY) - fabs((double)c);
    const double us = s == 0 ? DBL_TRUE_MIN : nextafter(fabs((double)s), INFINITY) - fabs((double)s);
    const double ec = (double)fabsl((long double)creal(v) - c) / uc, es = (double)fabsl((long double)cimag(v) - s) / us;
    return ec > es ? ec : es;
}
static uint64_t fnv(const void *b, size_t nb, uint64_t h)
{
    const unsigned char *c = b;
    for (size_t i = 0; i < nb; i++) h = (h ^ c[i]) * 1099511628211ULL;
    return h;
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void range_rows(void)
{
    double complex a[4] = {-0x1p1022, 0x1p1023, 0x1p1023, 0}, work[4]; /* n 3 of 4: gcc's bounds analysis reads the n 4 path */
    mk_fftv fv;
    int ok = mk_fftv_plan(&fv, 3) == 0;
    if (ok) ok = mk_fftv_c(&fv, a, work, 0) == 0, mk_fftv_free(&fv);
    for (int i = 0; i < 3; i++) ok &= creal(a[i]) == (i ? -0x1.8p1023 : 0x1.8p1023) && cimag(a[i]) == 0;
    CHECK(ok, "mk_fftv, n 3, of (-2^1022, 2^1023, 2^1023): (1.5, -1.5, -1.5) 2^1023 exactly, its sums past the range taken scaled: %a %a %a", creal(a[0]), creal(a[1]), creal(a[2]));
}
int main(void)
{
    /* refusals */
    {
        mk_fftv bad;
        CHECK(mk_fftv_plan(&bad, 0) == -1 && mk_fftv_plan(&bad, -3) == -1 && mk_fftv_plan(&bad, (1 << 29) + 1) == -1 && bad.n == 0 && !bad.tw,
              "mk_fftv_plan refuses n 0, -3 and 2^29 + 1 and leaves the plan empty");
        double complex a[4] = {1, 2, 3, 4}, w[4];
        const int r = mk_fftv_c(&bad, a, w, 0);
        CHECK(r == -1 && a[0] == 1 && a[1] == 2 && a[2] == 3 && a[3] == 4, "mk_fftv_c with an empty plan returns -1 with the data untouched");
        mk_fftv p;
        CHECK(mk_fftv_plan(&p, 4) == 0 && mk_fftv_c(&p, NULL, w, 0) == -1, "mk_fftv_c refuses a NULL array");
        mk_fftv_free(&p);
        CHECK(p.n == 0 && !p.tw, "mk_fftv_free leaves the plan empty");
    }
    /* calls without memory: work NULL and its n values not allocated; a Bluestein length's scratch not allocated */
    {
        mk_fftv p4, pb;
        double complex a[67], a0[67];
        for (int j = 0; j < 67; j++) a[j] = a0[j] = CMPLX(j, -j);
        const int okp = mk_fftv_plan(&p4, 64) == 0 && mk_fftv_plan(&pb, 67) == 0 && !p4.w && pb.w;
        t_nomem = 1;
        const int r4 = okp ? mk_fftv_c(&p4, a, NULL, 0) : 0;
        t_nomem = 1;
        const int rb = okp ? mk_fftv_c(&pb, a, NULL, 1) : 0;
        t_nomem = 0;
        CHECK(okp && r4 == -1 && rb == -1 && memcmp(a, a0, sizeof a) == 0,
              "mk_fftv_c without memory (n 64 with work NULL, the Bluestein length 67) returns -1 with a untouched");
        mk_fftv_free(&p4), mk_fftv_free(&pb);
    }
    /* every n to 520 */
    {
        double wr = 0;
        int wn = 0, okp = 1;
        for (int n = 1; n <= 520; n++) {
            double r[2][2];
            if (fftv_bound(n, r)) { okp = 0; break; }
            for (int d = 0; d < 2; d++)
                for (int k = 0; k < 2; k++)
                    if (r[d][k] > wr) wr = r[d][k], wn = n;
        }
        CHECK(okp && wr <= 1, "mk_fftv at every n to 520, both ways, within 2 eps (log2 n + 4) max|X| and eps (log2 n + 4) rms|X| (worst share %.3f at n %d)", wr, wn);
    }
    /* chosen lengths: powers of 2, 2^a 3^b 5^c 7^d, a radix-2 pass, primes by pairs, Bluestein, odd and 2 times odd */
    {
        static const int ns[] = {1000, 1024, 2048, 4096, 3840, 1080, 1001, 2310, 6006, 4913, 2431, 16807, 46189, 59049, 65536, 65537, 100003, 131074, 248832, 262144, 1000000, 1048576};
        for (size_t i = 0; i < sizeof ns / sizeof *ns; i++) {
            double r[2][2];
            const int okp = fftv_bound(ns[i], r) == 0;
            CHECK(okp && r[0][0] <= 1 && r[0][1] <= 1 && r[1][0] <= 1 && r[1][1] <= 1,
                  "mk_fftv n %d within the bounds: max share %.3f %.3f, rms share %.3f %.3f (forward, inverse)", ns[i], r[0][0], r[1][0], r[0][1], r[1][1]);
        }
    }
    /* twiddles and chirps rounded right */
    {
        static const int ns[] = {1024, 1000, 3840, 59049, 65537, 100003, 1001, 4913};
        double worst = 0;
        long cnt = 0;
        int okp = 1;
        for (size_t i = 0; i < sizeof ns / sizeof *ns; i++) {
            mk_fftv p;
            if (mk_fftv_plan(&p, ns[i])) { okp = 0; break; }
            const long long L = p.L;
            long long sl = 1;
            for (int st = 0; st < p.nf; st++) {
                const long long r = p.f[st], m = L / sl / r;
                const double complex *W = p.tw + p.off[st];
                if (m > 1)
                    for (long long t = 1; t < r; t++)
                        for (long long j = 0; j < m; j++) {
                            const double u = root_ulps(W[(t - 1) * m + j], 2 * (j * t * sl % L), L);
                            worst = u > worst ? u : worst, cnt++;
                        }
                if (r > 8)
                    for (long long k = 0; k < r; k++) {
                        const double u = root_ulps(W[(m > 1 ? m * (r - 1) : 0) + k], 2 * k, r);
                        worst = u > worst ? u : worst, cnt++;
                    }
                sl *= r;
            }
            if (p.w)
                for (long long k = 0; k < p.n; k++) {
                    const double u = root_ulps(p.w[k], k * k % (2LL * p.n), p.n);
                    worst = u > worst ? u : worst, cnt++;
                }
            mk_fftv_free(&p);
        }
        CHECK(okp && worst <= 0.501, "mk_fftv's twiddles and chirps rounded right: within %.4f ulp of each exact part (%ld values in 8 plans; 0.5 is correct rounding)", worst, cnt);
    }
    /* its own scratch gives the same bits; a round trip; mk_fftm's transform; BITS for check.sh */
    {
        static const int ns[] = {1, 2, 3, 4, 5, 7, 8, 12, 16, 30, 64, 97, 120, 243, 1000, 1001, 1024, 3840, 4096, 6006, 16807, 59049, 65537, 100003, 248832};
        int same = 1, okp = 1;
        double rt = 0, dm = 0;
        for (size_t i = 0; i < sizeof ns / sizeof *ns; i++) {
            const int n = ns[i];
            mk_fftv p;
            mk_fftm q;
            if (mk_fftv_plan(&p, n) || mk_fftm_plan(&q, n)) { okp = 0; break; }
            double complex *x = malloc(sizeof *x * (size_t)n), *y = malloc(sizeof *y * (size_t)n), *z = malloc(sizeof *z * (size_t)n);
            double complex *w = malloc(sizeof *w * (size_t)n), *wm = malloc(sizeof *wm * (size_t)n);
            for (int j = 0; j < n; j++) { const double vr = t_rand(), vi = t_rand(); x[j] = CMPLX(vr, vi); }
            uint64_t h = 1469598103934665603ULL;
            for (int d = 0; d < 2; d++) {
                memcpy(y, x, sizeof *x * (size_t)n), memcpy(z, x, sizeof *x * (size_t)n);
                okp &= mk_fftv_c(&p, y, w, d) == 0 && mk_fftv_c(&p, z, NULL, d) == 0;
                same &= memcmp(y, z, sizeof *y * (size_t)n) == 0;
                h = fnv(y, sizeof *y * (size_t)n, h);
                memcpy(z, x, sizeof *x * (size_t)n);
                mk_fftm_c(&q, z, wm, d);
                double big = 0, df = 0;
                for (int j = 0; j < n; j++) big = fmax(big, cabs(z[j])), df = fmax(df, cabs(y[j] - z[j]));
                dm = fmax(dm, big > 0 ? df / big : df);
                if (d == 0) {
                    okp &= mk_fftv_c(&p, y, w, 1) == 0;
                    for (int j = 0; j < n; j++) rt = fmax(rt, cabs(y[j] / n - x[j]));
                }
            }
            printf("BITS fftv n %d %016llx\n", n, (unsigned long long)h);
            mk_fftv_free(&p), mk_fftm_free(&q), free(x), free(y), free(z), free(w), free(wm);
        }
        CHECK(okp && same, "mk_fftv_c with its own scratch gives the bits of the caller's scratch (25 lengths, both ways)");
        CHECK(okp && rt < 1e-14, "mk_fftv forward then inverse / n gives x back at 25 lengths to 248832 (worst %.2g)", rt);
        CHECK(okp && dm < 1e-14, "mk_fftv equals mk_fftm to %.2g of max|X| at 25 lengths (another order of the same sums; both within the bound)", dm);
    }
    range_rows();
    return wrong;
}
