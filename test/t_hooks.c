/* Rows that replace a library call for the headers included here: malloc failing at its n-th call, returning NULL for
   size 0 or filling what it hands out with 0xA5; memcpy ending the process (in a child); mk_rvar's random draws fixed
   (a Gaussian of 0, a uniform of 1/2). mk_fft3_c refusing at each of its allocations with the data untouched; the
   empty integrators and solvers without allocating; mk_sepvol's starting state kept under a negative crush threshold;
   mk_snet_build's first relaxation pass at INT_MAX iterations; mk_rvar's beta, Dirichlet and gamma at shapes and
   scales past the range. */
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
static int hk_fail_at, hk_calls, hk_zero_null, hk_poison, hk_stop_copy;
static void *hk_malloc(size_t n)
{
    hk_calls++;
    if (hk_calls == hk_fail_at || (hk_zero_null && n == 0)) return NULL;
    void *p = malloc(n);
    if (p && hk_poison) memset(p, 0xA5, n);
    return p;
}
static void *hk_memcpy(void *a, const void *b, size_t n)
{
    if (hk_stop_copy) _Exit(0);
    return memcpy(a, b, n);
}
#define malloc hk_malloc
#define MK_SEPVOL_CRUSH (-1.0)
#include "../include/mk_fft.h"
#include "../include/mk_ode.h"
#include "../include/mk_sparse.h"
#include "../include/mk_sepvol.h"
#define memcpy hk_memcpy
#include "../include/mk_snet.h"
#undef memcpy
#undef malloc
#include "../include/mk_rng.h"
static double hk_gauss(mk_rng *g) { (void)g; return 0; }
static double hk_u01(mk_rng *g) { (void)g; return 0.5; }
#define mk_rng_gauss hk_gauss
#define mk_rng_u01 hk_u01
#include "../include/mk_rvar.h"
#undef mk_rng_gauss
#undef mk_rng_u01
#include "t.h"
#include <float.h>
#include <limits.h>

static void empty_rhs(double t, const double *y, double *dy, void *ctx) { (void)t, (void)y, (void)dy, (void)ctx; }
static int snet_iters(void)
{
    const uint8_t lab[1] = {1};
    const double o[3] = {0, 0, 0};
    mk_snet s;
    hk_stop_copy = 1;
    (void)mk_snet_build(lab, 1, 1, 1, o, 1, INT_MAX, &s);
    return 0; /* the pass never began */
}
int main(void)
{
    double complex a[8], ref[8];
    for (int i = 0; i < 8; i++) ref[i] = i + 1;
    int refused = 0, changed = 0;
    for (hk_fail_at = 1; hk_fail_at <= 7; hk_fail_at++) {
        hk_calls = 0;
        memcpy(a, ref, sizeof a);
        refused += mk_fft3_c(a, 2, 2, 2, 0) == -1;
        changed += memcmp(a, ref, sizeof a) != 0;
    }
    hk_fail_at = 0;
    CHECK(refused == 7 && changed == 0, "mk_fft3_c, 2 x 2 x 2, malloc failing at each of its 7 calls: %d refused (7), %d with the data changed (0)", refused, changed);

    hk_zero_null = 1;
    double y = 7, previous = 8, h = 0.1;
    mk_stiff_ctl c = {.rtol = 1e-6, .atol = 1e-6};
    mk_newton_ctl nc = {.rtol = 1e-6, .atol = 1e-6};
    const int ra = mk_ode23s(empty_rhs, NULL, NULL, 0, 0, &y, 1, &h, &c);
    const int rb = mk_bdf_step(empty_rhs, NULL, NULL, 0, 1, 0, &y, &previous, 0.1, 0.1, &nc);
    CHECK(ra == 0 && rb == 0 && y == 7 && previous == 8, "mk_ode23s and mk_bdf_step with n 0, malloc(0) NULL: %d and %d (0), nothing touched", ra, rb);
    int rp[4] = {0, 1, 2, 3}, it = -1;
    double rhs[2] = {1, 1}, x[2] = {0, 0}, rel = -1;
    mk_csr E = {0, rp, NULL, NULL};
    int r = mk_cg(&E, rhs, x, MK_PC_NONE, 1e-12, 1, &it, &rel);
    CHECK(r == 0 && it == 0 && rel == 0, "mk_cg with n 0, malloc(0) NULL: %d, %d iterations, relres %g (0, 0, 0)", r, it, rel);
    it = -1, rel = -1;
    r = mk_bicgstab(&E, rhs, x, MK_PC_NONE, 1e-12, 1, &it, &rel);
    CHECK(r == 0 && it == 0 && rel == 0, "mk_bicgstab with n 0, malloc(0) NULL: %d, %d iterations, relres %g (0, 0, 0)", r, it, rel);
    hk_zero_null = 0;

    {
        double V[12] = {.1, .1, .1, .2, .1, .1, .1, .2, .1, .1, .1, .2}, original[12];
        memcpy(original, V, sizeof V);
        const double HV[12] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1};
        const int T[12] = {0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3};
        mk_sepvol_report rep;
        hk_poison = 1;
        r = mk_sepvol(V, 4, T, 4, HV, 4, T, 4, 0, .01, 0, 2, &rep);
        hk_poison = 0;
        CHECK(r == 0 && !memcmp(V, original, sizeof V) && rep.inside0 > 0 && rep.inside == rep.inside0 && (rep.status & MK_SEPVOL_CRUSHED),
              "mk_sepvol with a crush threshold of -1, its memory filled with 0xA5: %d, the input state handed back (%ld inside, %ld at the start), crushed", r, rep.inside, rep.inside0);
    }

    {
        fflush(NULL);
        const pid_t pid = fork();
        if (pid == 0) _Exit(snet_iters() ? 0 : 1);
        int s = 0;
        const int ok = pid > 0 && waitpid(pid, &s, 0) == pid && WIFEXITED(s) && WEXITSTATUS(s) == 0;
        CHECK(ok, "mk_snet_build with INT_MAX iterations: its first relaxation pass begins (2 iters counted in 64 bits)");
    }

    {
        mk_rng g;
        mk_rng_seed(&g, 1, 1);
        double xs[3];
        const double large[2] = {0x1p1023, 0x1p1023}, small[2] = {DBL_TRUE_MIN, DBL_TRUE_MIN};
        double b = mk_rvar_beta(&g, large[0], large[1]);
        CHECK(b == 0.5, "fixed draws: Beta(2^1023, 2^1023) %.17g (1/2, X + Y past the range)", b);
        r = mk_rvar_dirichlet(&g, large, 2, xs);
        CHECK(r == 0 && xs[0] == 0.5 && xs[1] == 0.5, "fixed draws: Dirichlet(2^1023, 2^1023) (%.17g, %.17g), (1/2, 1/2)", xs[0], xs[1]);
        b = mk_rvar_beta(&g, small[0], small[1]);
        CHECK(b == 0.5, "fixed draws: Beta(2^-1074, 2^-1074) %.17g (1/2, the logs past the range of double)", b);
        r = mk_rvar_dirichlet(&g, small, 1, xs);
        CHECK(r == 0 && xs[0] == 1, "fixed draws: Dirichlet(2^-1074) %.17g (1)", xs[0]);
        r = mk_rvar_dirichlet(&g, small, 2, xs);
        CHECK(r == 0 && xs[0] == 0.5 && xs[1] == 0.5, "fixed draws: Dirichlet(2^-1074, 2^-1074) (%.17g, %.17g), (1/2, 1/2)", xs[0], xs[1]);
        const double shape = 1.0 / 2048, scale = 0x1p1023, base = (shape + 1) - 1.0 / 3;
        const double want = ldexp(base, -1025), got = mk_rvar_gamma(&g, shape, scale);
        CHECK(got > 0 && fabs(got - want) <= 4 * DBL_TRUE_MIN, "fixed draws: Gamma(1/2048, scale 2^1023) %a (%a: u^2048 under the range, the scale bringing it back)", got, want);
    }
    return wrong;
}
