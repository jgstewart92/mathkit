/* Counts from ASTM E1049-85(2017), Figures 6-7 and Tables X1.3-X1.4.
   The synthetic spectra, geometries and material strengths are MADE UP numerical fixtures. */
#include <stdlib.h>
#include <string.h>
static int refuse_allocation;
static void *fatigue_test_malloc(size_t bytes) { return refuse_allocation ? NULL : malloc(bytes); }
#define malloc fatigue_test_malloc
#include "../include/mk_fatigue.h"
#undef malloc
#include "t.h"

static int fatigue_near(double a, double b, double tol)
{
    return isfinite(a) && fabs(a-b) <= tol*fabs(b);
}

static int fatigue_pair(mk_fatigue_cycle c, size_t i, size_t j, double r, double m, double count)
{
    return c.first == i && c.last == j && c.range == r && c.mean == m && c.count == count;
}

/* Independent three-point formulation of ASTM 5.4.4. Integer levels 0..3;
   entries are half-cycle counts by range and twice the mean. */
static void fatigue_hist3_(const int data[6], int hist[4][7])
{
    int changes[6], turns[6], stack[6], n = 0, k = 0, top = 0;
    for (int i = 0; i < 6; ++i) if (!n || data[i] != changes[n-1]) changes[n++] = data[i];
    turns[k++] = changes[0];
    for (int i = 1; i+1 < n; ++i)
        if ((changes[i]-changes[i-1])*(changes[i+1]-changes[i]) < 0) turns[k++] = changes[i];
    if (n > 1) turns[k++] = changes[n-1];
    for (int i = 0; i < k; ++i) {
        stack[top++] = turns[i];
        while (top >= 3) {
            const int a = stack[top-3], b = stack[top-2], c = stack[top-1];
            if (abs(c-b) < abs(b-a)) break;
            hist[abs(b-a)][b+a] += top == 3 ? 1 : 2;
            if (top == 3) { stack[0] = b; stack[1] = c; top = 2; }
            else { top -= 2; stack[top-1] = c; }
        }
    }
    for (int i = 1; i < top; ++i) hist[abs(stack[i]-stack[i-1])][stack[i]+stack[i-1]]++;
}

static int fatigue_short_records_(void)
{
    for (unsigned code = 0; code < 4096; ++code) {
        int data[6], want[4][7] = {{0}}, got[4][7] = {{0}};
        double x[6];
        for (int i = 0; i < 6; ++i) {
            data[i] = (int)((code >> (2*i)) & 3u);
            x[i] = data[i];
        }
        fatigue_hist3_(data, want);
        mk_fatigue_cycle c[5];
        size_t n = 0;
        if (mk_fatigue_rainflow(x, 6, c, 5, &n) || n > 5) return 0;
        for (size_t i = 0; i < n; ++i) {
            if (!(c[i].range >= 0 && c[i].range <= 3 && c[i].mean >= 0 && c[i].mean <= 3)) return 0;
            got[(int)c[i].range][(int)(2*c[i].mean)] += (int)(2*c[i].count);
        }
        if (memcmp(got, want, sizeof got)) return 0;
    }
    return 1;
}

static void fatigue_history_rows(void)
{
    const double x[] = {-2, 1, -3, 5, -1, 3, -4, 4, -2};
    const double period[] = {5, -1, 3, -4, 4, -2, 1, -3, 5};
    mk_fatigue_cycle c[12] = {{0}};
    size_t n = 0;
    int ok = !mk_fatigue_rainflow(x, 9, c, 12, &n) && n == 7 &&
             fatigue_pair(c[0], 4, 5, 4, 1, 1);
    CHECK(ok, "ASTM open history: E-F closes once, range 4 and mean 1");
    const size_t residue[] = {0, 1, 2, 3, 6, 7, 8};
    const double ranges[] = {3, 4, 8, 9, 8, 6}, means[] = {-0.5, -1, 1, 0.5, 0, 1};
    ok = n == 7;
    for (size_t i = 0; i < 6 && ok; ++i)
        ok = fatigue_pair(c[i+1], residue[i], residue[i+1], ranges[i], means[i], 0.5);
    ok = ok && !mk_fatigue_rainflow(period, 9, c, 12, &n) && n == 5 &&
         fatigue_pair(c[0], 1, 2, 4, 1, 1) && fatigue_pair(c[1], 5, 6, 3, -0.5, 1) &&
         fatigue_pair(c[2], 4, 7, 7, 0.5, 1) && fatigue_pair(c[3], 0, 3, 9, 0.5, 0.5) &&
         fatigue_pair(c[4], 3, 8, 9, 0.5, 0.5);
    CHECK(ok, "ASTM residue: six ordered half cycles; the peak-to-peak period gives all four tabulated cycle counts");
    const double flat[] = {0, 0, 1, 3, 3, 2, -1, -1};
    ok = !mk_fatigue_rainflow(flat, 8, c, 12, &n) && n == 2 &&
         fatigue_pair(c[0], 0, 3, 3, 1.5, 0.5) && fatigue_pair(c[1], 3, 7, 4, 1, 0.5);
    CHECK(ok && fatigue_short_records_(),
          "flat reversals retain their indices; all 4096 six-sample records match the three-point range-mean histogram");
    unsigned char saved[sizeof c];
    memset(c, 0x5a, sizeof c);
    memcpy(saved, c, sizeof c);
    ok = !mk_fatigue_rainflow(x, 9, NULL, 0, &n) && n == 7;
    n = 73;
    ok = ok && mk_fatigue_rainflow(x, 9, c, 6, &n) == MK_FATIGUE_CAP && n == 73;
    refuse_allocation = 1;
    int status = mk_fatigue_rainflow(x, 9, c, 12, &n);
    refuse_allocation = 0;
    ok = ok && status == MK_FATIGUE_MEM && n == 73 &&
         mk_fatigue_rainflow(x, SIZE_MAX, c, 12, &n) == MK_FATIGUE_ARG && n == 73 &&
         mk_fatigue_rainflow(NULL, 1, c, 12, &n) == MK_FATIGUE_ARG && n == 73;
    CHECK(ok && !memcmp(c, saved, sizeof c), "rainflow sizing and refusals preserve both caller outputs");
    const double overflow[] = {0, DBL_MAX, -DBL_MAX}, bad[] = {1, NAN};
    const double mx = DBL_MAX, high[] = {mx/2, mx}, tiny[] = {0, 0x1p-1073};
    ok = mk_fatigue_rainflow(overflow, 3, c, 12, &n) == MK_FATIGUE_NUM && n == 73 &&
         mk_fatigue_rainflow(bad, 2, c, 12, &n) == MK_FATIGUE_ARG && n == 73 &&
         !memcmp(c, saved, sizeof c) && !mk_fatigue_rainflow(high, 2, c, 12, &n) && n == 1 &&
         c[0].mean == mx*0.75 && c[0].range == mx/2 &&
         !mk_fatigue_rainflow(tiny, 2, c, 12, &n) && n == 1 && c[0].mean == 0x1p-1074 &&
         !mk_fatigue_rainflow(NULL, 0, c, 12, &n) && n == 0 &&
         !mk_fatigue_rainflow(x, 1, c, 12, &n) && n == 0;
    CHECK(ok, "rainflow rejects a nonfinite sample or unrepresentable range and preserves large and subnormal means");
}

static void fatigue_material_rows(void)
{
    mk_fatigue_sn curve = {32, 128, 3, 3};
    double history[33], damage = 0;
    mk_fatigue_cycle events[32];
    for (int i = 0; i < 33; ++i) history[i] = i%2 ? 64 : -64;
    size_t n = 0;
    int ok = mk_fatigue_life(curve, 32) == 128 && mk_fatigue_life(curve, 64) == 16 &&
             !mk_fatigue_rainflow(history, 33, events, 32, &n) &&
             !mk_fatigue_miner(events, n, curve, MK_FATIGUE_REVERSED, 0, &damage) && damage == 1;
    CHECK(ok, "constant amplitude: 16 fully reversed cycles consume exactly the Basquin life of 16 cycles");
    curve.k_low = 5;
    CHECK(mk_fatigue_life(curve, 16) == 4096 && mk_fatigue_life(curve, 32) == 128 &&
          mk_fatigue_life(curve, 64) == 16, "the two S-N slopes meet at one knee and predict different lives on either side");
    curve.k_low = 0;
    CHECK(isinf(mk_fatigue_life(curve, 0)) && isinf(mk_fatigue_life(curve, 31)) &&
          isinf(mk_fatigue_life(curve, 32)) && isfinite(mk_fatigue_life(curve, nextafter(32, 33))) &&
          isnan(mk_fatigue_life((mk_fatigue_sn){0, 2, 3, 3}, 2)) &&
          isnan(mk_fatigue_life((mk_fatigue_sn){1, 1, 4, 4}, DBL_MIN)),
          "hard endurance includes the threshold; a bad curve or unrepresentable finite life is refused");
    const mk_fatigue_factors factors = {0.9, 0.8, 0.7, 1.05, 0.814, 0.6};
    double corrected = mk_fatigue_marin(500e6, factors);
    CHECK(fatigue_near(corrected, 129230640, 5e-15) &&
          isnan(mk_fatigue_marin(500e6, (mk_fatigue_factors){1,1,1,NAN,1,1})),
          "all six Marin ratios act on the polished endurance amplitude, including reliability and temperature");
    const double a[] = {1.58, 4.51, 57.7, 272}, b[] = {-0.085, -0.265, -0.718, -0.995};
    ok = fabs(mk_fatigue_surface(MK_FATIGUE_MACHINED, 520e6)-0.860) < 0.0005;
    for (int finish = 0; finish < 4; ++finish)
        ok &= fatigue_near(mk_fatigue_surface(finish, 880e6), a[finish]*pow(880, b[finish]), 2e-15);
    ok &= fatigue_near(mk_fatigue_round_size(0.051), 1.24*pow(51, -0.107), 2e-15) &&
          fatigue_near(mk_fatigue_round_size(0.1), 1.51*pow(100, -0.157), 2e-15) &&
          isfinite(mk_fatigue_round_size(0.00279)) && isfinite(mk_fatigue_round_size(0.254)) &&
          isnan(mk_fatigue_round_size(0.002)) && isnan(mk_fatigue_round_size(0.255)) &&
          isnan(mk_fatigue_surface(-1, 500e6));
    CHECK(ok, "four steel surface finishes and both round size ranges, including the published 520 MPa example");
    const double probabilities[] = {0.50, 0.90, 0.95, 0.99, 0.999, 0.9999, 0.99999, 0.999999};
    const double reliability[] = {1.000, 0.897, 0.868, 0.814, 0.753, 0.702, 0.659, 0.620};
    ok = 1;
    for (int i = 0; i < 8; ++i)
        ok &= fabs(mk_fatigue_reliability(probabilities[i], 0.08)-reliability[i]) < 0.00051;
    const double kelvin = 273.15+(450.0-32)/1.8;
    ok &= fatigue_near(mk_fatigue_temperature(kelvin), 0.975+0.432e-3*450-0.115e-5*450*450
                       +0.104e-8*pow(450, 3)-0.595e-12*pow(450, 4), 3e-15);
    ok &= isnan(mk_fatigue_temperature(250)) && isnan(mk_fatigue_temperature(900)) &&
          isnan(mk_fatigue_reliability(1, 0.08)) && isnan(mk_fatigue_reliability(0.99, 1));
    CHECK(ok, "Marin temperature fit in kelvin and all eight tabulated survival factors at eight percent scatter");
}

static void fatigue_damage_rows(void)
{
    CHECK(mk_fatigue_equivalent(MK_FATIGUE_GOODMAN, 60, 50, 200) == 80 &&
          mk_fatigue_equivalent(MK_FATIGUE_GOODMAN, 60, -50, 200) == 48 &&
          isnan(mk_fatigue_equivalent(MK_FATIGUE_GOODMAN, 60, 200, 200)),
          "Goodman retains the signed mean; the tensile pole is refused");
    CHECK(mk_fatigue_equivalent(MK_FATIGUE_GERBER, 60, 50, 200) == 64 &&
          mk_fatigue_equivalent(MK_FATIGUE_GERBER, 60, -50, 200) == 64 &&
          isnan(mk_fatigue_equivalent(MK_FATIGUE_GERBER, 60, -200, 200)),
          "Gerber gives the same correction at both signs of the mean and refuses both outer limits");
    CHECK(fatigue_near(mk_fatigue_equivalent(MK_FATIGUE_SWT, 36, 64, 0), 60, 1e-15) &&
          mk_fatigue_equivalent(MK_FATIGUE_SWT, 36, -36, 0) == 0 &&
          mk_fatigue_equivalent(MK_FATIGUE_SWT, 36, -40, 0) == 0 &&
          fatigue_near(mk_fatigue_equivalent(MK_FATIGUE_SWT, DBL_MAX/2, DBL_MAX/2, 0), DBL_MAX/sqrt(2), 5e-16),
          "elastic SWT uses peak times amplitude, with zero damage for an all-compressive cycle");
    CHECK(mk_fatigue_equivalent(MK_FATIGUE_MORROW, 60, 50, 300) == 72 &&
          fatigue_near(mk_fatigue_equivalent(MK_FATIGUE_MORROW, 60, -50, 300), 360.0/7, 2e-15) &&
          isnan(mk_fatigue_equivalent(MK_FATIGUE_MORROW, 1, 300, 300)),
          "elastic Morrow uses the fatigue strength coefficient at positive and negative local mean stress");
    const mk_fatigue_sn curve = {32, 128, 3, 0};
    const mk_fatigue_cycle c[] = {{128,0,0.5,0,0},{64,0,9,0,0},{256,0,3,0,0}};
    double d = -7;
    long double sum = 0;
    CHECK(!mk_fatigue_miner_add(0.5, 16, &sum) && !mk_fatigue_miner_add(3, 2, &sum) &&
          !mk_fatigue_miner_add(9, INFINITY, &sum) && sum == 0.5L/16+3.0L/2 &&
          !mk_fatigue_miner(c, 3, curve, MK_FATIGUE_REVERSED, 0, &d) && d == 0.5/16+3.0/2 &&
          !mk_fatigue_miner(NULL, 0, curve, MK_FATIGUE_REVERSED, 0, &d) && d == 0,
          "Miner sums fractional and grouped counts divided by life; endurance and empty records add zero");
    const mk_fatigue_cycle bad[] = {{128,0,1,0,0}, {20,300,1,0,0}};
    d = -7;
    CHECK(mk_fatigue_miner_add(1, 0, &sum) == MK_FATIGUE_ARG && sum == 0.5L/16+3.0L/2 &&
          mk_fatigue_miner(c, SIZE_MAX, curve, MK_FATIGUE_REVERSED, 0, &d) == MK_FATIGUE_ARG && d == -7 &&
          mk_fatigue_miner(bad, 2, curve, MK_FATIGUE_GOODMAN, 300, &d) == MK_FATIGUE_ARG && d == -7 &&
          mk_fatigue_miner(c, 3, curve, -1, 300, &d) == MK_FATIGUE_ARG && d == -7 &&
          isnan(mk_fatigue_equivalent(MK_FATIGUE_SWT, -1, 0, 0)),
          "a late invalid mean, an unknown law or a negative amplitude is refused before block damage is published");
}
#include "../include/mk_fft.h"
#include "../include/mk_rng.h"

/* Independent quadratures of independent complex Gaussian coefficients make
   a stationary real Gaussian process with the specified one-sided spectrum.
   The unscaled inverse FFT supplies both members of each conjugate pair. */
static int fatigue_gaussian_(double *prediction, double observed[2])
{
    enum { n = 65536, bins = n/2 + 1, records = 4 };
    const double fs = 512, df = fs/n, range_ref = 2, cycles_ref = 1e7;
    double *density = calloc(bins, sizeof *density);
    double *re = calloc(n, sizeof *re), *im = calloc(n, sizeof *im);
    mk_fatigue_cycle *cycles = malloc(n * sizeof *cycles);
    mk_fft fft = {0};
    int ok = 0;
    if (!density || !re || !im || !cycles || mk_fft_plan(&fft, n)) goto done;
    for (int i = 0; i < bins; ++i) {
        const double f = i * df;
        if (f >= 4 && f < 8) density[i] = 0.7/4;
        if (f >= 24 && f < 32) density[i] = 0.3/8;
    }
    mk_fatigue_moments m;
    if (mk_fatigue_psd_moments(density, bins, df, &m) ||
        mk_fatigue_psd_damage(m, MK_FATIGUE_DIRLIK, range_ref, cycles_ref, 4, prediction)) goto done;
    const unsigned seeds[2] = {29531, 80429};
    for (int g = 0; g < 2; ++g) {
        double sum = 0;
        for (int j = 0; j < records; ++j) {
            mk_rng rng;
            mk_rng_seed2(&rng, seeds[g], (unsigned)j);
            memset(re, 0, n * sizeof *re);
            memset(im, 0, n * sizeof *im);
            for (int i = 1; i < n/2; ++i) {
                if (!density[i]) continue;
                const double s = sqrt(df * density[i])/2;
                re[i] = re[n-i] = s * mk_rng_gauss(&rng);
                im[i] = s * mk_rng_gauss(&rng);
                im[n-i] = -im[i];
            }
            mk_fft_ri(&fft, re, im, 1);
            size_t count = 0;
            if (mk_fatigue_rainflow(re, n, cycles, n, &count)) goto done;
            for (size_t i = 0; i < count; ++i) {
                const double a = cycles[i].range / range_ref, b = a*a;
                sum += cycles[i].count * b*b / cycles_ref;
            }
        }
        observed[g] = sum * fs / (records * (n-1));
    }
    ok = 1;
done:
    mk_fft_free(&fft);
    free(cycles);
    free(im);
    free(re);
    free(density);
    return ok;
}

static void fatigue_spectral_rows(void)
{
    const double bins[] = {0, 4, 0, 2, 0};
    mk_fatigue_moments m = {0, 0, 0, 0};
    CHECK(!mk_fatigue_psd_moments(bins, 5, 0.5, &m) &&
          m.m0 == 3 && m.m1 == 2.5 && m.m2 == 2.75 && m.m4 == 5.1875,
          "one-sided PSD bins of mass 2 and 1 at 0.5 and 1.5 Hz give all four moments");

    const mk_fatigue_moments broad = {1, 0.75, 1, 4};
    double damage = 0;
    CHECK(!mk_fatigue_psd_damage(broad, MK_FATIGUE_NARROW_BAND, 4, 1000, 2, &damage) &&
          fabs(damage / 0.0005 - 1) < 1e-12,
          "one upcrossing per second and mean squared range 8 give narrow-band damage 0.0005/s");
    /* g=1/2, xm=3/8, D1=1/5, Q=R=1/4, D2=34/75, D3=26/75.
       The fourth moments of the unit exponential and Rayleigh are 24 and 8. */
    CHECK(!mk_fatigue_psd_damage(broad, MK_FATIGUE_DIRLIK, 2, 1, 4, &damage) &&
          fabs(damage - 449.0/80) < 1e-12,
          "Dirlik's three range contributions at two peaks per second give fourth-moment damage 449/80");

    double predicted = 0, observed[2] = {0, 0};
    CHECK(fatigue_gaussian_(&predicted, observed) && predicted > 0 &&
          fabs(observed[0]/predicted - 1) < 0.15 && fabs(observed[1]/predicted - 1) < 0.15,
          "two-band Gaussian load, seeds 29531 and 80429: both rainflow damage rates within 15 percent of Dirlik");

    const mk_fatigue_moments line = {4, 12, 36, 324};
    int ok = !mk_fatigue_psd_damage(line, MK_FATIGUE_DIRLIK, 4, 1e6, 2, &damage) &&
             fabs(damage / 6e-6 - 1) < 1e-12;
    const mk_fatigue_moments large = {1e300, 1e300, 1e300, 1e300};
    ok &= !mk_fatigue_psd_damage(large, MK_FATIGUE_DIRLIK, 2e150, 1, 4, &damage) &&
          fabs(damage - 8) < 1e-11;
    const mk_fatigue_moments close = {1, 1, 1 + 1e-12, 1 + 6e-12};
    ok &= !mk_fatigue_psd_damage(close, MK_FATIGUE_DIRLIK, 2, 1, 4, &damage) &&
          fabs(damage - 8) < 1e-9;
    CHECK(ok, "Dirlik at a single line and two close lines approaches the Gaussian narrow-band limit, including large stress units");

    damage = -7;
    mk_fatigue_moments saved = {4, 12, 36, 324};
    const double bad_bins[] = {1, -1};
    ok = mk_fatigue_psd_moments(bad_bins, 2, 1, &saved) == MK_FATIGUE_ARG && saved.m0 == 4 &&
         saved.m1 == 12 && saved.m2 == 36 && saved.m4 == 324;
    ok &= mk_fatigue_psd_moments(bins, (size_t)-1, 1, &saved) == MK_FATIGUE_ARG && saved.m4 == 324;
    const mk_fatigue_moments impossible = {1, 0.2, 1, 4};
    ok &= mk_fatigue_psd_damage(impossible, MK_FATIGUE_DIRLIK, 2, 1, 4, &damage) == MK_FATIGUE_ARG && damage == -7;
    ok &= mk_fatigue_psd_damage(broad, MK_FATIGUE_DIRLIK, DBL_MAX, 1, 4, &damage) == MK_FATIGUE_NUM && damage == -7;
    CHECK(ok, "negative PSD, impossible one-sided moments and an unrepresentably small damage rate preserve the outputs");

    const mk_fatigue_moments zero = {0, 0, 0, 0}, dc = {4, 0, 0, 0};
    ok = !mk_fatigue_psd_damage(zero, MK_FATIGUE_DIRLIK, 2, 1, 3, &damage) && damage == 0;
    ok &= !mk_fatigue_psd_damage(dc, MK_FATIGUE_NARROW_BAND, 2, 1, 3, &damage) && damage == 0;
    ok &= mk_fatigue_psd_damage(broad, -1, 2, 1, 3, &damage) == MK_FATIGUE_ARG;
    CHECK(ok, "a quiet or static signal gives zero spectral damage and an unknown counting method is refused");
}
static int weld_close(double value, double expected)
{
    return fabs(value - expected) <= 3e-13 * fmax(1.0, fabs(expected));
}

/* Integrate the returned tractions and r cross traction by two-point Gauss quadrature
   on the rectangle. Rotate the recovered resultants back into the applied-load frame. */
static int weld_equilibrium(int kind)
{
    const double length = 0.27, size = 0.017, c = kind == MK_FATIGUE_FILLET ? sqrt(0.5) : 1.0;
    const double s = kind == MK_FATIGUE_FILLET ? c : 0, width = size * c, weight = length * width / 4;
    const double force[3] = {-7000, 14000, -3000}, moment[3] = {-37, 89, 101};
    double f[3] = {0}, m[3] = {0};
    for (int i = -1; i <= 1; i += 2) for (int j = -1; j <= 1; j += 2) {
        const double along = i / sqrt(3.0), across = j / sqrt(3.0);
        const double x = length * along / 2, u = width * across / 2;
        mk_fatigue_weld_stress v;
        if (mk_fatigue_weld_throat(kind, length, size, force, moment, along, across, &v)) return 0;
        f[0] += weight * v.tau_parallel;
        f[1] += weight * (c * v.tau_perp - s * v.sigma_perp);
        f[2] += weight * (s * v.tau_perp + c * v.sigma_perp);
        const double mu = -x * v.sigma_perp, mn = x * v.tau_perp - u * v.tau_parallel;
        m[0] += weight * u * v.sigma_perp;
        m[1] += weight * (c * mu - s * mn);
        m[2] += weight * (s * mu + c * mn);
    }
    for (int k = 0; k < 3; ++k)
        if (!weld_close(f[k], force[k]) || !weld_close(m[k], moment[k])) return 0;
    return 1;
}

static void weld_rows(void)
{
    const double fillet_f[3] = {-6000, -8000 * sqrt(2.0), 12000 * sqrt(2.0)}, zero[3] = {0};
    mk_fatigue_weld_stress v;
    int ok = !mk_fatigue_weld_throat(MK_FATIGUE_FILLET, 0.2, 0.01 * sqrt(2.0),
                                      fillet_f, zero, 0, 0, &v);
    ok = ok && weld_close(v.sigma_perp, 10e6) && weld_close(v.tau_perp, 2e6) &&
         weld_close(v.tau_parallel, -3e6);
    CHECK(ok, "fillet: projected force divided by the effective throat area");

    const double butt_f[3] = {4000, -6000, 8000}, butt_m[3] = {20, -100, 401};
    ok = !mk_fatigue_weld_throat(MK_FATIGUE_BUTT, 0.2, 0.01, butt_f, butt_m, 1, 1, &v);
    ok = ok && weld_close(v.sigma_perp, 11.5e6) && weld_close(v.tau_perp, 3e6) &&
         weld_close(v.tau_parallel, 1.7e6);
    CHECK(ok && weld_equilibrium(MK_FATIGUE_BUTT) && weld_equilibrium(MK_FATIGUE_FILLET),
          "butt corner stress and all six applied resultants recovered on both welds");

    mk_fatigue_weld_stress a = {-4e6, 3e6, -2e6}, b = {4e6, -3e6, 2e6};
    mk_fatigue_weld_range r;
    ok = !mk_fatigue_weld_ranges(a, b, &r) && r.transverse == 10e6 && r.longitudinal == 4e6;
    ok = ok && !mk_fatigue_weld_ranges(b, a, &r) && r.transverse == 10e6 && r.longitudinal == 4e6;
    ok = ok && !mk_fatigue_weld_ranges(a, a, &r) && r.transverse == 0 && r.longitudinal == 0;
    CHECK(ok, "proportional weld cycle: full reversal retained in both EN stress ranges");

    const int cat[] = {36, 40, 45, 50, 56, 63, 71, 80, 90, 100, 112, 125, 140, 160};
    const int constant = MK_FATIGUE_EN_DIRECT_CONSTANT, mixed = MK_FATIGUE_EN_DIRECT_MIXED;
    ok = 1;
    for (size_t i = 0; i < sizeof(cat) / sizeof(cat[0]); ++i) {
        const int k = cat[i];
        const double ref = (double)k * 1e6, knee = cbrt(0.4) * ref, end = pow(0.05, 0.2) * knee;
        ok = ok && weld_close(mk_fatigue_en1993_life(constant, k, 2 * ref), 250000) &&
            weld_close(mk_fatigue_en1993_life(mixed, k, ref), 2e6) &&
            weld_close(mk_fatigue_en1993_life(constant, k, knee), 5e6) &&
            isinf(mk_fatigue_en1993_life(constant, k, nextafter(knee, 0.0))) &&
            weld_close(mk_fatigue_en1993_life(mixed, k, 0.8 * knee), 15258789.0625) &&
            weld_close(mk_fatigue_en1993_life(mixed, k, end), 1e8) &&
            isinf(mk_fatigue_en1993_life(mixed, k, nextafter(end, 0.0)));
    }
    CHECK(ok, "EN direct fatigue: 14 categories at reference, knee, lower branch and cutoff");

    ok = 1;
    for (int k = 80; k <= 100; k += 20) {
        const double ref = (double)k * 1e6, end = ref * pow(0.02, 0.2);
        ok = ok && weld_close(mk_fatigue_en1993_life(MK_FATIGUE_EN_SHEAR, k, ref), 2e6) &&
            weld_close(mk_fatigue_en1993_life(MK_FATIGUE_EN_SHEAR, k, 2 * ref), 62500) &&
            weld_close(mk_fatigue_en1993_life(MK_FATIGUE_EN_SHEAR, k, end), 1e8) &&
            isinf(mk_fatigue_en1993_life(MK_FATIGUE_EN_SHEAR, k, nextafter(end, 0.0)));
    }
    CHECK(ok, "EN shear fatigue: both categories follow slope five to one hundred million cycles");

    const double invalid_f[3] = {0, (double)INFINITY, 0};
    const mk_fatigue_weld_stress sentinel = {93, 94, 95};
    const mk_fatigue_weld_range keep = {96, 97};
    v = sentinel;
    r = keep;
    ok = mk_fatigue_weld_throat(7, 1, 1, zero, zero, 0, 0, &v) == MK_FATIGUE_ARG &&
         mk_fatigue_weld_throat(MK_FATIGUE_BUTT, 0, 1, zero, zero, 0, 0, &v) == MK_FATIGUE_ARG &&
         mk_fatigue_weld_throat(MK_FATIGUE_BUTT, 1, -1, zero, zero, 0, 0, &v) == MK_FATIGUE_ARG &&
         mk_fatigue_weld_throat(MK_FATIGUE_BUTT, 1, 1, zero, zero, -1.1, 0, &v) == MK_FATIGUE_ARG &&
         mk_fatigue_weld_throat(MK_FATIGUE_BUTT, 1, 1, zero, zero, 0, (double)NAN, &v) == MK_FATIGUE_ARG &&
         mk_fatigue_weld_throat(MK_FATIGUE_BUTT, 1, 1, invalid_f, zero, 0, 0, &v) == MK_FATIGUE_ARG &&
         mk_fatigue_weld_throat(MK_FATIGUE_BUTT, 1, 1, zero, NULL, 0, 0, &v) == MK_FATIGUE_ARG &&
         mk_fatigue_weld_throat(MK_FATIGUE_BUTT, 1, 1, zero, zero, 0, 0, NULL) == MK_FATIGUE_ARG &&
         mk_fatigue_weld_throat(MK_FATIGUE_FILLET, 1e-300, 1e-300, fillet_f, zero, 0, 0, &v) == MK_FATIGUE_NUM &&
         v.sigma_perp == sentinel.sigma_perp && v.tau_perp == sentinel.tau_perp && v.tau_parallel == sentinel.tau_parallel;
    a.sigma_perp = (double)NAN;
    ok = ok && mk_fatigue_weld_ranges(a, b, &r) == MK_FATIGUE_ARG;
    a.sigma_perp = -DBL_MAX;
    b.sigma_perp = DBL_MAX;
    ok = ok && mk_fatigue_weld_ranges(a, b, &r) == MK_FATIGUE_NUM &&
         r.transverse == keep.transverse && r.longitudinal == keep.longitudinal &&
         isnan(mk_fatigue_en1993_life(-1, 36, 1)) && isnan(mk_fatigue_en1993_life(constant, 72, 1)) &&
         isnan(mk_fatigue_en1993_life(MK_FATIGUE_EN_SHEAR, 36, 1)) &&
         isnan(mk_fatigue_en1993_life(mixed, 80, -1)) && isnan(mk_fatigue_en1993_life(mixed, 80, (double)NAN));
    CHECK(ok, "weld and EN refusals: bad geometry, loads, ranges, overflow and category leave outputs intact");
}

int main(void)
{
    fatigue_history_rows();
    fatigue_material_rows();
    fatigue_damage_rows();
    fatigue_spectral_rows();
    weld_rows();
    return wrong;
}
