/* Quasi-static specialization of a longitudinally uniform shielded strip.
   For each sine mode k=m*pi/a, the grounded layers give an interface
   potential 1/[eps0*k*(y_lower+y_upper)] per surface charge. Integrating
   the sine against both cell pulses supplies sinc(k*dx/2)^2. An FFT forms
   the direct and wall-image interactions. Charge at one volt gives C'; a
   second solve with vacuum gives L'=1/(c^2*C'air) for nonmagnetic media. */
#ifndef MK_MOM_LAYER_LINE_H
#define MK_MOM_LAYER_LINE_H

#include "mk_mom_layer_fft.h"
#include "mk_zlin.h"

typedef struct {
    double capacitance, vacuum_capacitance; /* F/m */
    double eps_eff, z0;                    /* relative, ohms */
} mk_mom_layer_line_result;

/* s=eps0*k*V/D looking into a wall-terminated stack; ground has s=0. */
static inline double mk_mom_layer_line_side_(double ka, double a,
        const double *h, const double *er, int first, int end, int step)
{
    double s = 0.0;
    for (int j = first; j != end; j += step) {
        const double e = er ? er[j] : 1.0;
        const double t = tanh(ka * (h[j] / a));
#if defined(MK_MUTATE) && MK_MUTATE == 2479
        s = 0.0;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2478
        s = (s + t / e) / (1.0 + e * s);
#else
        s = (s + t / e) / (1.0 + e * s * t);
#endif
    }
    return s;
}

static inline double mk_mom_layer_line_green_(double ka, double a,
        const double *h, const double *er, int planes, int layers)
{
    const double lower = mk_mom_layer_line_side_(ka, a, h, er, 0, planes, 1);
    const double upper = mk_mom_layer_line_side_(ka, a, h, er, layers-1, planes-1, -1);
    if (!isfinite(lower) || !isfinite(upper)) return (double)NAN;
    const double low = fmin(lower, upper), high = fmax(lower, upper);
    return high > 0.0 ? low / (1.0 + low / high) : 0.0;
}

static inline double mk_mom_layer_line_charge_(const double complex *kernel,
        int first, int count, double complex *matrix,
        double complex *charge, int *piv)
{
    for (int i = 0; i < count; ++i) {
        charge[i] = 1.0;
        for (int j = 0; j < count; ++j) {
            const int direct = i >= j ? i - j : j - i;
            const int image = 2*first + i + j + 1;
#if defined(MK_MUTATE) && MK_MUTATE == 2476
            const double complex v = kernel[direct] + kernel[image];
#else
            const double complex v = kernel[direct] - kernel[image];
#endif
            matrix[i*count+j] = creal(v);
        }
    }
    if (mk_zlu(matrix, count, piv) || mk_zlu_solve(matrix, count, piv, charge, 1))
        return (double)NAN;
    double total = 0.0;
    for (int j = 0; j < count; ++j) total += creal(charge[j]);
    return total;
}

/* Uniform strip on interface sheet (1..layers-1). h and er contain the real,
   positive thickness in meters and relative permittivity of each layer from
   floor to lid. Across box width a, cell indices of the strip are first through
   first+count-1. The wall cells must be clear. modes is the last retained
   harmonic; increase it separately from the number of cells. Returns 1 on
   success, 0 for invalid geometry, insufficient rank, or arithmetic/allocation
   failure. A failure leaves out unchanged. All four PEC walls are at zero. */
static inline int mk_mom_layer_line(int layers, const double *h, const double *er,
        int sheet, double a, int cells, int first, int count, int modes,
        mk_mom_layer_line_result *out)
{
    if (!h || !er || !out || sheet < 1 || sheet >= layers || !isfinite(a) || a <= 0.0 ||
        cells < 3 || cells > (1 << 28) || count < 1 || count > cells-2 ||
#if defined(MK_MUTATE) && MK_MUTATE == 2483
        first < 0 || first > cells-count ||
#else
        first < 1 || first >= cells-count ||
#endif
        modes < count || !mk_zlin_shape_(count, count)) return 0;
    for (int i = 0; i < layers; ++i)
        if (!isfinite(h[i]) || h[i] <= 0.0 || !isfinite(er[i]) || er[i] <= 0.0) return 0;

    const int length = 2*cells;
    mk_fftm plan;
    if (mk_fftm_plan(&plan, length)) return 0;
    const size_t aux = mk_fftm_scratch_(&plan);
    double complex *kernel = calloc(2*(size_t)length, sizeof *kernel);
    double complex *work = malloc(((size_t)length + aux) * sizeof *work);
    double complex *matrix = malloc((size_t)count * (size_t)count * sizeof *matrix);
    double complex *charge = malloc((size_t)count * sizeof *charge);
    int *piv = malloc((size_t)count * sizeof *piv);
    int ok = 0;
    if (!kernel || !work || !matrix || !charge || !piv) goto finish;

    for (int i = 0; i < modes; ++i) {
        const int m = i+1, bin = m % length;
        if (!bin) continue;  /* A full number of wavelengths per pulse. */
#if defined(MK_MUTATE) && MK_MUTATE == 2477
        if (m >= length) continue;
#endif
        const double ka = MK_FFT_PI * (double)m;
        const double sinc = sin(MK_FFT_PI * (double)bin / (double)length) * ((double)length / ka);
#if defined(MK_MUTATE) && MK_MUTATE == 2475
        const double weight = 0.5 * sinc / ka;
#else
        const double weight = 0.5 * sinc * sinc / ka;
#endif
        const double filled = mk_mom_layer_line_green_(ka, a, h, er, sheet, layers);
#if defined(MK_MUTATE) && MK_MUTATE == 2484
        const double air = filled;
#else
        const double air = mk_mom_layer_line_green_(ka, a, h, NULL, sheet, layers);
#endif
        kernel[bin] += weight*filled;
        kernel[length-bin] += weight*filled;
        kernel[length+bin] += weight*air;
        kernel[2*length-bin] += weight*air;
    }
    /* A complex-packed pair leaks roundoff from the larger medium's kernel
       into the other when the two permittivities have very different scales. */
#if defined(MK_MUTATE) && MK_MUTATE == 2485
    for (int i = 0; i < length; ++i) kernel[i] += (double complex)I*creal(kernel[length+i]);
#endif
    mk_fftm_x_(&plan, kernel, work, aux ? work+length : NULL, 1);
    mk_fftm_x_(&plan, kernel+length, work, aux ? work+length : NULL, 1);
    const double q = mk_mom_layer_line_charge_(kernel, first, count, matrix, charge, piv);
    const double q0 = mk_mom_layer_line_charge_(kernel+length, first, count, matrix, charge, piv);
    const double c = 299792458.0, eps0 = 8.8541878188e-12;
    if (q > 0.0 && q0 > 0.0) {
        mk_mom_layer_line_result r;
        r.capacitance = eps0*q;
#if defined(MK_MUTATE) && MK_MUTATE == 2482
        r.vacuum_capacitance = eps0*q;
#else
        r.vacuum_capacitance = eps0*q0;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2481
        r.eps_eff = q0/q;
#else
        r.eps_eff = q/q0;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2480
        r.z0 = 1.0 / (c*eps0*q);
#else
        r.z0 = (1.0/(c*eps0)) / (sqrt(q)*sqrt(q0));
#endif
        if (r.capacitance > 0.0 && isfinite(r.capacitance) &&
            r.vacuum_capacitance > 0.0 && isfinite(r.vacuum_capacitance) &&
            r.eps_eff > 0.0 && isfinite(r.eps_eff) && r.z0 > 0.0 && isfinite(r.z0)) {
            *out = r;
            ok = 1;
        }
    }
finish:
    free(piv); free(charge); free(matrix); free(work); free(kernel);
    mk_fftm_free(&plan);
    return ok;
}

#endif
