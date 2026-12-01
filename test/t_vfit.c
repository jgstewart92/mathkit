#include "../include/mk_vfit.h"
#include "t.h"
#include <inttypes.h>

enum { coarse = 1025, fine = 2049, max_samples = 64 };
static const double tolerance = 0.02;

typedef struct {
    int calls, fail_at, single_rc;
    double at[max_samples];
} response;

static double complex network(double omega, int single_rc)
{
    double complex s = (double complex)I*omega;
    double complex resonance = 0.7*0.024*s/(s*s+0.024*s+2);
    return resonance + (single_rc ? 0.04/(1+s) : 0.02/(1+s)+0.02/(1+4*s));
}

static int observe(double omega, double complex *value, void *opaque)
{
    response *r = opaque;
    *value = network(omega,r->single_rc);
    if (r->calls >= max_samples) return -1;
    r->at[r->calls++] = omega;
    return r->calls == r->fail_at;
}

static void seed(double complex *pole)
{
    pole[0] = -0.1 + (double complex)I;
    pole[1] = conj(pole[0]);
    pole[2] = -1;
}

static double measured_error(const mk_vfit_model *m, int single_rc, int intervals)
{
    double worst = 0;
    for (int i = 0; i <= intervals; ++i) {
        double omega = 2.0*i/intervals;
        double complex value;
        if (mk_vfit_eval(m,(double complex)I*omega,&value)) return HUGE_VAL;
        worst = fmax(worst,cabs(value-network(omega,single_rc)));
    }
    return worst;
}

/* On 0 <= w <= 2, the derivative of r/(i*w-p) is at most
   |r|/dist(p,i[0,2])^2. Sum the bounds of both models. The band-pass
   pole is -gamma+i*b and its residue magnitude is gain*gamma*|p|/b. */
static double slope_bound(const mk_vfit_model *m)
{
    double g = 0.012, b = sqrt(2-g*g), r = 0.7*g*sqrt(2.0)/b;
    double bound = r/(g*g) + r/2 + 0.02 + 4*0.02;
    for (int k = 0; k < m->order; ++k) {
        double freq = cimag(m->pole[k]);
        double dy = fmax(0.0,fmax(-freq,freq-2));
        double dist = hypot(creal(m->pole[k]),dy);
        bound += cabs(m->residue[k])/dist/dist;
    }
    return bound;
}

static int design(double *grid, int ngrid, int *best_count, double *true_error)
{
    enum { intervals = 32768, budget = 30 };
    for (int k = 0; k < ngrid; ++k) grid[k] = 2.0*k/(ngrid-1);
    double complex poles[3], res[3] = {0};
    double d = 0;
    mk_vfit_model m = {3,1,1,poles,res,&d,NULL};
    int selected[budget];
    response sampled = {0};
    mk_vfit_sampling result;
    seed(poles);
    int rc = mk_vfit_adaptive(&m,grid,ngrid,5,budget,3,1,tolerance,
                              observe,&sampled,selected,&result);
    int used = result.used;
    int duplicates = 0, mismatches = 0;
    for (int i = 0; i < used; ++i) {
        mismatches += sampled.at[i] != grid[selected[i]];
        for (int j = 0; j < i; ++j) duplicates += selected[j] == selected[i];
    }
    CHECK(rc == 0 && sampled.calls == used && !duplicates && !mismatches,
          "grid %d successful calls %d == %d, repeats %d == 0, mismatches %d == 0, status %d == 0",
          ngrid,sampled.calls,used,duplicates,mismatches,rc);
    double err = rc < 0 ? HUGE_VAL : measured_error(&m,0,intervals);
    double upper = rc < 0 ? HUGE_VAL : err+slope_bound(&m)/intervals;
    double indicator = fmax(result.change,fmax(result.prediction,result.residual));
    CHECK(!rc && upper <= tolerance && indicator <= tolerance,
          "grid %d resonance maximum %.9g, continuum upper bound %.9g, sampling indicator %.9g <= %.9g",
          ngrid,err,upper,indicator,tolerance);
    *true_error = err;
    if (rc < 0) return used;

    double w[budget];
    double complex v[budget];
    mk_vfit_work work = {0};
    if (mk_vfit_work_init(&work,&m,budget)) return -1;
    double complex earlier[fine];
    double maximum_change = -1, selected_change = -1;
    int select_ok = used >= 7;
    if (select_ok) {
        for (int j = 0; j < 6; ++j) {
            w[j] = grid[selected[j]];
            v[j] = network(w[j],0);
        }
        for (int n = 5; n <= 6 && select_ok; ++n) {
            seed(poles);
            select_ok = !mk_vfit_fit(&m,n,w,v,3,1,&work);
            for (int g = 0; g < ngrid && select_ok; ++g) {
                double complex value;
                select_ok = !mk_vfit_eval(&m,(double complex)I*grid[g],&value);
                if (!select_ok) break;
                if (n == 5) earlier[g] = value;
                else {
                    int observed = 0;
                    for (int j = 0; j < n; ++j) observed |= selected[j] == g;
                    double delta = cabs(value-earlier[g]);
                    if (!observed) maximum_change = fmax(maximum_change,delta);
                    if (g == selected[6]) selected_change = delta;
                }
            }
        }
    }
    CHECK(select_ok && maximum_change > 0 && selected_change >= maximum_change*(1-1e-12),
          "first disagreement-directed observation: change %.9g >= %.9g (grid %d)",
          selected_change,maximum_change*(1-1e-12),ngrid);
    int first_uniform = 0;
    double first_upper = HUGE_VAL, smaller_best = HUGE_VAL;
    for (int n = 2; n <= budget; ++n) {
        for (int j = 0; j < n; ++j) {
            int index = (j*(ngrid-1)+(n-1)/2)/(n-1);
            w[j] = grid[index];
            v[j] = network(w[j],0);
        }
        seed(poles);
        if (mk_vfit_fit(&m,n,w,v,3,1,&work)) continue;
        double emax = measured_error(&m,0,intervals);
        if (n <= used) smaller_best = fmin(smaller_best,emax);
        double certified = emax+slope_bound(&m)/intervals;
        if (!first_uniform && certified <= tolerance) {
            first_uniform = n;
            first_upper = certified;
        }
        if (first_uniform && n >= used) break;
    }
    CHECK(!rc && upper <= tolerance && used < first_uniform &&
          smaller_best > tolerance && isfinite(smaller_best),
          "grid %d adaptive calls %d < uniform %d at tolerance %.9g, adaptive bound %.9g, best uniform error through %d calls %.9g, passing uniform bound %.9g",
          ngrid,used,first_uniform,tolerance,upper,used,smaller_best,first_upper);
    *best_count = first_uniform;
    mk_vfit_work_free(&work);
    return used;
}

static uint64_t hash_bytes(uint64_t hash, const void *data, size_t size)
{
    const unsigned char *p = data;
    for (size_t k = 0; k < size; ++k) hash = (hash^p[k])*UINT64_C(1099511628211);
    return hash;
}

static void fitted_scattering(void)
{
    enum { samples = 17, ports = 2, entries = ports*ports };
    double omega[samples], direct[entries] = {0}, saved_d[entries];
    double complex pole = -1, residue[entries] = {0}, target[samples*entries], s[entries];
    const double u[2] = {0.6,0.8}, v[2] = {-0.8,0.6};
    mk_vfit_model m = {1,ports,ports,&pole,residue,direct,NULL};
    for (int k = 0; k < samples; ++k) {
        omega[k] = 12.0*k/(samples-1);
        for (int i = 0; i < ports; ++i)
            for (int j = 0; j < ports; ++j)
                target[k*entries+i*ports+j] = 1.2*u[i]*v[j]*3.0 /
                                              (3.0+(double complex)I*omega[k]);
    }
    mk_vfit_work work = {0};
    int fit = mk_vfit_work_init(&work,&m,samples);
    if (!fit) fit = mk_vfit_fit(&m,samples,omega,target,3,1,&work);
    mk_vfit_work_free(&work);
    mk_vfit_band band = {0,0};
    int count = fit ? -1 : mk_vfit_bands(&m,1,&band,1);
    double endpoint_error = fabs(band.hi-3*sqrt(1.2*1.2-1));
    CHECK(!fit && count == 1 && band.lo == 0 && endpoint_error < 1e-11,
          "sampled two-port fit to continuous violation band: fit %d == 0, bands %d == 1, lower %.9g == 0, upper error %.9g < 1e-11",
          fit,count,band.lo,endpoint_error);
    if (fit || count != 1) return;
    double complex saved_pole = pole;
    memcpy(saved_d,direct,sizeof direct);
    mk_vfit_passivity_report report = {0};
    int rc = mk_vfit_enforce(&m,samples,omega,target,32,&report);
    double max_gain = 0, rss = 0;
    for (int k = 0; k <= 2048; ++k) {
        double w = 12.0*k/2048;
        if (mk_vfit_eval(&m,(double complex)I*w,s)) { max_gain = HUGE_VAL; break; }
        double trace = 0;
        for (int h = 0; h < entries; ++h) {
            double z = cabs(s[h]);
            trace += z*z;
            if (k%128 == 0) rss = hypot(rss,cabs(s[h]-target[(k/128)*entries+h]));
        }
        double det = cabs(s[0]*s[3]-s[1]*s[2]);
        double largest = sqrt(0.5*(trace+sqrt(fmax(0.0,trace*trace-4*det*det))));
        max_gain = fmax(max_gain,largest);
    }
    rss /= sqrt((double)(samples*entries));
    uint64_t bits = hash_bytes(UINT64_C(14695981039346656037),&pole,sizeof pole);
    bits = hash_bytes(bits,residue,sizeof residue);
    bits = hash_bytes(bits,direct,sizeof direct);
    bits = hash_bytes(bits,&band.lo,sizeof band.lo);
    bits = hash_bytes(bits,&band.hi,sizeof band.hi);
    bits = hash_bytes(bits,&report.rms_after,sizeof report.rms_after);
    int fixed = saved_pole == pole && memcmp(saved_d,direct,sizeof direct) == 0;
    int final_bands = mk_vfit_bands(&m,1,NULL,0);
    CHECK(!rc && fixed && !final_bands && max_gain <= 1+1e-9 &&
          report.rms_before < 1e-12 && fabs(rss-report.rms_after) < 2e-15,
          "sampled two-port residue repair: status %d == 0, fixed poles and D %d == 1, bands %d == 0, peak %.12g <= 1.000000001, RMS %.9g to %.9g, report error %.3g < 2e-15, bits %016" PRIx64,
          rc,fixed,final_bands,max_gain,report.rms_before,rss,fabs(rss-report.rms_after),bits);
}

int main(void)
{
    fitted_scattering();
    double grid[fine], coarse_error = 0, refined_error = 0;
    int uniform = 0, refined_uniform = 0;
    int used = design(grid,coarse,&uniform,&coarse_error);
    int finer = design(grid,fine,&refined_uniform,&refined_error);
    CHECK(used > 0 && finer > 0 && uniform > 0 && refined_uniform > 0 &&
          fmax(coarse_error,refined_error) <= tolerance,
          "candidate refinement %d to %d calls, maximum true errors %.9g and %.9g <= %.9g",
          used,finer,coarse_error,refined_error,tolerance);

    double complex poles[3], res[3] = {0};
    double d = 0;
    mk_vfit_model m = {2,1,1,poles,res,&d,NULL};
    int index[max_samples];
    mk_vfit_sampling report;
    response sampled = {0};
    sampled.single_rc = 1;
    for (int i = 0; i < coarse; ++i) grid[i] = 2.0*i/(coarse-1);
    seed(poles);
    int rc = mk_vfit_adaptive(&m,grid,coarse,5,32,3,1,tolerance,observe,&sampled,index,&report);
    double actual = rc < 0 ? HUGE_VAL : measured_error(&m,1,32768);
    CHECK(rc == 1 && report.used == 32 && isfinite(actual),
          "withheld measurement on an underfit resonance: status %d == 1, calls %d == 32, true error %.9g at tolerance %.9g",
          rc,report.used,actual,tolerance);

    m = (mk_vfit_model){0,1,1,NULL,NULL,&d,NULL};
    sampled = (response){0};
    rc = mk_vfit_adaptive(&m,grid,3,2,3,0,1,0,observe,&sampled,index,&report);
    CHECK(rc == 1 && report.used == 3 && report.residual > 0,
          "data exhausted above zero tolerance: status %d == 1, calls %d == 3, residual %.9g > 0",
          rc,report.used,report.residual);
    sampled = (response){0};
    rc = mk_vfit_adaptive(&m,grid,3,2,3,0,1,1,observe,&sampled,index,&report);
    CHECK(rc == 0 && report.used == 3 && report.residual <= 1,
          "all grid entries observed: status %d == 0, calls %d == 3, residual %.9g <= 1",
          rc,report.used,report.residual);
    sampled = (response){0};
    sampled.fail_at = 3;
    d = 17;
    rc = mk_vfit_adaptive(&m,grid,8,2,8,0,1,1,observe,&sampled,index,&report);
    CHECK(rc < 0 && d == 17 && report.used == 2 && sampled.calls == 3,
          "failed callback preserves model: status %d < 0, D %.9g == 17, accepted %d == 2, attempted %d == 3",
          rc,d,report.used,sampled.calls);
    sampled = (response){0};
    grid[1] = grid[0];
    rc = mk_vfit_adaptive(&m,grid,8,2,8,0,1,1,observe,&sampled,index,&report);
    CHECK(rc < 0 && report.used == 0 && sampled.calls == 0,
          "duplicate frequency rejected before acquisition: status %d < 0, calls %d == 0",rc,sampled.calls);
    return wrong;
}
