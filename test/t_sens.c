/* Pick-freeze indices against analytic variance decompositions, intervals against a direct block bootstrap,
   marginal bands against sorted values, and elementary effects recovered independently from trajectory points. */
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int fail_after = -1;
static void *sens_malloc(size_t n)
{
    if (fail_after == 0) return NULL;
    if (fail_after > 0) --fail_after;
    return malloc(n);
}
static void *sens_calloc(size_t n, size_t size)
{
    if (fail_after == 0) return NULL;
    if (fail_after > 0) --fail_after;
    return calloc(n, size);
}
#define malloc sens_malloc
#define calloc sens_calloc
#include "../include/mk_sens.h"
#undef calloc
#undef malloc
#include "t.h"

static int close_to(double a, double b, double tol)
{
    return isfinite(a) && isfinite(b) && fabs(a - b) <= tol;
}

static void design_rows(void)
{
    enum { D = 3, G = 2, R = 3, N = 8, K = G + 2 };
    const int groups[D] = {1, 0, 1};
    mk_sens_design a = {0}, copy = {0};
    int rc = mk_sens_make(&a, D, NULL, G, groups, R, N, 6793);
    int repeated = !mk_sens_make(&copy, D, NULL, G, groups, R, N, 6793);
    if (rc || !repeated || a.rows != R*N*K || copy.rows != a.rows) {
        CHECK(0, "Sobol design dimensions and allocation"); goto done;
    }
    int hybrids = 1, distinct = 0, stratified = 1;
    for (int r = 0; r < R; ++r) {
        unsigned bins[2][D] = {{0}};
        for (int i = 0; i < N; ++i) {
            const double *p = a.x + (r*N + i)*K*D;
            for (int j = 0; j < D; ++j) {
                distinct |= p[j] != p[D + j];
                for (int b = 0; b < 2; ++b) {
                    const double v = p[b*D + j];
                    if (v >= 0 && v < 1) bins[b][j] |= 1u << (int)(N*v);
                }
                for (int g = 0; g < G; ++g)
                    hybrids &= p[(2+g)*D+j] == p[(groups[j]==g ? D : 0)+j];
            }
        }
        for (int b = 0; b < 2; ++b)
            for (int j = 0; j < D; ++j) stratified &= bins[b][j] == (1u<<N)-1;
    }
    CHECK(hybrids && distinct, "grouped hybrids exchange just the selected columns of two distinct margins");
    CHECK(stratified, "both Sobol margins fill every one-dimensional stratum");
    CHECK(!memcmp(a.x, copy.x, a.rows*D*sizeof(double)) &&
          memcmp(a.x, a.x+N*K*D, N*K*D*sizeof(double)),
          "the design seed replays the points and each replicate has its own scramble");
done:
    mk_sens_free(&a); mk_sens_free(&copy);

    const mk_sens_input laws[] = {{MK_SENS_UNIFORM, -3, 7}, {MK_SENS_NORMAL, 3, 2},
                                   {MK_SENS_GAMMA, 2, 4}, {MK_SENS_T, 5, 0}};
    int ok = !mk_sens_make(&a, 4, NULL, 4, NULL, 1, 4, 823) &&
             !mk_sens_make(&copy, 4, laws, 4, NULL, 1, 4, 823);
    if (ok) for (size_t i = 0; i < a.rows; ++i) {
        const double *u = a.x+4*i, *x = copy.x+4*i;
        ok &= close_to((x[0]+3)/10, u[0], 2e-15) && close_to(mk_norm_cdf((x[1]-3)/2), u[1], 2e-13)
           && close_to(mk_gamma_p(2, x[2]/4), u[2], 2e-13) && close_to(mk_t_cdf(x[3], 5), u[3], 2e-13);
    }
    CHECK(ok, "uniform, normal, gamma and Student quantiles recover all four original probabilities");
    mk_sens_free(&a); mk_sens_free(&copy);
}

static void model(const double *u, double *y)
{
    const double z = (2*u[2]-1)*T_PI, z2 = z*z;
    const double t = sin((2*u[1]-1)*T_PI);
    y[0] = sin((2*u[0]-1)*T_PI)*(1 + 0.1*z2*z2) + 7*t*t;
    y[1] = fabs(4*u[0]-2)*(fabs(4*u[1]-2)+1)*(fabs(4*u[2]-2)+4)/10;
    y[2] = u[0]+2*u[1];
    y[3] = (2*u[0]-1)*(2*u[2]-1);
}

static void analytic_rows(void)
{
    mk_sens_design d = {0};
    if (mk_sens_make(&d, 3, NULL, 3, NULL, 8, 1024, 46801)) {
        CHECK(0, "analytic model design"); return;
    }
    double *y = malloc(d.rows*4*sizeof *y);
    if (!y) { CHECK(0, "analytic model results allocation"); mk_sens_free(&d); return; }
#ifdef _OPENMP
    #pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < d.rows; ++i) model(d.x+3*i, y+4*i);
    mk_sens_index ans[12];
    const int ok = !mk_sens_analyze(&d, 4, y, NULL, 0, .95, 128, ans);
    const double bp4 = 0.1*pow(T_PI,4), v1 = 0.5*pow(1+bp4/5,2), v2 = 49.0/8;
    const double v13 = 0.5*bp4*bp4*(1.0/9 - 1.0/25), vi = v1+v2+v13;
    const double si[3] = {v1/vi, v2/vi, 0}, ti[3] = {(v1+v13)/vi, v2/vi, v13/vi};
    const double v[3] = {1.0/3, 1.0/12, 1.0/75}, second = (1+v[0])*(1+v[1])*(1+v[2]);
    const double additive[3] = {.2,.8,0}, interaction[3] = {1,0,1};
    int ish = ok, g = ok, linear = ok, pure = ok;
    if (ok) for (int j = 0; j < 3; ++j) {
        ish &= close_to(ans[j].first, si[j], .04) && close_to(ans[j].total, ti[j], .04);
        const double sj = v[j]/(second-1);
        g &= close_to(ans[3+j].first, sj, .025) && close_to(ans[3+j].total, sj*second/(1+v[j]), .025);
        linear &= close_to(ans[6+j].first, additive[j], .012) && close_to(ans[6+j].total, additive[j], .012);
        pure &= close_to(ans[9+j].first, 0, .035) && close_to(ans[9+j].total, interaction[j], .035);
    }
    CHECK(ish, "Ishigami first and total effects including the third input's pure interaction");
    CHECK(g, "Sobol g first and total effects from independent factors' second moments");
    CHECK(linear, "additive variance shares are 1/5, 4/5 and zero for both indices");
    CHECK(pure, "a centered two-factor product has zero main effects and unit active totals");
    free(y); mk_sens_free(&d);

    const int group[3] = {0,1,0};
    if (mk_sens_make(&d, 3, NULL, 2, group, 8, 128, 8097)) { CHECK(0, "interaction group design"); return; }
    y = malloc(d.rows*sizeof *y);
    if (!y) { CHECK(0, "group results allocation"); mk_sens_free(&d); return; }
    for (size_t i = 0; i < d.rows; ++i) y[i] = (2*d.x[3*i]-1)*(2*d.x[3*i+2]-1);
    const int grouped = !mk_sens_analyze(&d, 1, y, NULL, 0, .95, 0, ans);
    CHECK(grouped && close_to(ans[0].first, 1, .10) && close_to(ans[0].total, 1, .10) &&
          close_to(ans[1].first, 0, .001) && close_to(ans[1].total, 0, .001) && isnan(ans[1].first_lo),
          "grouping both interacting inputs assigns their joint contribution to the group");
    free(y); mk_sens_free(&d);
}

/* Independent reference: enumerate the selected raw A, B and hybrid model evaluations for each draw. */
static void reference_draw(const double *y, const int *block, int r, int n, int g, double result[2])
{
    double sum = 0, sq = 0, first = 0, total = 0;
    for (int t = 0; t < r; ++t) for (int i = 0; i < n; ++i) {
        const double *a = y + (block[t]*n+i)*(2+g);
        sum += a[0]+a[1];
    }
    const double mean = sum/(2*r*n);
    for (int t = 0; t < r; ++t) for (int i = 0; i < n; ++i) {
        const double *a = y+(block[t]*n+i)*(2+g), delta = a[2] - a[0];
        sq += (a[0]-mean)*(a[0]-mean) + (a[1]-mean)*(a[1]-mean);
        first += (a[1]-mean)*delta;
        total += delta*delta;
    }
    result[0] = 2*first/sq;
    result[1] = total/sq;
}
static int increasing(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}
static double order7(const double *sorted, int n, double q)
{
    double rank = (n-1)*q;
    int k = (int)rank;
    if (k == n-1) return sorted[k];
    return sorted[k] + (rank-k)*(sorted[k+1]-sorted[k]);
}

static void bootstrap_rows(void)
{
    enum {R = 5, N = 4, G = 2, BOOT = 191};
    mk_sens_design d = {0};
    if (mk_sens_make(&d, 2, NULL, G, NULL, R, N, 10739)) { CHECK(0, "bootstrap design"); return; }
    double y[R*N*(2+G)];
    for (size_t i = 0; i < d.rows; ++i) y[i] = d.x[2*i]*d.x[2*i] + 2*d.x[2*i+1];
    mk_sens_index v[G], repeat[G], other[G], narrow[G];
    const uint64_t seed = 235109;
    int ok = !mk_sens_analyze(&d,1,y,NULL,BOOT,.9,seed,v)
          && !mk_sens_analyze(&d,1,y,NULL,BOOT,.9,seed,repeat)
          && !mk_sens_analyze(&d,1,y,NULL,BOOT,.9,seed+1,other)
          && !mk_sens_analyze(&d,1,y,NULL,BOOT,.5,seed,narrow);
    double values[2][BOOT], both[2];
    int draw[R]; mk_rng rng;
    mk_rng_seed2(&rng, seed, 0);
    for (int b = 0; b < BOOT; ++b) {
        for (int t = 0; t < R; ++t) draw[t] = (int)mk_rng_below(&rng, R);
        reference_draw(y, draw, R, N, G, both);
        values[0][b] = both[0]; values[1][b] = both[1];
    }
    for (int k = 0; k < 2; ++k) qsort(values[k], BOOT, sizeof(double), increasing);
    CHECK(ok && close_to(v[0].first_lo, order7(values[0], BOOT, .05), 2e-13) &&
          close_to(v[0].first_hi, order7(values[0], BOOT, .95), 2e-13) &&
          close_to(v[0].total_lo, order7(values[1], BOOT, .05), 2e-13) &&
          close_to(v[0].total_hi, order7(values[1], BOOT, .95), 2e-13),
          "confidence endpoints equal a bootstrap over whole independent scrambles");
    CHECK(ok && !memcmp(v, repeat, sizeof v) && memcmp(v, other, sizeof v) &&
          v[0].first == other[0].first && v[0].total == other[0].total,
          "bootstrap seed replays all result bytes and changes just the resampling");
    CHECK(ok && narrow[0].first_lo >= v[0].first_lo && narrow[0].first_hi <= v[0].first_hi &&
          narrow[0].total_hi < v[0].total_hi && narrow[0].total_lo >= v[0].total_lo,
          "the requested confidence level selects the corresponding narrower interval");
    mk_sens_free(&d);
}

static void bands_and_refusals(void)
{
    enum { N=4, R=2, G=2, M=2, ROWS=R*N*(G+2) };
    mk_sens_design d = {0};
    if (mk_sens_make(&d,2,NULL,G,NULL,R,N,213)) { CHECK(0,"marginal band design"); return; }
    double y[ROWS*M], saved[ROWS*M], bands[10], oldband[10];
    const double q[] = {1,.25,0,.5,.25};
    const double expect[] = {15,3.75,0,7.5,3.75,32,9.5,2,17,9.5};
    for (int i = 0; i < ROWS; ++i) {
        const int k = i%4, j = i/4;
        y[M*i] = k < 2 ? 2*j+k : 100+i;
        y[M*i+1] = 32-2*y[M*i];
    }
    memcpy(saved,y,sizeof y);
    const int rc = mk_sens_bands(&d,M,y,NULL,5,q,bands);
    CHECK(!rc && !memcmp(bands,expect,sizeof bands) && !memcmp(y,saved,sizeof y),
          "unsorted, repeated and endpoint quantiles use both base margins and preserve model data");
    mk_sens_index idx[M*G], original[M*G];
    memset(idx,0x51,sizeof idx); memcpy(original,idx,sizeof idx);
    memset(bands,0x51,sizeof bands); memcpy(oldband,bands,sizeof bands);
    unsigned char failed[ROWS] = {0}; failed[ROWS-1] = 1;
    int masked = mk_sens_analyze(&d,M,y,failed,0,.95,1,idx)==MK_SENS_FAILED &&
                 mk_sens_bands(&d,M,y,failed,5,q,bands)==MK_SENS_FAILED;
    int atomic = !memcmp(idx,original,sizeof idx) && !memcmp(bands,oldband,sizeof bands);
    CHECK(masked && atomic, "a marked hybrid row refuses indices and bands while preserving both outputs");
    memcpy(idx,original,sizeof idx); memcpy(bands,oldband,sizeof bands);
    y[ROWS*M-1] = INFINITY;
    int nonfinite = mk_sens_analyze(&d,M,y,NULL,0,.95,1,idx)==MK_SENS_FAILED &&
                    mk_sens_bands(&d,M,y,NULL,5,q,bands)==MK_SENS_FAILED;
    y[ROWS*M-1] = NAN;
    nonfinite &= mk_sens_analyze(&d,M,y,NULL,0,.95,1,idx)==MK_SENS_FAILED;
    CHECK(nonfinite && !memcmp(idx,original,sizeof idx) && !memcmp(bands,oldband,sizeof bands),
          "infinite or NaN model output in the last hybrid refuses the entire result");
    memcpy(idx,original,sizeof idx);
    for (int i = 0; i < ROWS; ++i) y[M*i+1] = 42;
    int constant = mk_sens_analyze(&d,M,y,NULL,0,.95,1,idx);
    CHECK(constant==MK_SENS_CONSTANT && !memcmp(idx,original,sizeof idx),
          "a constant second output leaves the first output untouched");
    memcpy(idx,original,sizeof idx);
    int levels = 0;
    for (int i = 0; i < ROWS; ++i) {
        const double x = 5+d.x[(size_t)i*(size_t)d.d], sum = 1.1+x;
        y[M*i+1] = sum-x; /* 1.1, but for the rounding of the sum */
        levels += y[M*i+1] != 1.1;
    }
    constant = mk_sens_analyze(&d,M,y,NULL,0,.95,1,idx);
    CHECK(levels > 0 && constant==MK_SENS_CONSTANT && !memcmp(idx,original,sizeof idx),
          "an output that varies by its own rounding alone has no indices (%d of %d rows off 1.1)",levels,(int)ROWS);
    mk_sens_free(&d);
    const int empty_group[] = {0,0};
    const mk_sens_input invalid[] = {{MK_SENS_NORMAL, 1, -1},{MK_SENS_UNIFORM,1,2}};
    unsigned char initial[sizeof d]; memcpy(initial, &d, sizeof d);
    int bad = mk_sens_make(&d,2,NULL,2,empty_group,2,4,1)==MK_SENS_INVALID;
    if (bad) bad = mk_sens_make(&d,2,invalid,2,NULL,2,4,1)==MK_SENS_INVALID &&
                   mk_sens_make(&d,2,NULL,2,NULL,2,3,1)==MK_SENS_INVALID &&
                   mk_sens_make(&d,2,NULL,2,NULL,2,(SIZE_MAX>>1)+1,1)==MK_SENS_INVALID;
    CHECK(bad && !memcmp(initial,&d,sizeof d),
          "empty groups, invalid law parameters, non-net sizes and size overflow refuse an untouched design");
    mk_sens_free(&d);
}

static void morris_rows(void)
{
    enum { D=3, R=20, L=4, M=2 };
    mk_morris_design d = {0};
    if (mk_morris_make(&d,D,NULL,R,L,1387)) { CHECK(0,"Morris trajectory design"); return; }
    double y[R*(D+1)*M], effects[M][D][R] = {{{0}}};
    int shape = d.rows==R*(D+1) && close_to(d.delta, 2.0/3, 1e-15);
    int varied = 0, first_order[D] = {0};
    for (size_t i = 0; i < d.rows; ++i) {
        const double *x=d.x+D*i;
        for (int j=0;j<D;++j) shape &= x[j]>=0 && x[j]<=1 && fabs(3*x[j]-round(3*x[j]))<1e-14;
        y[M*i]=2*x[0]-3*x[1]; y[M*i+1]=(2*x[0]-1)*(2*x[1]-1) + x[2];
    }
    for (int r=0;r<R;++r) {
        unsigned changed=0;
        for (int i=0;i<D;++i) {
            const int row=(D+1)*r+i;
            int k=-1;
            for (int j=0;j<D;++j) if (d.x[(row+1)*D+j]!=d.x[row*D+j]) {
                if (k>=0) shape=0;
                k=j;
            }
            if (k<0) { shape=0; continue; }
            const double h=d.x[(row+1)*D+k]-d.x[row*D+k];
            shape &= close_to(fabs(h),2.0/3,1e-14) && d.step[r*D+i]==(h>0?k+1:-k-1);
            changed |= 1u<<k;
            if (r==0) first_order[i]=k;
            else varied |= first_order[i]!=k;
            for (int o=0;o<M;++o) effects[o][k][r]=(y[(row+1)*M+o]-y[row*M+o])/h;
        }
        shape &= changed == (1u<<D)-1;
    }
    CHECK(shape && varied, "Morris trajectories permute the inputs and change each once on the four-level grid");
    mk_morris_effect ans[M*D];
    const int ok = !mk_morris_analyze(&d,M,y,NULL,ans);
    CHECK(ok && close_to(ans[0].mu,2,1e-13) && close_to(ans[1].mu,-3,1e-13) && ans[2].mu==0,
          "signed elementary effects recover positive, negative and inactive linear slopes");
    int spread=ok, magnitude=ok;
    if (ok) for (int k=0;k<D;++k) {
        double sum=0, abs_sum=0, sumsq=0;
        for (int r=0;r<R;++r) { sum+=effects[1][k][r]; abs_sum+=fabs(effects[1][k][r]); }
        for (int r=0;r<R;++r) sumsq+=pow(effects[1][k][r]-sum/R,2);
        spread &= close_to(ans[D+k].sigma,sqrt(sumsq/(R-1)),1e-12);
        magnitude &= close_to(ans[D+k].mu_star,abs_sum/R,1e-12);
    }
    CHECK(magnitude && ans[D].mu_star > fabs(ans[D].mu),
          "mean absolute elementary effects retain a factor whose signs cancel");
    CHECK(spread, "elementary-effect spread matches the independently measured sample standard deviation");
    mk_morris_effect before[M*D]; memcpy(before,ans,sizeof before);
    unsigned char failed[R*(D+1)] = {0}; failed[R*(D+1)-1]=1;
    int refused=mk_morris_analyze(&d,M,y,failed,ans)==MK_SENS_FAILED;
    y[M*R*(D+1)-1]=NAN;
    refused &= mk_morris_analyze(&d,M,y,NULL,ans)==MK_SENS_FAILED;
    CHECK(refused && !memcmp(before,ans,sizeof ans), "one failed trajectory point preserves all screening outputs");
    mk_morris_free(&d);
    const mk_sens_input normal={MK_SENS_NORMAL,3,2};
    int interior=!mk_morris_make(&d,1,&normal,6,4,1243);
    if(interior) for(size_t i=0;i<d.rows;++i) {
        double u=mk_norm_cdf((d.x[i]-3)/2);
        interior &= u>=.125-1e-14 && u<=.875+1e-14 && fabs(4*u-.5-round(4*u-.5))<1e-12;
    }
    CHECK(interior && d.delta==.5, "unbounded laws use the finite midpoint-grid probabilities and their actual step");
    mk_morris_free(&d);
}

static void many_factor_screen(void)
{
    enum { D=64, R=8 };
    mk_morris_design d={0};
    int ok = !mk_morris_make(&d,D,NULL,R,6,78189);
    double y[R*(D+1)];
    mk_morris_effect ans[D];
    if (ok && d.rows==R*(D+1)) {
        for (size_t i=0;i<d.rows;++i) {
            const double *x=d.x+i*D;
            y[i]=2*x[0]-5*x[17]+x[D-1];
        }
        ok = !mk_morris_analyze(&d,1,y,NULL,ans);
        if (ok) for (int j=0;j<D;++j) {
            const double slope=j==0 ? 2 : j==17 ? -5 : j==D-1 ? 1 : 0;
            ok &= close_to(ans[j].mu,slope,1e-12) && close_to(ans[j].mu_star,fabs(slope),1e-12)
               && close_to(ans[j].sigma,0,1e-12);
        }
    } else ok=0;
    CHECK(ok, "520 runs screen 64 inputs and identify all three active slopes");
    mk_morris_free(&d);
}

static void allocation_rows(void)
{
    mk_sens_design d={0};
    unsigned char empty[sizeof d]; memcpy(empty, &d, sizeof d);
    int reached=0, kept=1, refusals=0;
    for(int i=0;i<32;++i) {
        fail_after=i;
        const int rc=mk_sens_make(&d,2,NULL,2,NULL,2,4,7);
        fail_after=-1;
        if(!rc) { reached=1; break; }
        ++refusals;
        kept &= rc==MK_SENS_NOMEM && !memcmp(&d,empty,sizeof d);
    }
    CHECK(kept && reached && refusals > 0, "each failed design allocation leaves the empty object reusable");
    mk_sens_free(&d);
}

int main(void)
{
    design_rows();
    analytic_rows();
    bootstrap_rows();
    bands_and_refusals();
    morris_rows();
    many_factor_screen();
    allocation_rows();
    return wrong;
}
