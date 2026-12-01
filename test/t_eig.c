#include "../include/mk_eig.h"
#include "t.h"
#include <string.h>

struct re_quality {
    double similarity, orthogonality, roots;
    int structure;
};

static double re_max_error(double current, double x)
{
    return isfinite(x) ? fmax(current,x) : HUGE_VAL;
}

static void re_schur_case(int n, int companion, struct re_quality *quality)
{
    size_t nn = (size_t)n*n;
    double *a = malloc(nn*sizeof *a), *h = malloc(nn*sizeof *h), *q = malloc(nn*sizeof *q);
    double complex *w = malloc((size_t)n*sizeof *w);
    int *matched = calloc((size_t)n,sizeof *matched);
    if (!a || !h || !q || !w || !matched) {
        quality->similarity = quality->orthogonality = quality->roots = HUGE_VAL;
        ++quality->structure;
        goto done;
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            a[i*n+j] = companion ? (double)(i == (j+1)%n) : t_rand();
    memcpy(h,a,nn*sizeof *a);
    if (mk_real_schur(h,n,q,w) < 0) {
        quality->similarity = quality->orthogonality = HUGE_VAL;
        if (companion) quality->roots = HUGE_VAL;
        ++quality->structure;
        goto done;
    }
    double an = 0, ah = 0, orth = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double aq = 0, qt = 0, qq = 0;
            for (int k = 0; k < n; ++k) {
                aq += a[i*n+k]*q[k*n+j];
                qt += q[i*n+k]*h[k*n+j];
                qq += q[k*n+i]*q[k*n+j];
            }
            ah += (aq-qt)*(aq-qt);
            qq -= i == j;
            orth += qq*qq;
            an += a[i*n+j]*a[i*n+j];
            if (i > j+1 && h[i*n+j] != 0) ++quality->structure;
        }
        if (i > 0 && h[i*n+i-1] != 0) {
            double b = h[(i-1)*n+i], c = h[i*n+i-1];
            if (b == 0 || signbit(b) == signbit(c) || h[(i-1)*n+i-1] != h[i*n+i] ||
                cimag(w[i-1]) <= 0 || w[i] != conj(w[i-1]) ||
                (i > 1 && h[(i-1)*n+i-2] != 0)) ++quality->structure;
        }
        if (companion) {
            double angle = atan2(cimag(w[i]),creal(w[i]));
            int root = (int)lround(angle*n/(2*T_PI));
            root = (root+n)%n;
            ++matched[root];
            double theta = 2*T_PI*root/n;
            double err = hypot(creal(w[i])-cos(theta),cimag(w[i])-sin(theta));
            quality->roots = re_max_error(quality->roots,err/(n*DBL_EPSILON));
        }
    }
    quality->similarity = re_max_error(quality->similarity,sqrt(ah/an)/(n*DBL_EPSILON));
    quality->orthogonality = re_max_error(quality->orthogonality,sqrt(orth)/(n*DBL_EPSILON));
    if (companion)
        for (int i = 0; i < n; ++i) if (matched[i] != 1) quality->roots = HUGE_VAL;
done:
    free(matched);
    free(w);
    free(q);
    free(h);
    free(a);
}

static double re_vector_residual(const double *a, int n, const double complex *v, const double complex *w,
                                 double *unit, double *paired)
{
    double an = 0, worst = 0;
    for (int i = 0; i < n*n; ++i) an += a[i]*a[i];
    for (int j = 0; j < n; ++j) {
        double residual = 0, ss = 0;
        for (int i = 0; i < n; ++i) {
            double complex av = 0;
            for (int k = 0; k < n; ++k) av += a[i*n+k]*v[k*n+j];
            double dv = cabs(av-w[j]*v[i*n+j]), x = cabs(v[i*n+j]);
            residual += dv*dv;
            ss += x*x;
            if (cimag(w[j]) > 0 && j+1 < n)
                *paired = re_max_error(*paired,cabs(v[i*n+j+1]-conj(v[i*n+j])));
        }
        *unit = re_max_error(*unit,fabs(sqrt(ss)-1)/DBL_EPSILON);
        worst = re_max_error(worst,sqrt(residual/an)/(sqrt(ss)*n*DBL_EPSILON));
    }
    return worst;
}

static void re_vector_cases(void)
{
    enum { n = 7 };
    const double blocks[n*n] = {
        1,-2, 1, 0, 3,-2, 1,
        2, 1, 0, 3, 0, 4,-1,
        0, 0,-1, 1,-2, 0, 5,
        0, 0, 0, 3,-1, 4, 0,
        0, 0, 0, 1, 3, 2,-4,
        0, 0, 0, 0, 0,-2, 5,
        0, 0, 0, 0, 0, 0, 4
    };
    const int powers[n] = {3,-3,1,-2,4,-1,0};
    const int perm[n] = {2,4,0,5,3,6,1};
    double a[n*n], h[n*n];
    double complex v[n*n], w[n];
    double unit = 0, paired = 0, residual = 0;
    int status = 0;
    for (int kind = 0; kind < 2; ++kind) {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                a[i*n+j] = kind ? scalbn(blocks[perm[i]*n+perm[j]],powers[i]-powers[j]) : blocks[i*n+j];
        memcpy(h,a,sizeof h);
        int rc = mk_real_eig(h,n,v,w);
        status += rc != 0;
        if (rc >= 0) residual = re_max_error(residual,re_vector_residual(a,n,v,w,&unit,&paired));
        else unit = paired = residual = HUGE_VAL;
    }
    CHECK(!status && residual < 10, "real right vectors, original A: residual/(n eps norm A) %.8g < 10, status errors %d = 0",residual,status);
    CHECK(unit < 8, "real right vectors, unit length: error/eps %.8g < 8",unit);
    CHECK(paired == 0, "real conjugate columns: maximum difference %.8g = 0",paired);

    enum { m = 6 };
    double jordan[m*m], work[m*m];
    double complex jv[m*m], jw[m];
    int same = 0, chain = 0;
    double failure = 0, collinear = 0;
    for (int coupled = 0; coupled <= 1; ++coupled) {
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j) jordan[i*m+j] = i == j ? 3 : (double)(coupled && i+1 == j);
        memcpy(work,jordan,sizeof work);
        int rc = mk_real_eig(work,m,jv,jw);
        if (coupled) chain = rc;
        else same = rc;
        if (rc >= 0) {
            failure = re_max_error(failure,re_vector_residual(jordan,m,jv,jw,&unit,&paired));
            if (coupled) {
                for (int j = 1; j < m; ++j) {
                    double complex dot = 0;
                    for (int i = 0; i < m; ++i) dot += conj(jv[i*m])*jv[i*m+j];
                    collinear = re_max_error(collinear,fabs(1-cabs(dot)));
                }
            }
        } else failure = HUGE_VAL;
    }
    CHECK(same == 0 && chain == m-1 && failure < 10 && collinear < 8*DBL_EPSILON,
          "semisimple/Jordan: perturbed vectors %d/%d = 0/%d; residual/(n eps norm A) %.8g < 10, 1-|v1^H vj| %.8g < %.8g",
          same,chain,m-1,failure,collinear,8*DBL_EPSILON);

    double cj[16] = {0,-1,1,0, 1,0,0,1, 0,0,0,-1, 0,0,1,0}, copy[16];
    double complex cv[16], cw[4];
    memcpy(copy,cj,sizeof cj);
    int cwarn = mk_real_eig(copy,4,cv,cw);
    double cerror = cwarn >= 0 ? re_vector_residual(cj,4,cv,cw,&unit,&paired) : HUGE_VAL;
    CHECK(cwarn == 2 && cerror < 10,
          "complex Jordan chain: perturbed vectors %d = 2; residual/(n eps norm A) %.8g < 10",cwarn,cerror);
}

static void re_range_cases(void)
{
    double complex w[2];
    double a[4] = {1,0x1p55,0x1p-55,1};
    int status = mk_real_schur(a,2,NULL,w);
    double e = status < 0 ? HUGE_VAL :
        fmin(fmax(cabs(w[0]),cabs(w[1]-2)),fmax(cabs(w[1]),cabs(w[0]-2)));
    CHECK(e < 8*DBL_EPSILON, "real 2x2 roots 0,2 with reciprocal off-diagonals: max error %.8g < %.8g",e,8*DBL_EPSILON);

    const double extreme[4] = {0,0x1p-800,-0x1p800,0};
    memcpy(a,extreme,sizeof a);
    int d[2];
    mk_re_balance_(a,2,d);
    double bal = 0;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            bal = re_max_error(bal,fabs(a[i*2+j]-scalbn(extreme[i*2+j],d[j]-d[i])));
    bal = re_max_error(bal,fabs(fabs(a[1])-1));
    bal = re_max_error(bal,fabs(fabs(a[2])-1));
    CHECK(bal == 0, "binary balancing, reciprocal powers: similarity and unit off-diagonal error %.8g = 0",bal);
    memcpy(a,extreme,sizeof a);
    status = mk_real_eig(a,2,NULL,w);
    double pair = status != 0 ? HUGE_VAL :
        fmax(cabs(w[0]-(double complex)I),cabs(w[1]+(double complex)I));
    CHECK(pair < 8*DBL_EPSILON, "balanced values only at exponent spread 1600: max root error %.8g < %.8g",pair,8*DBL_EPSILON);

    memcpy(a,extreme,sizeof a);
    status = mk_real_schur(a,2,NULL,w);
    double direct = status != 0 ? HUGE_VAL :
        fmax(cabs(w[0]-(double complex)I),cabs(w[1]+(double complex)I));
    a[0] = 1; a[1] = 1; a[2] = -(1+DBL_EPSILON); a[3] = -1;
    status = mk_real_schur(a,2,NULL,w);
    double imag = sqrt(DBL_EPSILON);
    double close = status != 0 ? HUGE_VAL : fmax(cabs(w[0]/imag-(double complex)I),
                                                 cabs(w[1]/imag+(double complex)I));
    CHECK(direct < 8*DBL_EPSILON && close < 8*DBL_EPSILON,
          "real 2x2 reciprocal extremes and near-double root: relative errors %.8g, %.8g < %.8g",direct,close,8*DBL_EPSILON);

    double scale_err = 0;
    for (int s = -900; s <= 900; s += 1800) {
        double f = scalbn(1,s);
        a[0] = f; a[1] = -2*f; a[2] = 2*f; a[3] = f;
        status = mk_real_schur(a,2,NULL,w);
        if (status != 0) scale_err = HUGE_VAL;
        else {
            scale_err = re_max_error(scale_err,cabs(w[0]/f - (1+2*(double complex)I)));
            scale_err = re_max_error(scale_err,cabs(w[1]/f - (1-2*(double complex)I)));
        }
    }
    CHECK(scale_err < 8*DBL_EPSILON, "real Schur at binary exponents +/-900: relative error %.8g < %.8g",scale_err,8*DBL_EPSILON);
    int invalid = 0;
    double one = 3, q1 = 0;
    invalid += mk_real_schur(NULL,0,NULL,NULL) != 0;
    invalid += mk_real_eig(NULL,0,NULL,NULL) != 0;
    invalid += mk_real_schur(&one,1,&q1,w) != 0 || w[0] != 3 || q1 != 1;
    invalid += mk_real_eig(&one,-1,NULL,w) >= 0;
    invalid += mk_real_schur(&one,46341,NULL,w) >= 0;
    invalid += mk_real_schur(NULL,1,NULL,w) >= 0;
    one = HUGE_VAL;
    invalid += mk_real_schur(&one,1,NULL,w) >= 0;
    one = nan("");
    invalid += mk_real_eig(&one,1,NULL,w) >= 0;
    CHECK(invalid == 0, "real solver empty, scalar, dimensions and nonfinite inputs: wrong statuses %d = 0",invalid);
}

static void test_real_eig(void)
{
    struct re_quality quality = {0,0,0,0};
    unsigned long long old_state = t_state;
    t_state = 825045317ULL;
    re_schur_case(13,0,&quality);
    re_schur_case(300,0,&quality);
    re_schur_case(7,1,&quality);
    re_schur_case(31,1,&quality);
    re_schur_case(300,1,&quality);
    t_state = old_state;
    CHECK(quality.roots < 10, "companions x^n-1, n=7,31,300: one-to-one max root error/(n eps) %.8g < 10",quality.roots);
    CHECK(quality.similarity < 10, "real Schur, dense and companion through n=300: Frobenius residual/(n eps norm A) %.8g < 10",quality.similarity);
    CHECK(quality.orthogonality < 10, "real Schur Q, dense and companion through n=300: Frobenius orthogonality error/(n eps) %.8g < 10",quality.orthogonality);
    CHECK(quality.structure == 0, "real Schur, canonical diagonal blocks and Hessenberg zeros: violations %d = 0",quality.structure);
    re_vector_cases();
    re_range_cases();
}

/* Residuals are normalized in n eps units. Known spectra come from the
   two-column Gram characteristic polynomial or dyadic unitary matrices. */
static double hsv_max_(double old, double new_value)
{
    return isfinite(new_value) ? fmax(old, new_value) : HUGE_VAL;
}

static double hsv_random_(uint32_t *state)
{
    uint32_t x = *state;
    x ^= x << 13; x ^= x >> 17; x ^= x << 5;
    *state = x;
    return (double)x * 0x1p-31 - 1.0;
}

static double complex hsv_phase_(int k)
{
    const double complex unit[4] = {1.0, (double complex)I, -1.0, -(double complex)I};
    return unit[k & 3];
}

static double hsv_walsh_(int i, int j)
{
    int bits = i & j, sign = 1;
    for (; bits; bits &= bits - 1) sign = -sign;
    return (double)sign;
}

/* U diag(s) V^H for phase-weighted Walsh matrices of power-of-two order. */
static void hsv_fixture_(double complex *a, int m, int n, const double *s)
{
    int count = m < n ? m : n;
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            double complex sum = 0.0;
            for (int k = 0; k < count; ++k)
                sum += s[k]*hsv_walsh_(i,k)*hsv_walsh_(j,k)*hsv_phase_(k);
            a[i*n+j] = sum*hsv_phase_(i-j)/(sqrt((double)m)*sqrt((double)n));
        }
    }
}

static void hsv_herm_quality_(const double complex *a, const double complex *v, const double *lambda,
                              int n, double *residual, double *orth)
{
    double nr = 0.0, na = 0.0, no = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double complex av = 0.0, vv = 0.0;
            for (int k = 0; k < n; ++k) {
                av += a[i*n+k]*v[k*n+j];
                vv += conj(v[k*n+i])*v[k*n+j];
            }
            nr = hypot(nr, cabs(av - lambda[j]*v[i*n+j]));
            na = hypot(na, cabs(a[i*n+j]));
            no = hypot(no, cabs(vv - (double)(i==j)));
        }
    }
    *residual = hsv_max_(0.0, nr/na/(n*DBL_EPSILON));
    *orth = hsv_max_(0.0, no/(n*DBL_EPSILON));
}

static void hsv_herm_rows_(void)
{
    enum { n=14 };
    double complex a[n*n], work[n*n], v[n*n];
    double lambda[n], plain[n];
    uint32_t state = 0x41aa02e5u;
    for (int i = 0; i < n; ++i) {
        a[i*n+i] = hsv_random_(&state);
        for (int j = i+1; j < n; ++j) {
            double real = hsv_random_(&state);
            double imag = hsv_random_(&state);
            a[i*n+j] = real + (double complex)I*imag;
            a[j*n+i] = conj(a[i*n+j]);
        }
    }
    memcpy(work, a, sizeof a);
    for (int i = 1; i < n; ++i)
        for (int j = 0; j < i; ++j) work[i*n+j] = (double)NAN;
    int status = mk_herm_eig(work,n,v,lambda);
    double residual = HUGE_VAL, orth = HUGE_VAL;
    if (status >= 0) hsv_herm_quality_(a,v,lambda,n,&residual,&orth);
    CHECK(residual < 10.0, "Hermitian dense ||A V-V L||_F/(||A||_F n eps) %.9g < 10", residual);
    CHECK(orth < 10.0, "Hermitian dense ||V^H V-I||_F/(n eps) %.9g < 10", orth);

    enum { nt=8 };
    double complex tri[nt*nt] = {0}, copy[nt*nt], tv[nt*nt];
    double tw[nt];
    for (int i = 0; i < nt; ++i) {
        tri[i*nt+i] = 3.0;
        if (i+1 < nt) {
            tri[i*nt+i+1] = hsv_phase_(i+1);
            tri[(i+1)*nt+i] = conj(tri[i*nt+i+1]);
        }
    }
    memcpy(copy,tri,sizeof tri);
    status = mk_herm_eig(copy,nt,tv,tw);
    double phase_error = HUGE_VAL;
    if (status >= 0) hsv_herm_quality_(tri,tv,tw,nt,&phase_error,&orth);
    CHECK(phase_error < 10.0, "Hermitian phased tridiagonal residual/(||A||_F n eps) %.9g < 10", phase_error);

    memcpy(copy,tri,sizeof tri);
    status = mk_herm_eig(copy,nt,NULL,plain);
    double values_error = status >= 0 ? 0.0 : HUGE_VAL;
    if (status >= 0)
        for (int i = 0; i < nt; ++i) {
            double exact = 3.0 - 2.0*cos(T_PI*(i+1)/(nt+1));
            values_error = hsv_max_(values_error, fabs(plain[i]-exact)/(5.0*nt*DBL_EPSILON));
        }
    CHECK(values_error < 10.0, "Hermitian values-only versus tridiagonal cosine spectrum/(5 n eps) %.9g < 10", values_error);

    double scale_error = 0.0;
    const int scales[] = {-900, 900};
    for (int k = 0; k < 2; ++k) {
        int e = scales[k];
        double d = scalbn(1.0,e);
        double complex scaled[4] = {2.0*d, (double complex)I*d, (double)NAN, 2.0*d};
        int r = mk_herm_eig(scaled,2,NULL,plain);
        if (r < 0) scale_error = HUGE_VAL;
        else for (int j = 0; j < 2; ++j)
            scale_error = hsv_max_(scale_error, fabs(scalbn(plain[j],-e)-(1.0+2.0*j))/(2.0*DBL_EPSILON));
    }
    CHECK(scale_error < 10.0, "Hermitian at scales 2^-900 and 2^900, rescaled eigenvalue error/(n eps) %.9g < 10", scale_error);
}

static int hsv_gram_spectra_(const double complex *s, int m, int n, double *values, double *lambda)
{
    double complex gram[32*32];
    for (int i = 0; i < n; ++i)
        for (int j = i; j < n; ++j) {
            double complex dot = 0.0;
            for (int h = 0; h < m; ++h) dot += conj(s[h*n+i])*s[h*n+j];
            gram[i*n+j] = dot;
        }
    return mk_zsvd_values(s,m,n,values) >= 0 && mk_herm_eig(gram,n,NULL,lambda) >= 0;
}

/* Compare all eigenvalues of S^H S with squared singular values and, when
   S is wide, its n-m additional exact zero eigenvalues. */
static double hsv_gram_case_(const double complex *s, int m, int n)
{
    double values[32], lambda[32];
    int k = m < n ? m : n;
    if (!hsv_gram_spectra_(s,m,n,values,lambda)) return HUGE_VAL;
    double err = 0.0, norm = lambda[n-1];
    if (!(norm > 0.0)) return HUGE_VAL;
    for (int i = 0; i < n; ++i) {
        double squared = i < k ? values[i]*values[i] : 0.0;
        err = hsv_max_(err, fabs(squared-lambda[n-1-i])/norm/(n*DBL_EPSILON));
    }
    return err;
}

static void hsv_svd_rows_(void)
{
    double complex a[32*32];
    double s[32];
    const int shapes[][2] = {{9,7},{5,12},{32,24},{13,13}};
    uint32_t state = 0x17f19463u;
    double gram_error = 0.0;
    for (int c = 0; c < 4; ++c) {
        int m = shapes[c][0], n = shapes[c][1];
        for (int i = 0; i < m*n; ++i) {
            double real = hsv_random_(&state), imag = hsv_random_(&state);
            a[i] = real + (double complex)I*imag;
        }
        gram_error = hsv_max_(gram_error,hsv_gram_case_(a,m,n));
    }
    const double rank_def[8] = {4.0,4.0,2.0,1.0,0.0,0.0,0.0,0.0};
    hsv_fixture_(a,8,8,rank_def);
    gram_error = hsv_max_(gram_error,hsv_gram_case_(a,8,8));
    CHECK(gram_error < 10.0, "S^H S ordered spectrum vs squared Jacobi values, max |delta|/(||S||_2^2 n eps) %.9g < 10", gram_error);

    int rank_status = mk_zsvd_values(a,8,8,s);
    double rank_error = rank_status >= 0 ? 0.0 : HUGE_VAL;
    if (rank_status >= 0)
        for (int i = 0; i < 8; ++i)
            rank_error = hsv_max_(rank_error, fabs(s[i]-rank_def[i])/(4.0*8.0*DBL_EPSILON));
    CHECK(rank_error < 10.0, "Jacobi rank four, repeated leading value and four zeros, error/(||S||_2 n eps) %.9g < 10", rank_error);

    const double direct[4] = {4.0,3.0,2.0,1.0};
    double lambda[8], sigma_error = 0.0;
    for (int shape = 0; shape < 2; ++shape) {
        int m = shape ? 4 : 8, n = shape ? 8 : 4;
        hsv_fixture_(a,m,n,direct);
        if (!hsv_gram_spectra_(a,m,n,s,lambda)) sigma_error = HUGE_VAL;
        else for (int i = 0; i < 4; ++i) {
            sigma_error = hsv_max_(sigma_error, fabs(s[i]/direct[i]-1.0)/(n*DBL_EPSILON));
            sigma_error = hsv_max_(sigma_error, fabs(s[i]/sqrt(lambda[n-1-i])-1.0)/(n*DBL_EPSILON));
        }
    }
    CHECK(sigma_error < 10.0, "Jacobi tall and wide, relative error vs analytic sigma and sqrt(Gram eigenvalues)/(n eps) %.9g < 10", sigma_error);

    double h = 0x1p-20;
    double complex close[4] = {1.0, (double complex)I*h, 0.0, 1.0};
    int status = mk_zsvd_values(close,2,2,s);
    double near_error = HUGE_VAL;
    if (status >= 0) {
        double high = 0.5*(hypot(2.0,h)+h);
        near_error = hsv_max_(fabs(s[0]-high),fabs(s[1]-1.0/high))/(2.0*DBL_EPSILON);
    }
    CHECK(near_error < 10.0, "Jacobi nearly repeated pair, absolute error/(n eps) %.9g < 10", near_error);

    double complex graded[4] = {0x1p800, (double complex)I*0x1p-800, 0.0, 0x1p-800};
    status = mk_zsvd_values(graded,2,2,s);
    double grade_error = status >= 0 ? hsv_max_(fabs(s[0]/0x1p800-1.0),fabs(s[1]/0x1p-800-1.0))/(2.0*DBL_EPSILON) : HUGE_VAL;
    CHECK(grade_error < 10.0, "Jacobi 2^1600 column ratio, relative singular value error/(n eps) %.9g < 10", grade_error);
}

static void test_herm_svd(void)
{
    hsv_herm_rows_();
    hsv_svd_rows_();
    double complex x[4] = {1.0,0.0,0.0,2.0};
    double values[2] = {0.0,0.0};
    int bad = 0;
    bad += mk_herm_eig(NULL,0,NULL,NULL) != 0;
    bad += mk_herm_eig(NULL,1,NULL,values) != -1;
    bad += mk_herm_eig(x,-1,NULL,values) != -1;
    bad += mk_herm_eig(NULL,46341,NULL,NULL) != -1;
    x[0] = (double complex)I;
    bad += mk_herm_eig(x,2,NULL,values) != -1;
    x[0] = 1.0; x[1] = HUGE_VAL;
    bad += mk_herm_eig(x,2,NULL,values) != -1;
    bad += mk_zsvd_values(NULL,3,0,NULL) != 0;
    bad += mk_zsvd_values(x,-1,2,values) != -1;
    bad += mk_zsvd_values(x,1,2,values) != -1;
    bad += mk_zsvd_values(NULL,1,1,values) != -1;
    for (int i = 0; i < 4; ++i) x[i] = 0.0;
    bad += mk_herm_eig(x,2,NULL,values) != 0 || values[0] != 0.0 || values[1] != 0.0;
    bad += mk_zsvd_values(x,2,2,values) != 0 || values[0] != 0.0 || values[1] != 0.0;
    double tiny = DBL_TRUE_MIN;
    x[0] = 3.0*tiny; x[1] = 4.0*tiny;
    bad += mk_zsvd_values(x,1,2,values) < 0 || values[0] != 5.0*tiny;
    CHECK(bad == 0, "Hermitian and Jacobi dimensions, finite data, real diagonal, null spectra and subnormal 3-4-5, mismatches %d == 0", bad);

    for (int i = 0; i < 4; ++i) x[i] = DBL_MAX;
    int refused = mk_zsvd_values(x,2,2,values) == -1;
    refused += mk_herm_eig(x,2,NULL,values) == -1;
    CHECK(refused == 2, "Hermitian and Jacobi unrepresentable spectra, refusals %d == 2", refused);
}

int main(void)
{
    unsigned long long seed = t_state;
    test_real_eig();
    t_state = seed;
    test_herm_svd();
    return wrong;
}
