/* Independent dense congruence, Neumann chain and grid formulas, mass inner products
   and true residuals evaluated from the original forms. */
#include "../include/mk_amg.h"
#include "../include/mk_symeig.h"
#include <stdlib.h>

/* Force failures only in the solver's workspace, after its dependencies were included. */
static int fail_workspace;
static void *test_workspace(size_t count, size_t bytes)
{
    return fail_workspace ? NULL : calloc(count,bytes);
}
#define calloc test_workspace
#include "../include/mk_speig.h"
#undef calloc
#include "t.h"
#ifdef _OPENMP
#include <omp.h>
#endif

enum { N = 81, K = 50 };
typedef struct { int n; double a[N * N], m[N * N]; } pencil;

static int sparse(const double *a, int n, mk_csr *out)
{
    int row[N * N], col[N * N], nz = 0;
    double val[N * N];
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++)
        if (a[i*n+j] != 0) {
            row[nz] = i; col[nz] = j; val[nz++] = a[i*n+j];
        }
    return mk_csr_from_triplets(out, n, nz, row, col, val);
}

static int cmp_double(const void *pa, const void *pb)
{
    double a = *(const double *)pa, b = *(const double *)pb;
    return (a > b) - (a < b);
}

/* If M = C C^T, the ordinary symmetric problem is C^-1 A C^-T. */
static int dense_values(const pencil *p, double *w)
{
    const int n = p->n;
    double c[N*N], h[N*N];
    memcpy(c, p->m, (size_t)n * n * sizeof *c);
    if (mk_chol(c, n)) return -1;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        double s = p->a[i*n+j];
        for (int t = 0; t < i; t++) s -= c[i*n+t] * h[t*n+j];
        h[i*n+j] = s / c[i*n+i];
    }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        double s = h[i*n+j];
        for (int t = 0; t < j; t++) s -= h[i*n+t] * c[j*n+t];
        h[i*n+j] = s / c[j*n+j];
    }
    return mk_sym_eig(h, n, NULL, w) < 0 ? -1 : 0;
}

static void random_spd(double *a, int n)
{
    for (int i = 0; i < n; i++) {
        a[i*n+i] = 1.2 + 0.9*t_rand();
        for (int j = 0; j < i; j++) {
            const double pick = t_rand();
            if (j == i-1 || pick < -0.82) {
                const double x = 0.35*t_rand();
                a[i*n+j] = a[j*n+i] = x;
                a[i*n+i] += fabs(x); a[j*n+j] += fabs(x);
            }
        }
    }
}

typedef struct { double lambda, backward, absolute, gram; int finite, sorted; } errors;
static errors check_vectors(const pencil *p, int k, const double *ref, const double *w, const double *v)
{
    const int n = p->n;
    long double norm_a = 0, norm_m = 0, mv[K*N];
    errors e = {.finite=1, .sorted=1};
    for (int i = 0; i < n; i++) {
        long double a = 0, m = 0;
        for (int j = 0; j < n; j++) {
            a += fabsl(p->a[i*n+j]); m += fabsl(p->m[i*n+j]);
        }
        norm_a = fmaxl(norm_a, a); norm_m = fmaxl(norm_m, m);
    }
    for (int l = 0; l < k; l++) {
        if (!isfinite(w[l])) e.finite = 0;
        if (l && !(w[l-1] <= w[l])) e.sorted = 0;
        e.lambda = fmax(e.lambda, fabs(w[l]-ref[l]));
        const double *x = v+l*n;
        long double r2 = 0, x2 = 0;
        for (int i = 0; i < n; i++) {
            long double ax = 0, mx = 0;
            for (int j = 0; j < n; j++) {
                ax += (long double)p->a[i*n+j]*x[j]; mx += (long double)p->m[i*n+j]*x[j];
            }
            if (!isfinite(x[i])) e.finite = 0;
            mv[l*n+i] = mx;
            const long double r = ax-w[l]*mx;
            r2 += r*r; x2 += (long double)x[i]*x[i];
        }
        const long double denom = (norm_a + fabs(w[l])*norm_m)*sqrtl(x2);
        const long double absolute = sqrtl(r2);
        const long double relative = denom > 0 ? absolute/denom : (absolute == 0 ? 0 : INFINITY);
        e.absolute = fmax(e.absolute, (double)absolute);
        e.backward = fmax(e.backward, (double)relative);
        for (int j = 0; j <= l; j++) {
            long double gram = 0;
            for (int i = 0; i < n; i++) gram += (long double)v[j*n+i]*mv[l*n+i];
            e.gram = fmax(e.gram, (double)fabsl(gram - (j==l)));
        }
    }
    return e;
}

typedef struct { mk_amg *grid; int calls; } preconditioner;
static int vcycle(void *ctx, const double *r, double *z)
{
    preconditioner *pc = ctx;
    pc->calls++;
    return mk_amg_pc(pc->grid, r, z);
}

static void solve(const char *name, const pencil *p, int k, int block, const double *ref,
                  int use_pc, double tol, int constant, uint64_t seed)
{
    const int n = p->n, limit = 900;
    mk_csr a = {0}, m = {0}, shifted = {0};
    mk_amg grid = {0};
    preconditioner pc = {&grid, 0};
    double h[N*N], w[K], v[K*N], reported = -1;
    int it = -1;
    int ready = !sparse(p->a, n, &a) && !sparse(p->m, n, &m);
    if (use_pc && ready) {
        for (int i = 0; i < n*n; i++) h[i] = p->a[i] + 0.1*p->m[i];
        ready = !sparse(h, n, &shifted) && !mk_amg_build(&grid, &shifted, NULL, 0, NULL, 1, NULL, NULL);
    }
    for (int j = 0; j < k; j++) w[j] = NAN;
    for (int j = 0; j < k*n; j++) v[j] = NAN;
    int status = ready ? mk_speig(&a,&m,k,block,seed,use_pc ? vcycle : NULL,&pc,tol,limit,w,v,&it,&reported) : -2;
    CHECK(status==0 && it>=0 && it<=limit && (!use_pc || pc.calls>0),
          "%s: n %d, k %d, block %d, status %d, %d updates, %d V-cycles",name,n,k,block,status,it,pc.calls);
    if (status == 0) {
        errors e = check_vectors(p,k,ref,w,v);
        double scale = fmax(1.,fmax(fabs(ref[0]),fabs(ref[k-1])));
        CHECK(e.finite && e.sorted && e.lambda <= 2e-8*scale,
              "%s: ascending values, max absolute error %.12g",name,e.lambda);
        CHECK(e.finite && e.backward<=tol*(1.+1e-6)+1e-15 && isfinite(reported) && fabs(reported-e.backward)<3e-13,
              "%s: residual norm %.12g, relative %.12g, solver reports %.12g",name,e.absolute,e.backward,reported);
        CHECK(e.finite && e.gram<2e-11,"%s: max |X^T M X - I| %.12g",name,e.gram);
        if (constant) {
            double span = 0;
            for (int i = 1; i < n; i++) span = fmax(span, fabs(v[i]-v[0]));
            CHECK(fabs(w[0])<1e-12 && span<2e-7,
                  "%s: constant Neumann mode, lambda %.12g, max component difference %.12g", name,w[0],span);
        }
    }
    mk_amg_free(&grid);
    mk_csr_free(&shifted); mk_csr_free(&m); mk_csr_free(&a);
}

static void chain(void)
{
    pencil p = {.n=39};
    const int n = p.n;
    double w[N];
    for (int i = 0; i < n-1; i++) {
        const int j = i+1;
        p.a[i*n+i] += 1; p.a[j*n+j] += 1; p.a[i*n+j] = p.a[j*n+i] = -1;
        p.m[i*n+i] += 1./3.; p.m[j*n+j] += 1./3.; p.m[i*n+j] = p.m[j*n+i] = 1./6.;
    }
    for (int j = 0; j < n; j++) {
        const double theta = T_PI*j/(n-1);
        w[j] = 12.*pow(sin(0.5*theta),2)/(2.+cos(theta));
    }
    solve("Neumann P1 chain, consistent mass",&p,8,6,w,1,2e-10,1,1731);
    for (int j = 0; j < n*n; j++) p.a[j] = -p.a[j];
    for (int j = 0; j < n; j++) w[j] = -w[j];
    qsort(w,(size_t)n,sizeof *w,cmp_double);
    solve("negative Neumann stiffness",&p,6,7,w,0,2e-10,0,1732);
}

static void grid(void)
{
    const int side = 9, n = side*side;
    pencil p = {.n=n};
    double w[N];
    for (int y = 0; y < side; y++) for (int x = 0; x < side; x++) {
        const int i = y*side+x;
        p.m[i*n+i] = 1;
        int neighbors[] = {x ? i-1 : -1, x+1<side ? i+1 : -1, y ? i-side : -1, y+1<side ? i+side : -1};
        for (size_t j = 0; j < 4; j++) if (neighbors[j]>=0) {
            p.a[i*n+i] += 1; p.a[i*n+neighbors[j]] = -1;
        }
        const double sx = sin(T_PI*x/(2*side)), sy = sin(T_PI*y/(2*side));
        w[i] = 4*(sx*sx + sy*sy);
    }
    qsort(w,(size_t)n,sizeof *w,cmp_double);
    solve("Neumann square including multiplicities",&p,50,12,w,1,5e-10,1,901);
}

static void dense_pencils(void)
{
    double w[N];
    for (int s = 0; s < 2; s++) {
        pencil p = {.n=33};
        t_state = (s ? 3928413ULL : 374573ULL);
        random_spd(p.a,p.n); random_spd(p.m,p.n);
        int ref = dense_values(&p,w);
        CHECK(!ref,"random sparse SPD pencil %d: dense mass Cholesky and symmetric reference",s+1);
        if (!ref) solve(s ? "random SPD pencil two" : "random SPD pencil one",
                        &p,7,5,w,0,2e-10,0,2771+(uint64_t)s);
        if (!ref && s==0) solve("full-space nondiagonal mass",&p,12,p.n,w,0,1e-12,0,2722);
    }
    pencil p = {.n=7};
    for (int i=0; i<p.n; i++) {
        p.m[i*p.n+i]=i+1.;
        w[i]=i<4 ? 3. : i+1.;
        p.a[i*p.n+i]=w[i]*p.m[i*p.n+i];
    }
    solve("full trial space, repeated eigenvalue",&p,p.n,p.n,w,0,1e-12,0,9);
}

static void disconnected(void)
{
    enum { components=4, len=5, n=components*len };
    pencil p = {.n=n};
    double w[n];
    for (int c=0; c<components; c++) for (int j=0; j<len; j++) {
        const int i=c*len+j;
        p.m[i*n+i]=1.;
        if (j+1<len) {
            p.a[i*n+i]++; p.a[(i+1)*n+i+1]++;
            p.a[i*n+i+1]=p.a[(i+1)*n+i]=-1.;
        }
        const double s=sin(T_PI*j/(2*len));
        w[i]=4*s*s;
    }
    qsort(w,n,sizeof *w,cmp_double);
    solve("four connected components, nullity exceeds block",&p,7,2,w,1,5e-11,0,2950);
}

static uint64_t hash_bytes(uint64_t h, const void *mem, size_t bytes)
{
    const unsigned char *b=mem;
    for (size_t j=0; j<bytes; j++) h=(h^b[j])*UINT64_C(1099511628211);
    return h;
}

static void seed_bits(void)
{
    enum { n=4113, k=3, b=3 };
    int row[n+1], col[n];
    double a[n], m[n], w[k], v[n*k], original_w[k], original_v[n*k];
    mk_csr A={n,row,col,a}, M={n,row,col,m};
    for (int i=0; i<n; i++) {
        row[i]=col[i]=i; m[i]=1.+(i%5)/8.; a[i]=2.*m[i];
    }
    row[n]=n;
    uint64_t h=UINT64_C(14695981039346656037);
    int good=1, different=0, counts[]={1,2,4,1};
#ifdef _OPENMP
    int old_threads=omp_get_max_threads();
    omp_set_dynamic(0);
#endif
    for (int j=0; j<4; j++) {
#ifdef _OPENMP
        omp_set_num_threads(counts[j]);
#else
        (void)counts;
#endif
        const int status=mk_speig(&A,&M,k,b,j==3 ? UINT64_C(8878) : UINT64_C(8877),
                                 NULL,NULL,1e-12,5,w,v,NULL,NULL);
        if (status || fabs(w[0]-2.)>1e-12 || fabs(w[2]-2.)>1e-12) {good=0; break;}
        if (j==0) {
            memcpy(original_w,w,sizeof w); memcpy(original_v,v,sizeof v);
            h=hash_bytes(hash_bytes(h,w,sizeof w),v,sizeof v);
        } else if (j==3) different=memcmp(v,original_v,sizeof v)!=0;
        else if (memcmp(w,original_w,sizeof w) || memcmp(v,original_v,sizeof v)) good=0;
    }
#ifdef _OPENMP
    omp_set_num_threads(old_threads);
#endif
    CHECK(good && different,"n %d repeated nonzero spectrum: seeded basis repeats bit-for-bit, changes with seed",n);
    printf("BITS  speig seeded %016llx\n",(unsigned long long)h);
}

static int fixture(const mk_csr *a, const mk_csr *m, int k, int b, double t, int lim, double *w, double *v)
{
    return mk_speig(a,m,k,b,761,NULL,NULL,t,lim,w,v,NULL,NULL);
}

typedef struct { int n, kind, calls; } bad_pc;
static int faulty_pc(void *arg, const double *r, double *z)
{
    bad_pc *pc=arg;
    pc->calls++;
    (void)r;
    for (int i=0; i<pc->n; i++) z[i]=pc->kind==1 ? NAN : 0.;
    return pc->kind==0 ? -1 : 0;
}

static void refusals(void)
{
    int off[]={0,1,2,3}, ids[]={0,1,2};
    double stiffness[]={1.,4.,9.}, mass[]={1.,1.,1.}, w[5], v[20];
    mk_csr a={3,off,ids,stiffness}, m={3,off,ids,mass};
    const double tol=1e-12;
    int it=-1; double res=-1.;
    CHECK(fixture(&a,&m,1,3,tol,0,w,v)==0 && w[0]==1.,
          "full trial space needs zero updates; diagnostics optional");
    fail_workspace=1;
    int no_full=fixture(&a,&m,1,3,tol,4,w,v);
    int no_block=fixture(&a,&m,1,2,tol,4,w,v);
    fail_workspace=0;
    CHECK(no_full==-1 && no_block==-1,"full and iterative workspace allocation failures reported");
    CHECK(fixture(NULL,&m,1,2,tol,5,w,v)==-1 && fixture(&a,NULL,1,2,tol,5,w,v)==-1 &&
          fixture(&a,&m,1,2,tol,5,NULL,v)==-1 && fixture(&a,&m,1,2,tol,5,w,NULL)==-1,
          "missing matrix or output array refused");
    CHECK(fixture(&a,&m,0,1,tol,2,w,v)==-1 && fixture(&a,&m,4,1,tol,2,w,v)==-1 &&
          fixture(&a,&m,1,0,tol,2,w,v)==-1 && fixture(&a,&m,1,4,tol,2,w,v)==-1,
          "zero or oversized requested count and working block refused");
    CHECK(fixture(&a,&m,1,2,0.,3,w,v)==-1 && fixture(&a,&m,1,3,-tol,3,w,v)==-1 &&
          fixture(&a,&m,1,2,NAN,3,w,v)==-1 && fixture(&a,&m,1,2,INFINITY,3,w,v)==-1 &&
          fixture(&a,&m,1,2,tol,-1,w,v)==-1,"invalid tolerance and iteration limit refused");
    CHECK(fixture(&a,&m,2,2,tol,4,v,v)==-1 && fixture(&a,&m,2,2,tol,4,v+5,v)==-1 &&
          fixture(&a,&m,2,2,tol,4,v,v+1)==-1,"overlapping eigenvalue and vector storage refused in both orders");
    mk_csr bad=m;
    bad.n=2;
    CHECK(fixture(&a,&bad,1,1,tol,3,w,v)==-1,"mismatched pencil dimensions refused");
    bad=m; bad.rowptr=NULL;
    CHECK(fixture(&bad,&m,1,1,tol,3,w,v)==-1,"missing row offsets refused");
    int start[]={1,1,2,3}, reverse[]={0,2,1,3};
    bad.rowptr=start;
    int first=fixture(&bad,&m,1,1,tol,3,w,v);
    bad.rowptr=reverse;
    CHECK(first==-1 && fixture(&bad,&m,1,1,tol,3,w,v)==-1,"nonzero initial row offset and decreasing offsets refused");
    bad=m; bad.col=NULL;
    first=fixture(&a,&bad,1,1,tol,3,w,v);
    bad=m; bad.val=NULL;
    CHECK(first==-1 && fixture(&a,&bad,1,1,tol,3,w,v)==-1,"missing columns or entries in nonempty matrix refused");
    int low[]={-1,1,2}, high[]={0,1,3}, reversed_cols[]={1,0,2}, off2[]={0,2,2,3};
    bad=m; bad.col=low; first=fixture(&bad,&m,1,1,tol,3,w,v);
    bad.col=high; int second=fixture(&bad,&m,1,1,tol,3,w,v);
    bad.rowptr=off2; bad.col=reversed_cols;
    CHECK(first==-1 && second==-1 && fixture(&bad,&m,1,1,tol,3,w,v)==-1,
          "negative, out-of-range and unordered column refused");
    int twice[]={0,2,3,4}, repeated[]={0,0,1,2}; double ones[]={1.,1.,1.,1.};
    bad=(mk_csr){3,twice,repeated,ones};
    CHECK(fixture(&a,&bad,1,3,tol,1,w,v)==-1,"repeated positive diagonal entry in a mass row refused");
    int ro[]={0,2,4,5}, cc[]={0,1,0,1,2}; double av[]={1.,.25,.3,1.,1.};
    bad=(mk_csr){3,ro,cc,av};
    first=fixture(&bad,&m,1,1,tol,0,w,v);
    av[2]=0.;
    second=fixture(&a,&bad,1,1,tol,0,w,v);
    bad=(mk_csr){3,twice,(int[]){0,1,1,2},ones};
    CHECK(first==-1 && second==-1 && fixture(&bad,&m,1,1,tol,0,w,v)==-1,
          "unequal transfer, stored zero opposite nonzero, and missing transpose refused");
    double vals[]={1.,NAN,1.};
    bad=m; bad.val=vals;
    first=fixture(&bad,&m,1,1,tol,3,w,v); vals[1]=INFINITY;
    CHECK(first==-1 && fixture(&a,&bad,1,1,tol,3,w,v)==-1,"nonfinite stiffness and mass entries refused");
    double large[]={DBL_MAX,DBL_MAX,DBL_MAX,DBL_MAX,1.};
    bad=(mk_csr){3,ro,cc,large};
    CHECK(fixture(&bad,&m,1,1,tol,3,w,v)==-1,"unrepresentable matrix row norm refused");
    vals[1]=0.; bad=m; bad.val=vals;
    first=fixture(&a,&bad,1,1,tol,0,w,v); vals[1]=-1.;
    second=fixture(&a,&bad,1,1,tol,0,w,v);
    bad=(mk_csr){3,(int[]){0,1,1,2},(int[]){0,2},(double[]){1.,1.}};
    CHECK(first==-1 && second==-1 && fixture(&a,&bad,1,1,tol,0,w,v)==-1,"zero, negative and absent mass diagonal refused");
    av[1]=av[2]=2.;
    bad=(mk_csr){3,ro,cc,av};
    first=fixture(&a,&bad,2,3,tol,0,w,v);
    av[1]=av[2]=1.;
    CHECK(first==-1 && fixture(&a,&bad,2,3,tol,0,w,v)==-1,
          "positive diagonal with indefinite or singular full mass refused");
    mk_csr big={46341,NULL,NULL,NULL};
    CHECK(fixture(&big,&big,1,46341,tol,1,w,v)==-1,"projected dimension beyond dense solver indexing refused");
    int empty[]={0,0,0,0};
    bad=(mk_csr){3,empty,NULL,NULL};
    int ret=mk_speig(&bad,&m,2,2,4,NULL,NULL,tol,0,w,v,&it,&res);
    CHECK(ret==0 && it==0 && w[0]==0 && w[1]==0 && res==0,"empty stiffness, zero modes, zero backward error");
    ret=mk_speig(&a,&m,1,1,76,NULL,NULL,tol,0,w,v,&it,&res);
    CHECK(ret==1 && it==0 && res>tol,"unconverged initial vector reports limit, residual %.12g",res);
    ret=mk_speig(&a,&m,1,1,76,NULL,NULL,tol,1,w,v,&it,&res);
    CHECK(ret==1 && it==1 && res>tol,"one allowed update consumed, unresolved residual %.12g",res);
    bad_pc pc={3,0,0};
    for (int kind=0; kind<3; kind++) {
        pc.kind=kind; pc.calls=0;
        ret=mk_speig(&a,&m,1,1,76,faulty_pc,&pc,tol,5,w,v,&it,&res);
        CHECK(ret==(kind==2 ? 1 : -1) && pc.calls>0,"%s: callback called, status %d",
              kind==0 ? "failed preconditioner" : (kind==1 ? "nonfinite preconditioner" : "stalled trial space"),ret);
    }
}

static void previous_modes(void)
{
    enum { n=19, k=6 };
    pencil p={.n=n};
    mk_csr a={0},m={0};
    double w[k], v[k*n], w0[k], v0[k*n], ref[N], r=-1., r0=-1.;
    int it=-1, it0=-1;
    for (int i=0; i<n; i++) {
        if (i+1<n) {
            p.a[i*n+i]++; p.a[(i+1)*n+i+1]++;
            p.a[i*n+i+1]=p.a[(i+1)*n+i]=-1.;
        }
        p.m[i*n+i]=1.;
        v[i]=7.;
    }
    int ready=!sparse(p.a,n,&a) && !sparse(p.m,n,&m);
    int rc=ready ? mk_speig_start(&a,&m,1,1,33,1,NULL,NULL,1e-12,0,w,v,&it,&r) : -2;
    double flat=0.;
    for (int i=0; i<n; i++) flat=fmax(flat,fabs(fabs(v[i])-1./sqrt((double)n)));
    CHECK(rc==0 && it==0 && w[0]==0. && r==0. && flat<1e-14,
          "supplied constant mode normalized at zero updates, lambda %.12g, max component error %.12g",
          rc==0 ? w[0] : -1.,flat);
    mk_csr_free(&a); mk_csr_free(&m);
    for (int i=0; i<n; i++) {
        p.a[i*n+i]=2.;
        p.m[i*n+i]=1.5;
        if (i+1<n) p.m[i*n+i+1]=p.m[(i+1)*n+i]=.125;
    }
    ready=!sparse(p.a,n,&a) && !sparse(p.m,n,&m) && !dense_values(&p,ref);
    for (int j=0; j<k; j++) for (int i=0; i<n; i++)
        v[j*n+i]=(1.+j)*sin(T_PI*(j+1)*(i+1)/(n+1));
    rc=ready ? mk_speig_start(&a,&m,k,2,74,k,NULL,NULL,2e-11,0,w,v,&it,&r) : -2;
    errors e={0};
    if (rc==0) e=check_vectors(&p,k,ref,w,v);
    CHECK(rc==0 && it==0 && e.finite && e.sorted && e.lambda<1e-12 && e.gram<1e-12,
          "six supplied modes across three working blocks: %d updates, max eigenvalue error %.12g",it,e.lambda);
    for (int j=0; j<2; j++) for (int i=0; i<n; i++)
        v[j*n+i]=sin(T_PI*(j+1)*(i+1)/(n+1))+.014*cos(.23*(i+2)*(j+3));
    for (int i=2*n; i<k*n; i++) v[i]=NAN; /* remaining starts must come from the seed */
    rc=ready ? mk_speig_start(&a,&m,k,8,51,2,NULL,NULL,1e-10,200,w,v,&it,&r) : -2;
    if (rc==0) e=check_vectors(&p,k,ref,w,v);
    CHECK(rc==0 && it>0 && e.finite && e.sorted && e.lambda<1e-11 && e.gram<2e-12 &&
          e.backward<=1.00001e-10 && fabs(r-e.backward)<3e-13,
          "two prior directions and seeded guards: %d updates, max dense error %.12g, backward %.12g",it,e.lambda,e.backward);
    if (ready) {
        memset(v0,0xff,sizeof v0);
        int orig=mk_speig(&a,&m,k,4,142,NULL,NULL,1e-10,250,w,v,&it,&r);
        int start=mk_speig_start(&a,&m,k,4,142,0,NULL,NULL,1e-10,250,w0,v0,&it0,&r0);
        CHECK(orig==0 && start==0 && it==it0 && r==r0 && !memcmp(w,w0,sizeof w) && !memcmp(v,v0,sizeof v),
              "zero supplied directions: original and start calls return identical arrays and diagnostics");
        int negative=mk_speig_start(&a,&m,2,2,12,-1,NULL,NULL,1e-9,10,w,v,NULL,NULL);
        int many=mk_speig_start(&a,&m,2,2,12,3,NULL,NULL,1e-9,10,w,v,NULL,NULL);
        CHECK(negative==-1 && many==-1,"negative and excessive supplied direction counts refused");
        for (int i=0; i<n; i++) v[i]=1.;
        v[2]=NAN;
        int nan=mk_speig_start(&a,&m,2,3,12,1,NULL,NULL,1e-9,10,w,v,NULL,NULL);
        for (int i=0; i<n; i++) v[n+i]=v[i]=1.;
        int dependent=mk_speig_start(&a,&m,2,3,12,2,NULL,NULL,1e-9,10,w,v,NULL,NULL);
        for (int i=0; i<n; i++) v[i]=0.;
        int zero=mk_speig_start(&a,&m,2,3,12,1,NULL,NULL,1e-9,10,w,v,NULL,NULL);
        CHECK(nan==-1 && dependent==-1 && zero==-1,"nonfinite, dependent and zero supplied trial directions refused");
    }
    mk_csr_free(&m); mk_csr_free(&a);
}

int main(void)
{
    dense_pencils(); chain(); grid(); disconnected(); seed_bits(); refusals(); previous_modes();
    return wrong;
}
