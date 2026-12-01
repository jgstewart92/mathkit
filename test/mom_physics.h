/* Physical fixtures for the conducting-surface tests. */
#ifndef MATHKIT_TEST_MOM_PHYSICS_H
#define MATHKIT_TEST_MOM_PHYSICS_H
#include "../include/mk_mom.h"
#include "../include/mk_mie.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MP_PI 3.141592653589793238462643383279502884
#define MP_ETA (120.0 * MP_PI)

typedef struct {
    int nv, nt, *tri;
    mk_v3 *v;
    double h, radius;
} mp_geometry;

typedef struct {
    mk_mom_mesh m;
    double complex *z, *rhs, *work;
    int *piv;
} mp_system;

static void mp_drop_geometry(mp_geometry *g)
{
    free(g->tri);
    free(g->v);
    *g = (mp_geometry){0};
}

static int mp_geometry_storage(mp_geometry *g, int nv, int nt)
{
    g->nv = nv;
    g->nt = nt;
    g->v = calloc((size_t)nv, sizeof *g->v);
    g->tri = calloc(3u*(size_t)nt, sizeof *g->tri);
    return g->v && g->tri ? 0 : -1;
}

/* Three barycentric integer weights identify a node. A base edge has one
   shared run of n-1 nodes, numbered from its lower-numbered base vertex. */
static int mp_ico_index(int n, int face, const int id[3], int edges[12][12],
                        int b, int c)
{
    int w[3] = {n-b-c,b,c};
    for (int i=0; i<3; ++i)
        if (w[i] == n) return id[i];
    for (int i=0; i<3; ++i) {
        if (w[i]) continue;
        int u=(i+1)%3, v=(i+2)%3;
        if (id[u] > id[v]) { int tmp=u; u=v; v=tmp; }
        return 12 + edges[id[u]][id[v]]*(n-1) + w[v]-1;
    }
    return 12 + 30*(n-1) + face*(n-1)*(n-2)/2 +
           (b-1)*(n-1) - (b-1)*b/2 + c-1;
}

static int mp_sphere_mesh(mp_geometry *g, int n, int inscribed)
{
    if (n<1 || n>32 || mp_geometry_storage(g,10*n*n+2,20*n*n)) return -1;
    const double phi=(1+sqrt(5.0))*0.5;
    const mk_v3 base[12]={{0,1,phi},{0,-1,phi},{0,1,-phi},{0,-1,-phi},
        {1,phi,0},{-1,phi,0},{1,-phi,0},{-1,-phi,0},
        {phi,0,1},{phi,0,-1},{-phi,0,1},{-phi,0,-1}};
    int edges[12][12], ned=0, face=0, nt=0;
    for (int a=0; a<12; ++a)
        for (int b=a+1; b<12; ++b)
            edges[a][b]=mk_v3_dist(base[a],base[b]) < 2.5 ? ned++ : -1;
    for (int a=0; a<12; ++a) for (int b=a+1; b<12; ++b) for (int c=b+1; c<12; ++c) {
        if (edges[a][b]<0 || edges[b][c]<0 || edges[a][c]<0) continue;
        int id[3]={a,b,c};
        if (mk_v3_dot(base[a],mk_v3_cross(base[b],base[c]))<0) { id[1]=c; id[2]=b; }
        for (int i=0; i<=n; ++i) for (int j=0; j<=n-i; ++j) {
            int v=mp_ico_index(n,face,id,edges,i,j);
            mk_v3 q=mk_v3_scale(base[id[0]],n-i-j);
            q=mk_v3_mad(q,base[id[1]],i);
            q=mk_v3_mad(q,base[id[2]],j);
            g->v[v]=mk_v3_norm(q);
            if (i+j==n) continue;
            int v1=mp_ico_index(n,face,id,edges,i+1,j);
            int v2=mp_ico_index(n,face,id,edges,i,j+1);
            g->tri[3*nt]=v; g->tri[3*nt+1]=v1; g->tri[3*nt+2]=v2; ++nt;
            if (i+j+1<n) {
                int v3=mp_ico_index(n,face,id,edges,i+1,j+1);
                g->tri[3*nt]=v1; g->tri[3*nt+1]=v3; g->tri[3*nt+2]=v2; ++nt;
            }
        }
        ++face;
    }
    if (face!=20 || ned!=30 || nt!=g->nt) return -1;
    double vol6=0, h=0;
    for (int t=0; t<nt; ++t) {
        int *v=&g->tri[3*t];
        vol6+=mk_v3_dot(g->v[v[0]],mk_v3_cross(g->v[v[1]],g->v[v[2]]));
        for (int s=0; s<3; ++s) h=fmax(h,mk_v3_dist(g->v[v[s]],g->v[v[(s+1)%3]]));
    }
    if (!(vol6 > 0)) return -1;
    g->radius=inscribed ? 1.0 : cbrt(8*MP_PI/vol6);
    g->h=h*g->radius;
    for (int i=0; i<g->nv; ++i) g->v[i]=mk_v3_scale(g->v[i],g->radius);
    return 0;
}

static int mp_strip_mesh(mp_geometry *g, int nx, int ny)
{
    if (mp_geometry_storage(g,(nx+1)*(ny+1),2*nx*ny)) return -1;
    for (int i=0; i<=nx; ++i) for (int j=0; j<=ny; ++j)
        g->v[i*(ny+1)+j]=(mk_v3){0.5*((double)i/nx-0.5),0.01*((double)j/ny-0.5),0};
    int t=0;
    for (int i=0; i<nx; ++i) for (int j=0; j<ny; ++j) {
        int a=i*(ny+1)+j,b=a+ny+1;
        g->tri[t++]=a; g->tri[t++]=b; g->tri[t++]=b+1;
        g->tri[t++]=a; g->tri[t++]=b+1; g->tri[t++]=a+1;
    }
    g->h=hypot(0.5/nx,0.01/ny);
    return 0;
}

static void mp_drop_system(mp_system *s)
{
    free(s->piv); free(s->work); free(s->rhs); free(s->z);
    mk_mom_free(&s->m);
    *s=(mp_system){0};
}

static int mp_build(mp_system *s, const mp_geometry *g)
{
    if (mk_mom_build(&s->m,g->nv,g->v,g->nt,g->tri)) return -1;
    size_t n=(size_t)s->m.ne;
    s->z=malloc(n*n*sizeof *s->z);
    s->piv=malloc(n*sizeof *s->piv);
    s->rhs=malloc(n*sizeof *s->rhs);
    s->work=calloc(n,sizeof *s->work);
    return s->z && s->piv && s->rhs && s->work ? 0 : -1;
}

static int mp_wave(mp_system *s, double k, double alpha)
{
    return mk_mom_matrix(&s->m,k,MP_ETA,alpha,s->z) ||
           mk_mom_plane(&s->m,k,alpha,(mk_v3){0,0,1},(mk_v3){1,0,0},s->rhs) ||
           mk_mom_solve(&s->m,s->z,s->rhs,s->piv);
}

static double mp_rcs(mp_system *s, double k, double theta, int perpendicular)
{
    double sn=sin(theta);
    mk_v3 direction={perpendicular ? 0.0 : sn, perpendicular ? sn : 0.0, cos(theta)};
    double complex field[3];
    if (mk_mom_far(&s->m,k,MP_ETA,s->rhs,direction,field)) return (double)NAN;
    return mk_mom_rcs(field,1.0);
}

typedef struct {
    double h, density, back, broad, max_db;
    int angle, perpendicular, readings;
} mp_scatter;

static int mp_sphere_sample(double k, int n, int inscribed, int angles,
                            double reference_radius, mp_scatter *r)
{
    mp_geometry g={0};
    mp_system s={0};
    int bad=mp_sphere_mesh(&g,n,inscribed) || mp_build(&s,&g) || !s.m.closed ||
            s.m.ne!=30*n*n || mp_wave(&s,k,1.0);
    if (!bad) {
        r->h=g.h;
        r->density=2*MP_PI/(k*g.h);
        r->back=mp_rcs(&s,k,MP_PI,1);
        r->broad=mp_rcs(&s,k,MP_PI/2,1);
        fprintf(stderr,"sphere k=%.9g n=%d faces=%d edges=%d radius=%.11g h=%.11g density=%.8g back=%.12g broad=%.12g\n",
                k,n,g.nt,s.m.ne,g.radius,g.h,r->density,r->back,r->broad);
        bad=!(isfinite(r->back) && r->back>0 && isfinite(r->broad) && r->broad>0);
        if (angles) for (int deg=0; deg<=180; deg+=15) {
            double th=deg*MP_PI/180, per,par;
            if (mk_mie_pec(k,reference_radius,th,&per,&par)) { bad=1; break; }
            for (int p=0; p<2; ++p) {
                double val=mp_rcs(&s,k,th,p), ref=p?per:par;
                double db=10*log10(val/ref);
                if (!r->readings || fabs(db)>r->max_db) {
                    r->max_db=fabs(db);
                    r->angle=deg;
                    r->perpendicular=p;
                }
                ++r->readings;
                fprintf(stderr,"angle k=%.9g n=%d deg=%d pol=%s mom=%.12g mie=%.12g dB=%+.8g\n",
                        k,n,deg,p?"perpendicular":"parallel",val,ref,db);
                if (!isfinite(db)) bad=1;
            }
        }
    }
    mp_drop_system(&s); mp_drop_geometry(&g);
    if (bad) printf("FAIL sphere calculation ka=%.9g subdivision=%d finite=0 expected=1\n",k,n);
    return bad;
}

static int mp_nominal(double k)
{
    for (int n=1; n<=32; ++n) {
        mp_geometry g={0};
        int st=mp_sphere_mesh(&g,n,0);
        double d=st?0:2*MP_PI/(k*g.h);
        mp_drop_geometry(&g);
        if (st) return -1;
        if (d>=10) return n;
    }
    return -1;
}

static double mp_db(double v, double ref)
{
    return fabs(10*log10(v/ref));
}

static int mp_scatter_rows(double k, const mp_scatter *a, const mp_scatter *b,
                           const mp_scatter *c, int wrong)
{
    double rback, rbroad, parallel;
    double radius=wrong?0.1:1.0;
    if (mk_mie_pec(k,radius,MP_PI,&rback,&parallel) ||
        mk_mie_pec(k,radius,MP_PI/2,&rbroad,&parallel)) return 1;
    int bad=0;
    for (int dir=0; dir<2; ++dir) {
        double ref=dir?rbroad:rback;
        double ea=mp_db(dir?a->broad:a->back,ref), eb=mp_db(dir?b->broad:b->back,ref);
        double ec=mp_db(dir?c->broad:c->back,ref);
        double p=a->h>b->h ? log(ea/eb)/log(a->h/b->h) : (double)NAN;
        double q=b->h>c->h ? log(eb/ec)/log(b->h/c->h) : (double)NAN;
        int acc=eb<=0.5 && ec<=0.5;
        int conv=a->h>b->h && b->h>c->h && ec<ea && isfinite(p) && isfinite(q);
        printf("%s sphere ka=%g %s nominal_error_dB=%.9g fine_error_dB=%.9g bound=0.5 density=%.8g\n",
               acc?"PASS":"FAIL",k,dir?"broadside":"backscatter",eb,ec,b->density);
        printf("%s sphere ka=%g %s coarse_error_dB=%.9g fine_error_dB=%.9g observed_orders=%.6g,%.6g bound_fine<coarse\n",
               conv?"PASS":"FAIL",k,dir?"broadside":"backscatter",ea,ec,p,q);
        bad+=!acc+!conv;
    }
    int cover=b->readings==26 && b->max_db<=0.5;
    printf("%s sphere ka=%g angular sweep worst_error_dB=%.9g bound=0.5 angle_deg=%d pol=%s readings=%d expected=26\n",
           cover?"PASS":"FAIL",k,b->max_db,b->angle,b->perpendicular?"perpendicular":"parallel",b->readings);
    bad+=!cover;
    return bad;
}

static int mp_sphere_series(double k, int wrong)
{
    int n=mp_nominal(k);
    if (n<2 || n>=32) { printf("FAIL sphere nominal subdivision=%d bound=[2,31]\n",n); return 1; }
    mp_scatter a={0},b={0},c={0};
    double radius=wrong?0.1:1.0;
    if (mp_sphere_sample(k,n-1,0,0,radius,&a) || mp_sphere_sample(k,n,0,1,radius,&b)) return 1;
    if (wrong) c=b;
    else if (mp_sphere_sample(k,n+1,0,0,radius,&c)) return 1;
    return mp_scatter_rows(k,&a,&b,&c,wrong);
}

/* The regular l=1 electric spherical wave whose axis is p has E(0)=2p/3.
   Its tangential H is i j1 (p x n)/eta. Only its current contributes to
   the integral against p; the PEC outgoing-wave coefficient and Wronskian
   leave Qx = 4 pi a^2 / (eta x [x h1^(2)]'). Here a=1. */
static double complex mp_exact_current(double x)
{
    double sx=sin(x),cx=cos(x);
    double dp=sx + cx/x - sx/(x*x), dq=cx - sx/x - cx/(x*x);
    return 4*MP_PI/(MP_ETA*x*(dp+(double complex)I*dq));
}

static double complex mp_current_integral(const mp_geometry *g, const mp_system *s)
{
    double complex sum=0;
    for (int t=0; t<g->nt; ++t) {
        int *v=&g->tri[3*t];
        mk_v3 a=g->v[v[0]], b=g->v[v[1]], c=g->v[v[2]];
        mk_v3 cent=mk_v3_scale(mk_v3_add(a,mk_v3_add(b,c)),1.0/3.0);
        double area=0.5*mk_v3_len(mk_v3_cross(mk_v3_sub(b,a),mk_v3_sub(c,a)));
        double complex j[3];
        if (mk_mom_current(&s->m,t,cent,s->rhs,j)) return (double)NAN;
        sum+=area*j[0];
    }
    return sum;
}

static double mp_psi_prime(double x)
{
    return sin(x)+(cos(x)-sin(x)/x)/x;
}

static int mp_resonance(int n, int wrong, int sweep)
{
    mp_geometry g={0};
    mp_system s={0};
    int bad=mp_sphere_mesh(&g,n,0) || mp_build(&s,&g);
    double lo=2.5,hi=3.0;
    for (int j=0; j<50; ++j) {
        double mid=0.5*(lo+hi);
        if (mp_psi_prime(mid)>0) lo=mid; else hi=mid;
    }
    double root=0.5*(lo+hi), worst=-1, here=0, peak=0;
    const double offset[]={-0.30,-0.06,-0.04,-0.02,0,0.01,0.02,0.03,0.04,0.05,
                          0.06,0.07,0.08,0.09,0.10,0.11,0.12,0.13,0.14,0.30};
    for (size_t i=0; !bad && i<sizeof offset/sizeof *offset; ++i) {
        if (!sweep && offset[i]!=0) continue;
        double x=root+offset[i], e[2];
        double complex exact=mp_exact_current(x);
        for (int f=0; f<2; ++f) {
            double alpha=f && !wrong ? 0.5 : 1.0;
            if (mp_wave(&s,x,alpha)) { bad=1; break; }
            double complex q=mp_current_integral(&g,&s);
            e[f]=cabs(q-exact)/cabs(exact);
            if (!isfinite(e[f])) { bad=1; break; }
            fprintf(stderr,"resonance n=%d root=%.12g x=%.12g alpha=%.1f Qre=%.12g Qim=%.12g exactRe=%.12g exactIm=%.12g error=%.9g\n",
                    n,root,x,alpha,creal(q),cimag(q),creal(exact),cimag(exact),e[f]);
        }
        if (!bad && fabs(offset[i])<0.2 && e[0]>worst) { worst=e[0]; here=e[1]; peak=x; }
    }
    mp_drop_system(&s); mp_drop_geometry(&g);
    int pass=!bad && worst>0.1 && here<0.1 && here*2<worst;
    printf("%s sphere interior resonance ka=%.12g peak_ka=%.12g EFIE_error=%.8g CFIE_error=%.8g bounds=EFIE>0.1,CFIE<0.1,CFIE<EFIE/2\n",
           pass?"PASS":"FAIL",root,peak,worst,here);
    return !pass;
}

/* Use the signed +x flux through each subedge under a common voltage.
   The last strip on the negative-x side supplies the test point. */
static int mp_strip_sample(int nx, int ny, double complex *z)
{
    mp_geometry g={0};
    mp_system s={0};
    int bad=mp_strip_mesh(&g,nx,ny) || mp_build(&s,&g) || s.m.closed;
    if (!bad) bad=mk_mom_matrix(&s.m,2*MP_PI,MP_ETA,1.0,s.z);
    if (!bad) memset(s.rhs,0,(size_t)s.m.ne*sizeof *s.rhs);
    double sign[16]={0};
    int edge[16]={0};
    int row=(nx/2)*(ny+1);
    for (int j=0; !bad && j<ny; ++j) {
        int a=row+j,b=a+1, t=2*((nx/2-1)*ny+j);
        edge[j]=mk_mom_edge_index(&s.m,a,b);
        if (edge[j]<0) { bad=1; break; }
        memset(s.work,0,(size_t)s.m.ne*sizeof *s.work);
        s.work[edge[j]]=1;
        mk_v3 p=mk_v3_scale(mk_v3_add(g.v[a],g.v[b]),0.5);
        double complex basis[3];
        if (mk_mom_current(&s.m,t,p,s.work,basis) ||
            fabs(fabs(creal(basis[0]))-1)>2e-12) { bad=1; break; }
        sign[j]=copysign(1.0,creal(basis[0]));
        if (mk_mom_gap(&s.m,edge[j],sign[j],s.work)) { bad=1; break; }
        for (int i=0; i<s.m.ne; ++i) s.rhs[i]+=s.work[i];
    }
    if (!bad) bad=mk_mom_solve(&s.m,s.z,s.rhs,s.piv);
    double complex port=0;
    if (!bad) {
        for (int j=0; j<ny; ++j)
            port+=sign[j]*mk_v3_dist(g.v[row+j],g.v[row+j+1])*s.rhs[edge[j]];
        *z=1.0/port;
        if (ny==1) {
            double complex single=mk_mom_impedance(&s.m,edge[0],sign[0],s.rhs);
            double delta=cabs(*z-single)/fmax(1.0,cabs(*z));
            int match=delta<=2e-13;
            printf("%s single-edge strip impedance relative_difference=%.8g bound=2e-13\n",
                   match?"PASS":"FAIL",delta);
            bad+=!match;
        }
        fprintf(stderr,"dipole nx=%d ny=%d edges=%d h=%.9g R=%.12g X=%.12g delta_King_R=%+.8g delta_King_X=%+.8g\n",
                nx,ny,s.m.ne,g.h,creal(*z),cimag(*z),creal(*z)-73.13,cimag(*z)-42.5);
        if (!isfinite(creal(*z)) || !isfinite(cimag(*z))) bad=1;
    }
    mp_drop_system(&s); mp_drop_geometry(&g);
    if (bad) printf("FAIL strip calculation cells=%d,%d finite=0 expected=1\n",nx,ny);
    return bad;
}

static int mp_dipole(int levels, int wrong)
{
    double complex z[4]={0};
    for (int l=0; l<levels; ++l)
        if (mp_strip_sample(8<<l,1<<l,z+l)) return 1;
    if (wrong) z[levels-1]=-z[levels-1];
    double delta[3]={0};
    int pass=1;
    for (int l=0; l<levels; ++l) {
        if (!(creal(z[l])>0)) pass=0;
        if (l>0) delta[l-1]=cabs(z[l]-z[l-1]);
    }
    for (int l=2; l<levels; ++l) {
        if (!(delta[l-1]<delta[l-2])) pass=0;
        fprintf(stderr,"dipole_order cells=%d,%d,%d coarse_delta=%.12g fine_delta=%.12g order=%.9g\n",
                8<<(l-2),8<<(l-1),8<<l,delta[l-2],delta[l-1],log2(delta[l-2]/delta[l-1]));
    }
    printf("%s half-wave strip R=%.9g X=%+.9g ohm sinusoidal_R=73.13 sinusoidal_X=42.5 changes=%.9g,%.9g",
           pass?"PASS":"FAIL",creal(z[levels-1]),cimag(z[levels-1]),delta[0],delta[1]);
    if (levels==4) printf(",%.9g",delta[2]);
    printf(" bound=positive_R_and_decreasing_changes\n");
    return !pass;
}

static int mom_physics_main(int argc, char **argv)
{
    if (argc==1 || strcmp(argv[1],"smoke")==0) {
        int n=mp_nominal(1.0);
        mp_scatter s={0};
        double back,broad,parallel;
        if (n<1 || mp_sphere_sample(1,n,0,0,1.0,&s) ||
            mk_mie_pec(1,1,MP_PI,&back,&parallel) ||
            mk_mie_pec(1,1,MP_PI/2,&broad,&parallel)) return 1;
        double err=fmax(mp_db(s.back,back),mp_db(s.broad,broad));
        int pass=err<=0.5;
        printf("%s sphere ka=1 backscatter and broadside max_error_dB=%.9g bound=0.5 density=%.8g\n",
               pass?"PASS":"FAIL",err,s.density);
        int bad=!pass;
        bad+=mp_dipole(3,0);
        return bad+mp_resonance(3,0,0);
    }
    if (strcmp(argv[1],"series")==0 && argc>=3)
        return mp_sphere_series(strtod(argv[2],NULL),argc==4 && strcmp(argv[3],"bad")==0);
    if (strcmp(argv[1],"sample")==0 && argc>=4) {
        mp_scatter s={0};
        return mp_sphere_sample(strtod(argv[2],NULL),atoi(argv[3]),argc==5 && strcmp(argv[4],"inscribed")==0,1,1.0,&s);
    }
    if (strcmp(argv[1],"resonance")==0 && argc>=3)
        return mp_resonance(atoi(argv[2]),argc==4 && strcmp(argv[3],"bad")==0,1);
    if (strcmp(argv[1],"dipole")==0)
        return mp_dipole(argc>=3 && strcmp(argv[2],"small")==0?3:4,
                         argc>=3 && strcmp(argv[argc-1],"bad")==0);
    if (strcmp(argv[1],"full")==0 && argc==2) {
        int bad=0;
        for (int k=1; k<=5; k+=2) bad+=mp_sphere_series(k,0);
        bad+=mp_dipole(4,0);
        return bad+mp_resonance(3,0,1);
    }
    fprintf(stderr,"usage: t_mom [smoke|series ka [bad]|sample ka n [inscribed]|resonance n [bad]|dipole [small] [bad]|full]\n");
    return 1;
}

#endif
