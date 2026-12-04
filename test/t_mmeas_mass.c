/* Exact solid moments, shell parity, finite precision, and curved surfaces under refinement.
   Shape sizes, placements, densities and verification tolerances are MADE UP test inputs.
   The expected properties follow from the represented dimensions. */
#include "../include/mk_mmeas.h"
#include "t.h"
#include "tmesh.h"
#ifdef _OPENMP
#include <omp.h>
#endif

static mk_mmeas_mesh mesh(const tm_mesh *s)
{
    return (mk_mmeas_mesh){s->nv,s->nt,s->V,s->T};
}

static void reverse(int *t, int begin, int end)
{
    for (int i = begin; i < end; ++i) {
        int x = t[3*i]; t[3*i] = t[3*i+1]; t[3*i+1] = x;
    }
}

static const int tetra_t[12] = {0,2,1, 0,1,3, 0,3,2, 1,2,3};
static const double tetra_v[12] = {0,0,0, 1,0,0, 0,2,0, 0,0,3};

/* Compare to a box whose high corner was rounded when it entered the double
   vertex array. Compute the integral for those represented endpoints in long double. */
static int box_error(const double *lo, const double *width, double density, long double err[6])
{
    tm_mesh b = {0};
    tm_box(&b, lo, width, 1);
    mk_mmeas_mesh m = mesh(&b);
    mk_mmeas_properties p = {0};
    const int status = mk_mmeas_mass(&m, density, &p);
    tm_free(&b);
    if (status != MK_MMEAS_OK) return 0;
    long double a[3], c[3];
    for (int k = 0; k < 3; ++k) {
        const double high = lo[k]+width[k];
        a[k] = (long double)high-lo[k];
        c[k] = ((long double)high+lo[k])/2;
    }
    const long double vol = a[0]*a[1]*a[2], mass = density*vol;
    const long double area = 2*(a[0]*a[1]+a[1]*a[2]+a[2]*a[0]);
    err[0] = fabsl(p.volume-vol); err[1] = fabsl(p.area-area); err[2] = fabsl(p.mass-mass);
    err[3] = err[4] = err[5] = 0;
    long double center_scale = 0, tensor_scale = 0, origin_scale = 0;
    for (int i = 0; i < 3; ++i) {
        int j = (i+1)%3, k = (i+2)%3;
        center_scale = fmaxl(center_scale, fabsl(c[i]));
        err[3] = fmaxl(err[3], fabsl(p.centroid[i]-c[i]));
        long double center = mass*(a[j]*a[j]+a[k]*a[k])/12;
        for (int h = 0; h < 3; ++h) {
            const long double ic = h==i ? center : 0;
            const long double io = h==i ? center+mass*(c[j]*c[j]+c[k]*c[k]) : -mass*c[h]*c[i];
            tensor_scale = fmaxl(tensor_scale, fabsl(ic)); origin_scale = fmaxl(origin_scale, fabsl(io));
            err[4] = fmaxl(err[4], fabsl(p.inertia_center[i][h]-ic));
            err[5] = fmaxl(err[5], fabsl(p.inertia_origin[i][h]-io));
        }
    }
    return err[0]<=4*DBL_EPSILON*vol && err[1]<=4*DBL_EPSILON*area && err[2]<=4*DBL_EPSILON*mass &&
           err[3]<=DBL_EPSILON*center_scale && err[4]<=8*DBL_EPSILON*tensor_scale &&
           err[5]<=8*DBL_EPSILON*origin_scale;
}

/* Three pairwise perpendicular box edges of lengths sqrt(14), sqrt(5) w
   and sqrt(70) w. Its least moment is mass times 75 w^2 / 12. */
static int slender(void)
{
    tm_mesh b = {0};
    tm_box(&b,(double[]){0,0,0},(double[]){1,1,1},1);
    const double w = 0x1p-29;
    for (int i = 0; i < b.nv; ++i) {
        double x=b.V[3*i], y=b.V[3*i+1], z=b.V[3*i+2];
        b.V[3*i]=x-w*(2*y+3*z);
        b.V[3*i+1]=2*x+w*(y-6*z);
        b.V[3*i+2]=3*x+5*w*z;
    }
    mk_mmeas_mesh m=mesh(&b);
    mk_mmeas_properties p={0};
    int rc=mk_mmeas_mass(&m,1,&p);
    tm_free(&b);
    const double moment=(70*w*w)*(75*w*w)/12;
    return rc==MK_MMEAS_OK && fabs(p.principal[0]/moment-1)<1e-9;
}

static void analytic(void)
{
    long double err[6];
    CHECK(box_error((double[]){0,0,0}, (double[]){1,1,1}, 1, err),
          "unit cube: volume, area, centroid and both full inertia tensors");
    CHECK(box_error((double[]){1000000.125,-1000000.25,1000000.375}, (double[]){0.3,0.725,1.125}, 2.5, err),
          "box translated by one million: central and origin tensors against the represented edges");

    mk_mmeas_mesh m = {4,4,tetra_v,tetra_t};
    mk_mmeas_properties p = {0};
    int status = mk_mmeas_mass(&m, 1, &p);
    int good = status == MK_MMEAS_OK && p.volume == 1 && p.mass == 1;
    const double side[] = {1,2,3};
    for (int i = 0; i < 3; ++i) {
        int j = (i+1)%3, k = (i+2)%3;
        good &= p.centroid[i] == side[i]/4;
        for (int h = 0; h < 3; ++h) {
            int diagonal = i==h;
            double s = side[j]*side[j]+side[k]*side[k];
            double ic = diagonal ? 3*s/80 : side[i]*side[h]/80;
            double io = diagonal ? s/10 : -side[i]*side[h]/20;
            good &= fabs(p.inertia_center[i][h]-ic)<4e-15 && fabs(p.inertia_origin[i][h]-io)<4e-15;
        }
    }
    CHECK(good, "right tetrahedron with legs 1, 2, 3: centroid, diagonal and products about both points");

    good = status==MK_MMEAS_OK && p.principal[0]>0 && p.principal[0]<p.principal[1] &&
           p.principal[1]<p.principal[2] && fabs(mk_det3((const double (*)[3])p.axes)-1)<2e-13;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        double dot = 0, av = 0;
        for (int k = 0; k < 3; ++k) {
            dot += p.axes[i][k]*p.axes[j][k];
            av += p.inertia_center[j][k]*p.axes[i][k];
        }
        good &= fabs(dot-(i==j))<2e-13 && fabs(av-p.principal[i]*p.axes[i][j])<2e-13;
    }
    mk_mmeas_properties repeat = {0};
#ifdef _OPENMP
    const int saved_threads = omp_get_max_threads();
    omp_set_num_threads(saved_threads == 1 ? 2 : 1);
#endif
    good &= mk_mmeas_mass(&m,1,&repeat)==MK_MMEAS_OK && memcmp(&p,&repeat,sizeof p)==0;
#ifdef _OPENMP
    omp_set_num_threads(saved_threads);
#endif
    CHECK(good && slender(), "tetrahedron principal axes, a slender oblique box's least moment, and byte-identical repeated results");

    const double unit[3] = {0,0,0}, tiny[3] = {0x1p-200,0x1p-200,0x1p-200};
    CHECK(box_error(unit,tiny,0x1p600,err), "small cube with high density keeps geometric and physical measures in range");
    p = (mk_mmeas_properties){0};
    good = mk_mmeas_mass(&m,0,&p)==MK_MMEAS_OK && p.volume==1 && p.centroid[2]==0.75 && p.mass==0;
    for (int i = 0; i < 3; ++i) {
        good &= p.principal[i]==0;
        for (int j = 0; j < 3; ++j) good &= p.inertia_center[i][j]==0 && p.inertia_origin[i][j]==0;
    }
    CHECK(good, "zero density retains solid geometry and gives zero mass and both zero inertia tensors");
}

/* Four independent smooth references, in order: volume, area, moments about x and z.
   Ring of radius R swept by a disk of radius r uses dV=(R+u) du dv dtheta;
   x^2 and y^2 integrate equally by the azimuthal angle. */
static int curve_error(int torus, int level, double error[4])
{
    const double c[3] = {0,0,0}, R = 2, r = 0.5;
    tm_mesh s = {0};
    if (torus) tm_torus(&s,R,r,12<<level,8<<level);
    else tm_sphere(&s,1,c,level+1);
    mk_mmeas_mesh m = mesh(&s);
    mk_mmeas_properties p = {0};
    int status = mk_mmeas_mass(&m,1,&p);
    tm_free(&s);
    if (status!=MK_MMEAS_OK) return 0;
    const double v = torus ? 2*T_PI*T_PI*R*r*r : 4*T_PI/3;
    const double a = torus ? 4*T_PI*T_PI*R*r : 4*T_PI;
    const double ix = torus ? v*(R*R/2+5*r*r/8) : 2*v/5;
    const double iz = torus ? v*(R*R+3*r*r/4) : 2*v/5;
    error[0] = fabs(p.volume/v-1); error[1] = fabs(p.area/a-1);
    error[2] = fabs(p.inertia_center[0][0]/ix-1); error[3] = fabs(p.inertia_center[2][2]/iz-1);
    return fabs(p.centroid[0])+fabs(p.centroid[1])+fabs(p.centroid[2])<1e-13;
}

static void convergence(void)
{
    for (int torus = 0; torus < 2; ++torus) {
        int good = 1;
        double e[3][4] = {{0}};
        for (int h = 0; h < 3; ++h) good &= curve_error(torus,h,e[h]);
        for (int h = 1; h < 3; ++h) for (int k = 0; k < 4; ++k)
            good &= e[h][k]>0 && e[h-1][k] > 3.25*e[h][k] && e[h-1][k] < 4.6*e[h][k];
        CHECK(good, "%s refinements: volume, area and two moments converge quadratically to the smooth solid",
              torus ? "torus" : "sphere");
    }
}

static int refused(const mk_mmeas_mesh *m, double rho, mk_mmeas_status reason)
{
    mk_mmeas_properties p, saved;
    memset(&p,0xa5,sizeof p);
    memcpy(&saved,&p,sizeof p);
    return mk_mmeas_mass(m,rho,&p)==reason && memcmp(&saved,&p,sizeof p)==0;
}

static void shells(void)
{
    tm_mesh b = {0};
    tm_box(&b,(double[]){-2,-2,-2},(double[]){4,4,4},1);
    tm_box(&b,(double[]){-1,-1,-1},(double[]){2,2,2},1);
    tm_box(&b,(double[]){-0.5,-0.5,-0.5},(double[]){1,1,1},1);
    mk_mmeas_mesh m = mesh(&b);
    int bad_hole = refused(&m,1,MK_MMEAS_ORIENTATION);
    reverse(b.T,12,24);
    int good = 1;
    for (int k = 0; k < 2; ++k) {
        mk_mmeas_properties p = {0};
        good &= mk_mmeas_mass(&m,1,&p)==MK_MMEAS_OK && p.volume==57 && p.area==126 &&
                fabs(p.inertia_center[0][0]-(64*16.0-8*4+1)/6)<1e-12;
        reverse(b.T,0,b.nt);
    }
    CHECK(good, "solid, void and island share a centroid: volume, area and inertia in either global winding");
    tm_free(&b);

    const double little[3] = {0x1p-19,0x1p-19,0x1p-19};
    const double side = 1-0x1p-14;
    tm_box(&b,(double[]){0,0,0},(double[]){1,1,1},1);
    tm_box(&b,(double[]){2,0,0},little,1);
    tm_box(&b,(double[]){0x1p-15,0x1p-15,0x1p-15},(double[]){side,side,side},1);
    reverse(b.T,24,36);
    m = mesh(&b);
    mk_mmeas_properties p = {0};
    const long double s = side, ref = (1-s)*(1+s+s*s)+0x1p-57L;
    CHECK(mk_mmeas_mass(&m,1,&p)==MK_MMEAS_OK && fabsl(p.volume-ref)<1e-19L,
          "a small disjoint cube retains its volume beside two almost cancelling shells");
    reverse(b.T,12,24);
    CHECK(bad_hole && refused(&m,1,MK_MMEAS_ORIENTATION),
          "wrongly wound cavity and oppositely wound disjoint material each give an orientation refusal");
    tm_free(&b);
}

static void refusals(void)
{
    mk_mmeas_mesh m = {4,4,tetra_v,tetra_t};
    int t[24] = {0};
    memcpy(t,tetra_t,sizeof tetra_t);
    mk_mmeas_mesh q = {4,3,tetra_v,t};
    int rims = refused(&q,1,MK_MMEAS_OPEN);
    reverse(t,0,1); q.nt=4;
    int flips = refused(&q,1,MK_MMEAS_ORIENTATION);
    memcpy(t,tetra_t,sizeof tetra_t);
    const double v[21] = {0,0,0, 1,0,0, 0,2,0, 0,0,3, -1,0,0, 0,-2,0, 0,0,-3};
    memcpy(t+12,(int[]){0,5,4,0,4,6,0,6,5,4,5,6},12*sizeof *t);
    q=(mk_mmeas_mesh){7,8,v,t};
    int pinch = refused(&q,1,MK_MMEAS_NONMANIFOLD);
    memcpy(t+12,(int[]){0,5,1,0,1,6,0,6,5,1,5,6},12*sizeof *t);
    int shared = refused(&q,1,MK_MMEAS_NONMANIFOLD);
    CHECK(rims && flips && pinch && shared,
          "mass rejects an open rim, a flipped face, a pinched vertex and an edge shared by four faces with their reasons");

    mk_mmeas_properties dummy;
    int good = refused(NULL,1,MK_MMEAS_INPUT) && mk_mmeas_mass(&m,1,NULL)==MK_MMEAS_INPUT &&
               refused(&m,-1,MK_MMEAS_INPUT) && refused(&m,NAN,MK_MMEAS_INPUT) &&
               refused(&m,INFINITY,MK_MMEAS_INPUT);
    t[0]=4; q=(mk_mmeas_mesh){4,4,tetra_v,t};
    good &= refused(&q,1,MK_MMEAS_INPUT);
    double flat[12] = {0,0,0, 1,0,0, 0,1,0, 1,1,0};
    q=(mk_mmeas_mesh){4,4,flat,tetra_t};
    good &= refused(&q,1,MK_MMEAS_DEGENERATE);
    flat[0] = NAN;
    good &= refused(&q,1,MK_MMEAS_INPUT);
    CHECK(good, "bad arguments, nonfinite coordinates, invalid indices and a zero-volume shell preserve the output");
    q = (mk_mmeas_mesh){4,4,(const double[]){0,0,0, 4,0,0, 0,2,0, 0,0,3},tetra_t};
    CHECK(refused(&q,DBL_MAX,MK_MMEAS_RANGE) && mk_mmeas_mass(&q,1,&dummy)==MK_MMEAS_OK,
          "finite input producing unrepresentable mass gives a range refusal and preserves the output");
}

int main(void)
{
    analytic();
    convergence();
    shells();
    refusals();
    return wrong;
}
