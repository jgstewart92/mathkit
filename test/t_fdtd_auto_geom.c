#include "../include/mk_fdtd_auto_geom.h"
#include "../include/mk_fdtd.h"
#include "t.h"

static const double tetra_v[]={0,0,0, 1,0,0, 0,1,0, 0,0,1};
static const int tetra_t[]={0,2,1, 0,1,3, 0,3,2, 1,2,3};
static const int cube_t[]={0,2,1,0,3,2, 4,5,6,4,6,7, 0,1,5,0,5,4,
                           1,2,6,1,6,5, 2,3,7,2,7,6, 3,0,4,3,4,7};

static mk_fdtd_auto_shape box(double x,double y,double z,double X,double Y,double Z,int m,int priority)
{
    return (mk_fdtd_auto_shape){.kind=MK_FDTD_AUTO_BOX,.material=m,.priority=priority,
                                 .lo={x,y,z},.hi={X,Y,Z}};
}

static void integer(const char *what,int got,int expected)
{
    CHECK(got==expected,"%s measured %d, expected %d",what,got,expected);
}

static void scalar(const char *what,double got,double expected,double limit)
{
    double diff=fabs(got-expected);
    CHECK(diff<=limit,"%s measured %.13g, expected %.13g, absolute error %.3g <= %.3g",
          what,got,expected,diff,limit);
}

static void polygons(void)
{
    static const mk_poly2_i xy[]={{0,0},{4,0},{4,4},{0,4},{1,1},{3,1},{3,3},{1,3}};
    static const size_t ends[]={4,8};
    mk_fdtd_auto_shape s[2]={{.kind=MK_FDTD_AUTO_EXTRUSION,.material=6,.priority=-5,
                              .lo={0,0,1},.hi={0,0,2},.unit=0.25,.polygon={xy,8,ends,2}}};
    mk_fdtd_auto_geom g={0};
    const char *err=mk_fdtd_auto_geom_init(&g,s,1);
    integer("extruded contour construction",err==NULL,1);
    if (!err) {
        int misses=0;
        for (int j=0;j<16;j++) for (int i=0;i<16;i++) {
            double p[3]={(i+0.5)/16,(j+0.5)/16,1.5};
            int hole=(i>=4 && i<12 && j>=4 && j<12);
            misses+=mk_fdtd_auto_material_at(&g,p,-1)!=(hole?-1:6);
        }
        integer("all 256 cell-centre tags including hole",misses,0);
        scalar("polygon physical y extent",g.item[0].hi[1],1,0);
        integer("one representable step from hole on solid side",
                mk_fdtd_auto_inside_xy_(s,nextafter(0.25,0.0),0.5),1);
        integer("one representable step into the hole",
                mk_fdtd_auto_inside_xy_(s,nextafter(0.25,1.0),0.5),0);
        integer("between-plane polygon beyond z limit",mk_fdtd_auto_material_at(&g,(double[]){0.1,0.1,2.01},-1),-1);
    }
    s[1]=box(0.3,0.3,1.25,0.7,0.7,1.75,7,-5);
    err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("box inside polygon hole has disjoint material",err==NULL,1);
    s[1]=box(0.74,0.3,1.25,0.76,0.7,1.75,7,-5);
    err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("equal-priority sliver crossing hole wall",err && strstr(err,"overlapping")!=NULL,1);

    mk_poly2_i bow[]={{0,0},{2,2},{2,0},{0,2}};
    s[0].polygon=(mk_poly2_set){bow,4,ends,1};
    err=mk_fdtd_auto_geom_init(&g,s,1);
    integer("unsplit self-crossing contour refused",err!=NULL,1);
    static const size_t triangle_end[]={3};
    static const mk_poly2_i lower[]={{0,0},{15,0},{0,15}},upper[]={{8,8},{10,8},{8,10}};
    s[0].polygon=(mk_poly2_set){lower,3,triangle_end,1};
    s[0].unit=0.1;
    s[1]=s[0]; s[1].polygon.p=upper;
    err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("two disjoint triangular prisms inside overlapping axis projections",err==NULL,1);
    mk_fdtd_auto_geom_free(&g);
}

static void sheets(void)
{
    static const mk_poly2_i xy[]={{0,0},{2,0},{2,2},{0,2}};
    static const size_t end[]={4};
    mk_fdtd_auto_shape s[]={{.kind=MK_FDTD_AUTO_SHEET,.lo={0,0,1},.unit=0.5,.polygon={xy,4,end,1}},
                            {.kind=MK_FDTD_AUTO_BOX,.lo={0,0,0},.hi={1,1,1},.material=4}};
    mk_fdtd_auto_geom g={0};
    const char *err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("sheet on equal-priority substrate face",err==NULL,1);
    if (!err) {
        double p[3]={0.4,0.65,1};
        integer("both tangential E components fixed",mk_fdtd_auto_pec_at(&g,0,p)+mk_fdtd_auto_pec_at(&g,1,p),2);
        integer("normal electric field free",mk_fdtd_auto_pec_at(&g,2,p),0);
        integer("sheet carries no dielectric volume",mk_fdtd_auto_material_at(&g,p,9),4);
        p[2]=nextafter(1.0,2.0);
        integer("one representable step off sheet remains free",mk_fdtd_auto_pec_at(&g,0,p),0);
    }
    s[1].hi[2]=2; s[1].priority=1;
    err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("higher priority volume inside the sheet footprint",
            err?-1:mk_fdtd_auto_pec_at(&g,0,(double[]){0.4,0.4,1}),0);
    s[1].priority=0;
    err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("equal-priority sheet inside occupied volume refused",err!=NULL,1);
    s[1]=s[0]; s[1].lo[2]=nextafter(1.0,2.0);
    err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("separate parallel sheet planes",err==NULL,1);
    s[1]=s[0];
    err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("coincident equally ranked sheets refused",err!=NULL,1);
    mk_fdtd_auto_geom_free(&g);
}

static void volumes(void)
{
    mk_fdtd_auto_shape s[]={box(0,0,0,1,2,4,7,-3),box(0,0,0,1,1,2,5,-2)};
    mk_fdtd_auto_geom g={0};
    const char *err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("higher priority box wins",err?-1:mk_fdtd_auto_material_at(&g,(double[]){0.3,0.7,0.9},-8),5);
    mk_fdtd_auto_shape bad=s[0]; bad.hi[2]=bad.lo[2];
    err=mk_fdtd_auto_geom_init(&g,&bad,1);
    integer("zero thickness volume refused",err!=NULL,1);
    integer("failed replacement preserves the old geometry",
            mk_fdtd_auto_material_at(&g,(double[]){0.3,0.7,0.9},-8),5);
    s[1].priority=-3;
    s[1].lo[2]=4; s[1].hi[2]=4.5;
    err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("volumes meeting on a plane",err==NULL,1);
    int a=err?-1:mk_fdtd_auto_material_at(&g,(double[]){0.25,0.5,4},-8);
    mk_fdtd_auto_shape swapped[]={s[1],s[0]};
    err=mk_fdtd_auto_geom_init(&g,swapped,2);
    int b=err?-1:mk_fdtd_auto_material_at(&g,(double[]){0.25,0.5,4},-8);
    integer("material tie on an exact boundary is deterministic",a==5 && b==5,1);
    s[1].lo[2]=nextafter(4.0,0.0);
    err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("one-ulp volumetric overlap refused",err && strstr(err,"overlapping")!=NULL,1);
    mk_fdtd_auto_geom_free(&g);
}

static void meshes(void)
{
    mk_fdtd_auto_shape s[]={{.kind=MK_FDTD_AUTO_MESH,.material=12,.nv=4,.nt=4,
                             .vertices=tetra_v,.triangles=tetra_t},box(0.6,0.6,0.6,0.8,0.8,0.8,2,0)};
    mk_fdtd_auto_geom g={0};
    const char *err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("box outside tetrahedron despite shared bounding box",err==NULL,1);
    int reversed[12]; memcpy(reversed,tetra_t,sizeof reversed);
    for (int t=0;t<4;t++) { int i=reversed[3*t]; reversed[3*t]=reversed[3*t+1]; reversed[3*t+1]=i; }
    for (int dir=0;dir<2;dir++) {
        s[0].triangles=dir?reversed:tetra_t;
        err=mk_fdtd_auto_geom_init(&g,s,1);
        int wrong_cells=0;
        for (int x=0;x<7;x++) for (int y=0;y<7;y++) for (int z=0;z<7;z++) {
            double p[]={(x+0.5)/7,(y+0.5)/7,(z+0.5)/7};
            int expected=(p[0]+p[1]+p[2]<1)?12:-1;
            if (err || mk_fdtd_auto_material_at(&g,p,-1)!=expected) ++wrong_cells;
        }
        integer(dir?"343 inward-wound tetrahedron tags":"343 outward-wound tetrahedron tags",wrong_cells,0);
        int boundary=0;
        for (int k=0;k<4;k++)
            boundary+=mk_fdtd_auto_material_at(&g,tetra_v+3*k,-1)==12;
        integer(dir?"four boundary vertices of an inward-wound solid":"four boundary vertices of an outward-wound solid",boundary,4);
    }
    s[0].nt=3;
    err=mk_fdtd_auto_geom_init(&g,s,1);
    integer("open tetrahedron refused with winding diagnostic",err && strstr(err,"winding")!=NULL,1);
    s[0].nt=4;
    int invalid[12]; memcpy(invalid,tetra_t,sizeof invalid); invalid[0]=4;
    s[0].triangles=invalid;
    err=mk_fdtd_auto_geom_init(&g,s,1);
    integer("out-of-range mesh index refused",err!=NULL,1);

    /* In z planes the slanted tube has 2z <= x <= 2z+0.1. The box
       meets it only for 0.175 < z < 0.275. The z-midpoint misses it. */
    double tube[]={0,0,0, 0.1,0,0, 0.1,1,0, 0,1,0,
                   2,0,1, 2.1,0,1, 2.1,1,1, 2,1,1};
    s[0]=(mk_fdtd_auto_shape){.kind=MK_FDTD_AUTO_MESH,.vertices=tube,.triangles=cube_t,.nt=12,.nv=8};
    s[1]=box(0.45,0.25,0,0.55,0.75,1,2,0);
    err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("intersecting oblique mesh and box away from every vertex height and the middle",
            err && strstr(err,"overlapping")!=NULL,1);
    double straight[]={0.45,0.25,0, 0.55,0.25,0, 0.55,0.75,0, 0.45,0.75,0,
                       0.45,0.25,1, 0.55,0.25,1, 0.55,0.75,1, 0.45,0.75,1};
    s[1]=s[0]; s[1].vertices=straight;
    err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("intersecting closed surface meshes without an interior input vertex",
            err && strstr(err,"overlapping")!=NULL,1);
    double xy[2];
    mk_fdtd_auto_cut_xy_(tube,tube+12,0.25,xy);
    scalar("horizontal section at a quarter height",xy[0],0.5,1e-15);
    mk_fdtd_auto_seg_ seg[36];
    size_t n=mk_fdtd_auto_slice_(s,0,seg);
    integer("coplanar base retains its six directed triangle edges and four side intersections",(int)n,10);
    double v1[]={-7,-10,-4, -7,3,10, -5,0,-1, -4,3,2};
    double v2[]={-7,-10,-4, -7,3,10, -5,0,-1, -10,-23,-10};
    s[0]=(mk_fdtd_auto_shape){.kind=MK_FDTD_AUTO_MESH,.vertices=v1,.triangles=tetra_t,.nt=4,.nv=4};
    s[1]=s[0]; s[1].vertices=v2;
    err=mk_fdtd_auto_geom_init(&g,s,2);
    integer("obliquely adjacent meshes sharing only a triangular face",err==NULL,1);
    double small=0x1p-45, zero[]={0,0,0}, b[]={1,1,1}, c[]={1,1+small,1}, p[]={1,1,1+small};
    scalar("resolved facet-side determinant under cancellation",
           (double)mk_fdtd_auto_side3_(zero,b,c,p),small*small,0);
    mk_fdtd_auto_geom_free(&g);
}

static void edge_average(void)
{
    const double z[]={1,3},d[]={1,1},er[]={2,10};
    const mk_fdtd_auto_shape slab=box(0,0,0,2,2,1,0,0);
    mk_fdtd_auto_geom g={0};
    const char *err=mk_fdtd_auto_geom_init(&g,&slab,1);
    double eps[8]={0};
    for (int i=0;i<2;i++) for (int j=0;j<2;j++) for (int k=0;k<2;k++) {
        double p[]={i+0.5,j+0.5,k==0?0.5:2.5};
        eps[(i*2+j)*2+k]=er[mk_fdtd_auto_material_at(&g,p,1)];
    }
    mk_fdtd_config cfg={.n={2,2,2},.spacing={d,d,z},.eps_r=eps,.courant=0.5};
    mk_fdtd state={0};
    int ok=!err && mk_fdtd_init(&state,&cfg);
    const double expected=0.25*2+0.75*10;
    double effective=ok?state.dt/(MK_FDTD_EPS0*state.drive_[0][mk_fdtd_index(&state,0,1,1)]):HUGE_VAL;
    scalar("graded tangential edge relative permittivity from solver drive",effective,expected,3e-14);
    mk_fdtd_free(&state); mk_fdtd_auto_geom_free(&g);
}

int main(void)
{
    polygons(); sheets(); volumes(); meshes(); edge_average();
    return wrong;
}
