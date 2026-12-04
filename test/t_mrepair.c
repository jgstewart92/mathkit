/* Indexed surfaces and unindexed corners. Expected topology comes from edge
   incidence; the volume and occupied points of a box union have independent answers.
   With a directory argument write the before and after surfaces for an external check. */
#include "../include/mk_fdtd_auto_geom.h"
#include "../include/mk_refit.h"
#include "../include/mk_rng.h"
#include <stdlib.h>
static long fail_after = -1;
static void *repair_malloc(size_t n)
{
    if (fail_after == 0) return NULL;
    if (fail_after > 0) --fail_after;
    return malloc(n);
}
#define malloc repair_malloc
#include "../include/mk_mrepair.h"
#undef malloc
#include "t.h"
#include "tmesh.h"
#ifdef _OPENMP
#include <omp.h>
#endif

static mk_gmesh take_mesh(tm_mesh *g)
{
    mk_gmesh m = {g->V,g->T,g->nv,g->nt,NULL};
    memset(g,0,sizeof *g);
    return m;
}
static mk_gmesh saved(const mk_gmesh *m)
{
    mk_gmesh p = {malloc(3*(size_t)m->nv*sizeof(double)),malloc(3*(size_t)m->nt*sizeof(int)),
                  m->nv,m->nt,m->keep ? malloc((size_t)m->nv) : NULL};
    memcpy(p.V,m->V,3*(size_t)m->nv*sizeof(double));
    memcpy(p.T,m->T,3*(size_t)m->nt*sizeof(int));
    if (m->keep) memcpy(p.keep,m->keep,(size_t)m->nv);
    return p;
}
static int equal_bytes(const mk_gmesh *a,const mk_gmesh *b)
{
    return a->nv==b->nv && a->nt==b->nt && !!a->keep==!!b->keep &&
           !memcmp(a->V,b->V,3*(size_t)a->nv*sizeof(double)) &&
           !memcmp(a->T,b->T,3*(size_t)a->nt*sizeof(int)) &&
           (!a->keep || !memcmp(a->keep,b->keep,(size_t)a->nv));
}
static void write_shape(const char *name,const mk_gmesh *m)
{
    tm_write(name,m->V,m->nv,m->T,m->nt,NULL);
}

typedef struct { int lo,hi,direction; } test_edge;
static int by_edge(const void *va,const void *vb)
{
    const test_edge *a=va,*b=vb;
    return a->lo!=b->lo ? a->lo-b->lo : a->hi-b->hi;
}
typedef struct { int chi,open,many,flips,components; } test_topology;
static int test_root(int *p,int i) { while (i!=p[i]) i=p[i]; return i; }
static test_topology topology(const mk_gmesh *m)
{
    int *parent=malloc((size_t)m->nv*sizeof *parent);
    unsigned char *used=calloc((size_t)m->nv,1);
    test_edge *e=malloc(3*(size_t)m->nt*sizeof *e);
    test_topology s={0};
    int vertices=0,edges=0;
    for (int i=0;i<m->nv;i++) parent[i]=i;
    for (int t=0;t<m->nt;t++) for (int k=0;k<3;k++) {
        const int *f=m->T+3*(size_t)t;
        int a=f[k],b=f[(k+1)%3],i=3*t+k;
        if (a<0 || a>=m->nv || b<0 || b>=m->nv) { s.many=-1; goto done; }
        e[i]=(test_edge){a<b?a:b,a<b?b:a,a<b?1:-1};
        if (!used[a]) { used[a]=1; vertices++; }
        int ra=test_root(parent,a),rb=test_root(parent,b);
        if (ra!=rb) parent[rb]=ra;
    }
    qsort(e,3*(size_t)m->nt,sizeof *e,by_edge);
    for (int i=0;i<3*m->nt;) {
        int j=i+1;
        while (j<3*m->nt && !by_edge(e+i,e+j)) j++;
        edges++;
        s.open+=j-i==1; s.many+=j-i>2;
        s.flips+=j-i==2 && e[i].direction==e[i+1].direction;
        i=j;
    }
    for (int i=0;i<m->nv;i++) s.components+=used[i] && parent[i]==i;
    s.chi=vertices-edges+m->nt;
done:
    free(e); free(used); free(parent);
    return s;
}
static int closed_as(const mk_gmesh *m,int components,int genus)
{
    test_topology s=topology(m);
    return s.components==components && !s.open && !s.many && !s.flips &&
           s.chi==2*(components-genus);
}
static void flip(int *t) { int tmp=t[1]; t[1]=t[2]; t[2]=tmp; }
static const int tetra_faces[4][3]={{0,2,1},{0,1,3},{0,3,2},{1,2,3}};
static void add_tetra_faces(tm_mesh *g,const int v[4],int reverse)
{
    for (int i=0;i<4;i++) {
        const int *t=tetra_faces[i];
        tm_tri(g,v[t[0]],v[t[reverse?2:1]],v[t[reverse?1:2]]);
    }
}
static void add_tetra(tm_mesh *g,double x,double y,double z)
{
    const int v[4]={g->nv,g->nv+1,g->nv+2,g->nv+3};
    tm_vert(g,x,y,z); tm_vert(g,x+1,y,z); tm_vert(g,x,y+1,z); tm_vert(g,x,y,z+1);
    add_tetra_faces(g,v,0);
}
static mk_gmesh test_torus(void)
{
    tm_mesh g={0};
    tm_torus(&g,2,0.5,12,8);
    return take_mesh(&g);
}

static void cleanup_rows(void)
{
    mk_mrepair_opts o=mk_mrepair_defaults();
    mk_mrepair_report r={0};
    tm_mesh g={0};
    /* Component 0 -> 1 -> 2 crosses a bucket. Point 4 is outside the Euclidean sphere. */
    tm_vert(&g,0,0,0); tm_vert(&g,0.75,0,0); tm_vert(&g,1.5,0,0);
    tm_vert(&g,0,3,0); tm_vert(&g,-0.75,-0.75,0); tm_tri(&g,2,3,4);
    mk_gmesh m=take_mesh(&g);
    m.keep=malloc(5);
    for (int i=0;i<5;i++) m.keep[i]=(unsigned char)(20+i);
    o.weld=1;
    int rc=mk_mrepair_weld(&m,&o,&r);
    CHECK(!rc && m.nv==3 && r.welded==2 && m.T[0]==0 && m.T[1]==1 && m.T[2]==2 &&
          m.V[6]==-0.75 && m.keep[1]==23 && m.keep[2]==24 && r.weld_move==1.5,
          "weld joins a chain across cells, keeps representatives and measures the full move");
    mk_gmesh_free(&m);

    tm_vert(&g,0,0,0); tm_vert(&g,3,4,0); tm_vert(&g,3,nextafter(4.0,5.0),0);
    tm_vert(&g,-3,nextafter(4.0,5.0),0); tm_tri(&g,0,1,3);
    m=take_mesh(&g); o.weld=5;
    rc=mk_mrepair_weld(&m,&o,&r);
    CHECK(!rc && m.nv==2 && m.T[0]==m.T[1] && m.T[1]!=m.T[2] && r.weld_move>=5,
          "weld includes the exact radius and excludes the isolated next representable distance");
    mk_gmesh_free(&m);

    add_tetra(&g,0,0,0);
    tm_vert(&g,2,0,0); tm_tri(&g,0,1,4); tm_tri(&g,0,0,2);
    tm_tri(&g,1,2,0); /* reverse of the original first face */
    m=take_mesh(&g);
    write_shape("repair_cleanup_before",&m);
    rc=mk_mrepair_clean(&m,NULL,&r);
    CHECK(!rc && m.nv==4 && m.nt==4 && r.degenerate==2 && r.duplicate==1 && r.unused==1 &&
          !memcmp(m.T,tetra_faces,sizeof tetra_faces),
          "cleanup drops two zero-area faces, the later reversed duplicate and its unused vertex");
    write_shape("repair_cleanup",&m);
    mk_gmesh_free(&m);

    m=test_torus();
    m.keep=malloc((size_t)m.nv);
    for (int i=0;i<m.nv;i++) m.keep[i]=(unsigned char)(i%7);
    mk_gmesh prior=saved(&m);
    double *v=m.V; int *t=m.T; unsigned char *marks=m.keep;
    rc=mk_mrepair(&m,NULL,&r);
    CHECK(!rc && equal_bytes(&m,&prior) && m.V==v && m.T==t && m.keep==marks && closed_as(&m,1,1) &&
          !r.welded && !r.flipped && !r.holes && !r.crossings && r.weld_move==0 && r.field_move==0,
          "a clean indexed torus retains every coordinate, face, mark and buffer");
    write_shape("repair_good",&m);
    /* Unshare every triangle corner. */
    double *xyz=malloc(9*(size_t)prior.nt*sizeof(double));
    for (int i=0;i<3*prior.nt;i++) memcpy(xyz+3*(size_t)i,prior.V+3*(size_t)prior.T[i],3*sizeof(double));
    if (tm_dir) {
        int *indices=malloc(3*(size_t)prior.nt*sizeof *indices);
        for (int i=0;i<3*prior.nt;i++) indices[i]=i;
        tm_write("repair_soup_before",xyz,3*prior.nt,indices,prior.nt,NULL);
        free(indices);
    }
    rc=mk_mrepair_soup(xyz,prior.nt,NULL,&m,&r);
    CHECK(!rc && closed_as(&m,1,1) && r.welded==3*prior.nt-prior.nv && m.nv==prior.nv &&
          m.nt==prior.nt && fabs(tm_volume(m.V,m.T,m.nt)-tm_volume(prior.V,prior.T,prior.nt))<1e-12,
          "unindexed torus corners join into one shell with one handle");
    write_shape("repair_torus",&m);
    free(xyz); mk_gmesh_free(&prior); mk_gmesh_free(&m);
}

static void topology_rows(void)
{
    tm_mesh g={0};
    mk_mrepair_report r={0};
    add_tetra(&g,0,0,0);
    add_tetra(&g,3,2,-1);
    for (int i=4;i<8;i++) flip(g.T+3*i);
    flip(g.T+3); /* one face on the first tetrahedron */
    mk_gmesh m=take_mesh(&g);
    write_shape("repair_flips_before",&m);
    int rc=mk_mrepair_orient(&m,NULL,&r);
    CHECK(!rc && closed_as(&m,2,0) && r.flipped>=5 &&
          fabs(tm_volume(m.V,m.T,4)-1.0/6)<1e-12 && fabs(tm_volume(m.V,m.T+12,4)-1.0/6)<1e-12,
          "a backward piece and a single reversed face both point outward");
    write_shape("repair_flips",&m); mk_gmesh_free(&m);

    add_tetra(&g,0,0,0);
    for (int i=0;i<4;i++) flip(g.T+3*i);
    add_tetra(&g,3,2,-1); g.nt--;
    m=take_mesh(&g);
    rc=mk_mrepair_orient(&m,NULL,&r);
    CHECK(!rc && r.flipped==4 && tm_volume(m.V,m.T,4)>0 && topology(&m).open==3,
          "a closed inward shell turns outward beside an open component");
    mk_gmesh_free(&m);

    for (int edge=0;edge<=1;edge++) {
        add_tetra(&g,0,0,0);
        int b=edge?1:tm_vert(&g,-1,0,0);
        int c=tm_vert(&g,0,-1,0),d=tm_vert(&g,0,0,-1);
        add_tetra_faces(&g,(int[]){0,b,c,d},!edge);
        m=take_mesh(&g);
        m.keep=malloc((size_t)m.nv);
        memset(m.keep,37,(size_t)m.nv);
        test_topology before=topology(&m);
        write_shape(edge?"repair_shared_edge_before":"repair_bowtie_before",&m);
        mk_gmesh split=saved(&m);
        int split_rc=mk_mrepair_split(&split,NULL,&r);
        int parts_ok=!split_rc && closed_as(&split,2,0) && split.nv==8;
        mk_gmesh_free(&split);
        rc=mk_mrepair(&m,NULL,&r);
        int marks=1;
        for (int i=0;i<m.nv;i++) marks&=m.keep && m.keep[i]==37;
        if (edge) {
            CHECK(parts_ok && before.many==1 && !rc && closed_as(&m,2,0) && r.split_edges==1 &&
                  r.split_vertices==2 && m.nv==8 && marks && !r.field_regions,
                  "two shells sharing one edge separate into closed marked fans");
        } else {
            CHECK(parts_ok && before.chi==3 && !rc && closed_as(&m,2,0) && r.split_edges==0 &&
                  r.split_vertices==1 && m.nv==8 && marks && !r.field_regions,
                  "a bow-tie vertex splits into two closed marked shells");
        }
        write_shape(edge?"repair_shared_edge":"repair_bowtie",&m);
        mk_gmesh_free(&m);
    }

    add_tetra(&g,0,0,0); g.nt--;
    m=take_mesh(&g);
    write_shape("repair_triangle_before",&m);
    rc=mk_mrepair_fill(&m,NULL,&r);
    CHECK(!rc && closed_as(&m,1,0) && r.holes==1 && r.fill_faces==1 && m.nt==4,
          "the missing triangular face closes in the opposite direction to its rim");
    write_shape("repair_triangle",&m); mk_gmesh_free(&m);

    tm_box(&g,(double[]){0,0,0},(double[]){1,1,1},1);
    memmove(g.T,g.T+12,3*(size_t)(g.nt-4)*sizeof(int)); g.nt-=4;
    m=take_mesh(&g); test_topology tube=topology(&m);
    write_shape("repair_two_holes_before",&m);
    rc=mk_mrepair(&m,NULL,&r);
    CHECK(tube.open==8 && tube.chi==0 && !rc && closed_as(&m,1,0) && r.holes==2 &&
          r.fill_faces==4 && fabs(tm_volume(m.V,m.T,m.nt)-1)<1e-12,
          "both open ends of a square tube close with four triangles");
    write_shape("repair_two_holes",&m); mk_gmesh_free(&m);

    const int ring[6][2]={{0,0},{3,0},{3,1},{1,1},{1,3},{0,3}};
    for (int h=0;h<2;h++) for (int i=0;i<6;i++) tm_vert(&g,ring[i][0],ring[i][1],h);
    const int bottom[4][3]={{0,3,1},{1,3,2},{0,5,3},{3,5,4}};
    for (int i=0;i<4;i++) tm_tri(&g,bottom[i][0],bottom[i][1],bottom[i][2]);
    for (int i=0;i<6;i++) {
        int j=(i+1)%6;
        tm_tri(&g,i,j,j+6); tm_tri(&g,i,j+6,i+6);
    }
    m=take_mesh(&g); mk_gmesh prior=saved(&m);
    mk_mrepair_opts o=mk_mrepair_defaults(); o.max_loop=5;
    memset(&r,0x41,sizeof r); unsigned char sentinel[sizeof r]; memcpy(sentinel,&r,sizeof r);
    rc=mk_mrepair(&m,&o,&r);
    CHECK((rc==MK_MREPAIR_HOLE || rc==MK_MREPAIR_RANGE) && equal_bytes(&m,&prior) &&
          !memcmp(&r,sentinel,sizeof r),
          "a six-vertex rim over its work limit preserves the input and the previous report");
    write_shape("repair_concave_before",&m);
    rc=mk_mrepair(&m,NULL,&r);
    CHECK(!rc && closed_as(&m,1,0) && r.holes==1 && r.fill_faces==4 && m.nv==prior.nv &&
          !memcmp(m.V,prior.V,3*(size_t)m.nv*sizeof(double)) && fabs(tm_volume(m.V,m.T,m.nt)-5)<1e-12,
          "a concave L-shaped rim keeps its corners and its five-unit enclosed volume");
    write_shape("repair_concave",&m); mk_gmesh_free(&prior); mk_gmesh_free(&m);
}

static void hollow_rows(void)
{
    mk_mrepair_report r={0};
    tm_mesh g={0};
    tm_box(&g,(double[]){0,0,0},(double[]){4,4,4},1);
    tm_box(&g,(double[]){1,1,1},(double[]){2,2,2},1);
    for (int f=12;f<24;f++) flip(g.T+3*f);
    mk_gmesh m=take_mesh(&g), prior=saved(&m);
    double *v=m.V; int *t=m.T;
    int rc=mk_mrepair(&m,NULL,&r);
    CHECK(!rc && m.V==v && m.T==t && equal_bytes(&m,&prior) && r.flipped==0,
          "a sound hollow solid retains the inward-facing cavity and all original bytes");
    for (int f=12;f<24;f++) flip(m.T+3*f);
    write_shape("repair_hollow_before",&m);
    rc=mk_mrepair(&m,NULL,&r);
    CHECK(!rc && closed_as(&m,2,0) && equal_bytes(&m,&prior) && r.flipped==12 &&
          fabs(tm_volume(m.V,m.T,m.nt)-56)<1e-12,
          "a backward cavity faces the void and encloses the outer volume less the inner volume");
    write_shape("repair_hollow",&m);
    mk_gmesh_free(&prior); mk_gmesh_free(&m);
}

/* The warped quadrilateral ABCD has area 2 on diagonal AC and sqrt(5) on BD.
   A pyramid leaves both diagonals available. With ABC and ACD already in the
   mesh, the same rim can close only on BD. */
static void mrepair_cap_rows(void)
{
    const double v[5][3] = {{0,0,0},{1,0,0},{1,1,0},{0,1,2},{0.5,0.5,-1}};
    const mk_mrepair_opts opts = mk_mrepair_defaults();
    for (int kind = 0; kind < 3; kind++) {
        tm_mesh input = {0};
        const int nv = 5-kind;
        for (int i = 0; i < nv; i++) tm_vert(&input, v[i][0], v[i][1], v[i][2]);
        if (kind == 0) for (int i = 0; i < 4; i++) tm_tri(&input, (i+1)%4, i, 4);
        else {
            tm_tri(&input, 0,1,2);
            if (kind == 1) tm_tri(&input, 0,2,3);
        }
        mk_gmesh m = take_mesh(&input);
        const int old_nt = m.nt;
        double *old_v = m.V;
        int *old_t = m.T;
        mk_mrepair_report report = {0};
        if (kind == 0) write_shape("repair_warped_before", &m);
        const int rc = mk_mrepair_fill(&m, &opts, &report);
        if (kind == 0 && !rc) write_shape("repair_warped", &m);
        if (kind < 2) {
            const int u = kind, w = kind+2;
            int uses = 0;
            for (int t = old_nt; t < m.nt; t++) for (int j = 0; j < 3; j++) {
                const int x = m.T[3*t+j], y = m.T[3*t+(j+1)%3];
                uses += (x == u && y == w) || (x == w && y == u);
            }
            const int ok = !rc && m.nt == old_nt+2 && report.holes == 1 && report.fill_faces == 2 && uses == 2;
            if (kind == 0) { CHECK(ok, "warped rim uses the diagonal of minimum area"); }
            else { CHECK(ok, "a rim diagonal already used by two faces stays out of the patch"); }
        } else {
            CHECK(rc == MK_MREPAIR_HOLE && m.V == old_v && m.T == old_t && m.nt == 1,
                  "a single triangle refuses its own back-to-back duplicate as a cap");
        }
        mk_gmesh_free(&m);
    }
    tm_mesh input = {0};
    const int corner[4][2] = {{0,0},{3,0},{3,3},{0,3}};
    for (int i = 0; i < 4; i++) {
        const int j = (i+1)%4;
        for (int k = 0; k < 3; k++)
            tm_vert(&input, ((3-k)*corner[i][0]+k*corner[j][0])/3.0,
                    ((3-k)*corner[i][1]+k*corner[j][1])/3.0, 0);
    }
    tm_vert(&input,1.5,1.5,-1);
    for (int i = 0; i < 12; i++) tm_tri(&input,(i+1)%12,i,12);
    mk_gmesh m = take_mesh(&input);
    mk_mrepair_report report = {0};
    const int rc = mk_mrepair_fill(&m,&opts,&report);
    CHECK(!rc && m.nv == 13 && m.nt == 22 && report.fill_faces == 10 && closed_as(&m,1,0),
          "a square cap retains all twelve rim vertices along its four straight sides");
    mk_gmesh_free(&m);
}
static mk_gmesh boxes(int kind,int distant)
{
    tm_mesh g={0};
    if (distant) add_tetra(&g,9,0,0);
    tm_box(&g,(double[]){0,0,0},(double[]){2,2,2},1);
    int first=g.nv;
    tm_box(&g,(double[]){1,kind==1?0:0.5,kind==1?0:0.75},(double[]){2,2,2},1);
    if (kind==2)
        for (int i=first;i<g.nv;i++) g.V[3*i]+=0.3*(g.V[3*i+1]-0.5);
    mk_gmesh m=take_mesh(&g);
    m.keep=malloc((size_t)m.nv);
    for (int i=0;i<m.nv;i++) m.keep[i]=(unsigned char)(11+i);
    return m;
}
/* Bidirectional vertex samples against every triangle, no spatial index. */
static double sampled_move(const mk_gmesh *a,const mk_gmesh *b)
{
    double largest=0;
    for (int side=0;side<2;side++) {
        for (int i=0;i<a->nv;i++) {
            double best=DBL_MAX;
            for (int f=0;f<b->nt;f++) {
                const int *t=b->T+3*(size_t)f;
                double w[3],q[3];
                double d2=mk_closest_pt_tri(a->V+3*(size_t)i,b->V+3*(size_t)t[0],
                            b->V+3*(size_t)t[1],b->V+3*(size_t)t[2],w,q);
                best=fmin(best,d2);
            }
            largest=fmax(largest,sqrt(best));
        }
        const mk_gmesh *swap=a; a=b; b=swap;
    }
    return largest;
}
static void crossing_rows(void)
{
    mk_mrepair_report r={0};
    mk_mrepair_opts o=mk_mrepair_defaults();
    o.allow_field=0;
    mk_gmesh m=boxes(0,1),prior=saved(&m);
    write_shape("repair_boxes_before",&m);
    int rc=mk_mrepair(&m,&o,&r);
    int held=!rc && m.keep && !memcmp(m.V,prior.V,12*sizeof(double)) &&
             !memcmp(m.T,prior.T,12*sizeof(int)) && !memcmp(m.keep,prior.keep,4);
    CHECK(!rc && r.crossings>0 && r.exact_regions==1 && !r.field_regions && held &&
          closed_as(&m,2,0) && fabs(tm_volume(m.V,m.T,m.nt)-(14.125+1.0/6))<1e-12,
          "crossing boxes give the exact union volume and preserve a separate marked tetrahedron");
    write_shape("repair_boxes",&m); mk_gmesh_free(&prior); mk_gmesh_free(&m);
    m=boxes(1,0);
    write_shape("repair_coplanar_before",&m);
    rc=mk_mrepair_crossings(&m,&o,&r);
    CHECK(!rc && r.crossings>0 && r.exact_regions==1 && !r.field_regions &&
          closed_as(&m,1,0) && fabs(tm_volume(m.V,m.T,m.nt)-12)<1e-12,
          "overlapping coplanar box faces leave one outward boundary");
    write_shape("repair_coplanar",&m); mk_gmesh_free(&m);

    tm_mesh t={0};
    tm_box(&t,(double[]){0,0,0},(double[]){1,1,1},1);
    tm_box(&t,(double[]){1,0,0},(double[]){1,1,1},1);
    m=take_mesh(&t);
    write_shape("repair_shared_face_before",&m);
    rc=mk_mrepair(&m,&o,&r);
    CHECK(!rc && r.crossings>0 && r.exact_regions==1 && closed_as(&m,1,0) &&
          fabs(tm_volume(m.V,m.T,m.nt)-2)<1e-12,
          "two coincident square faces dissolve into the outer boundary of adjoining boxes");
    write_shape("repair_shared_face",&m); mk_gmesh_free(&m);

    tm_box(&t,(double[]){0,0,0},(double[]){2,2,2},2);
    tm_box(&t,(double[]){1,1,1},(double[]){2,2,2},2);
    m=take_mesh(&t);
    write_shape("repair_edge_cross_before",&m);
    rc=mk_mrepair_crossings(&m,&o,&r);
    CHECK(!rc && r.crossings>0 && r.exact_regions==1 && closed_as(&m,1,0) &&
          fabs(tm_volume(m.V,m.T,m.nt)-15)<1e-12,
          "a crossing along existing edges of both meshes gives the fifteen-unit box union");
    write_shape("repair_edge_cross",&m); mk_gmesh_free(&m);

    add_tetra(&t,0,0,0); add_tetra(&t,0.25,0.25,0.25);
    m=take_mesh(&t);
    write_shape("repair_tetra_union_before",&m);
    rc=mk_mrepair(&m,&o,&r);
    CHECK(!rc && r.exact_regions==1 && !r.field_regions && closed_as(&m,1,0) &&
          fabs(tm_volume(m.V,m.T,m.nt)-(2.0-0.015625)/6)<1e-12,
          "two oblique tetrahedra meet at representable cuts and give the exact union volume");
    write_shape("repair_tetra_union",&m); mk_gmesh_free(&m);

    add_tetra(&t,0,0,0); add_tetra(&t,-0.125,-0.125,-0.125);
    for (int v=4;v<8;v++) {
        t.V[3*v+1]=-0.125+0.5*(t.V[3*v+1]+0.125);
        t.V[3*v+2]=-0.125+1.5*(t.V[3*v+2]+0.125);
    }
    m=take_mesh(&t); prior=saved(&m);
    rc=mk_mrepair_crossings(&m,&o,&r);
    CHECK(rc==MK_MREPAIR_CROSSING && equal_bytes(&m,&prior),
          "a required cut at x=13/24 cannot be returned as an exact binary vertex");
    mk_gmesh_free(&m); mk_gmesh_free(&prior);

    m=boxes(2,0); prior=saved(&m);
    write_shape("repair_field_before",&m);
    memset(&r,0x61,sizeof r); unsigned char sentinel[sizeof r]; memcpy(sentinel,&r,sizeof r);
    rc=mk_mrepair(&m,&o,&r);
    CHECK(rc==MK_MREPAIR_CROSSING && equal_bytes(&m,&prior) && !memcmp(sentinel,&r,sizeof r),
          "an uncertified oblique cut with field repair disabled preserves the original");
    o.allow_field=1; o.field_h=0.3; o.max_nodes=8;
    rc=mk_mrepair(&m,&o,&r);
    CHECK(rc==MK_MREPAIR_RANGE && equal_bytes(&m,&prior) && !memcmp(sentinel,&r,sizeof r),
          "a local field over its node budget refuses without replacing either output");
    o.max_nodes=mk_mrepair_defaults().max_nodes;
    rc=mk_mrepair(&m,&o,&r);
    int unmarked=m.keep!=NULL;
    for (int i=0;i<m.nv;i++) unmarked&=m.keep && !m.keep[i];
    double vol=tm_volume(m.V,m.T,m.nt);
    CHECK(!rc && r.field_regions==1 && !r.exact_regions && r.crossings>0 && unmarked &&
          r.field_spacing==o.field_h && closed_as(&m,1,0) && vol>12 && vol<16,
          "the reported field rebuild of an oblique union encloses both solids and clears new marks");
    double ref=rc ? -1 : sampled_move(&prior,&m);
    CHECK(!rc && r.field_move>0 && fabs(ref-r.field_move)<1e-10,
          "the reported rebuild distance agrees with both brute-force vertex-to-surface samples");
    write_shape("repair_field",&m); mk_gmesh_free(&m); mk_gmesh_free(&prior);

    tm_box(&t,(double[]){0,0,0},(double[]){2,2,2},2);
    for (int i=0;i<t.nv;i++)
        if (t.V[3*i]==2 && t.V[3*i+1]==1 && t.V[3*i+2]==1) {
            t.V[3*i]=-0.6; t.V[3*i+1]=1.04; t.V[3*i+2]=1.02;
        }
    m=take_mesh(&t); write_shape("repair_fold_before",&m);
    rc=mk_mrepair(&m,&o,&r);
    vol=tm_volume(m.V,m.T,m.nt);
    double bore=mk_winding_number(m.V,m.T,m.nt,(double[]){0.5,1.03,1.02});
    double wall=mk_winding_number(m.V,m.T,m.nt,(double[]){0.5,0.25,0.25});
    CHECK(!rc && r.field_regions==1 && r.crossings>0 && closed_as(&m,1,1) && vol>2 && vol<8 &&
          fabs(bore)<0.25 && wall>0.75,
          "a fold pushed through the opposite wall leaves one open passage and no crossing faces");
    write_shape("repair_fold",&m); mk_gmesh_free(&m);
}
static void refusal_rows(void)
{
    tm_mesh g={0}; add_tetra(&g,0,0,0);
    mk_gmesh m=take_mesh(&g),prior=saved(&m);
    mk_mrepair_opts o=mk_mrepair_defaults();
    o.weld=-0.1;
    mk_mrepair_report r,old;
    memset(&old,0x5c,sizeof old); memcpy(&r,&old,sizeof r);
    int rc=mk_mrepair(&m,&o,&r),badopts=rc==MK_MREPAIR_INVALID;
    m.T[0]=m.nv;
    rc=mk_mrepair(&m,NULL,&r);
    int badindex=rc==MK_MREPAIR_INVALID && m.T[0]==m.nv;
    m.T[0]=prior.T[0]; m.V[0]=NAN;
    rc=mk_mrepair(&m,NULL,&r);
    int badcoord=rc==MK_MREPAIR_INVALID && isnan(m.V[0]);
    m.V[0]=prior.V[0];
    fail_after=1;
    rc=mk_mrepair(&m,NULL,&r);
    fail_after=-1;
    CHECK(badopts && badindex && badcoord && rc==MK_MREPAIR_MEMORY &&
          !memcmp(&r,&old,sizeof r) && equal_bytes(&m,&prior),
          "bad options, coordinates, indices and failed allocation preserve mesh and report");
    double corners[36]={0};
    rc=mk_mrepair_soup(corners,4,NULL,&m,&r);
    CHECK(rc==MK_MREPAIR_TOPOLOGY && equal_bytes(&m,&prior) && !memcmp(&r,&old,sizeof r),
          "an empty repaired soup preserves a previously owned output mesh");
    for (int i=0;i<3*m.nv;i++) m.V[i]=scalbn(m.V[i],-520);
    rc=mk_mrepair(&m,NULL,&r);
    CHECK(rc==MK_MREPAIR_RANGE && !memcmp(&r,&old,sizeof r) && m.nv==4 && m.V[3]==0x1p-520,
          "coordinates outside the certified predicate range refuse before any repair");
    mk_gmesh_free(&prior); mk_gmesh_free(&m);
}
static void soup_seam_rows(void)
{
    mk_mrepair_opts o=mk_mrepair_defaults(); o.allow_field=0;
    for (int meet=0;meet<2;meet++) {
        tm_mesh g={0};
        add_tetra(&g,9,0,0);
        int n=meet?1:2;
        tm_box(&g,(double[]){0,0,0},(double[]){2,2,2},n);
        tm_box(&g,(double[]){meet?2:1,meet?0:1,meet?0:1},(double[]){2,2,2},n);
        double *raw=malloc(9*(size_t)g.nt*sizeof *raw);
        for (int i=0;i<3*g.nt;i++) memcpy(raw+3*(size_t)i,g.V+3*(size_t)g.T[i],3*sizeof(double));
        mk_gmesh m={0};
        mk_mrepair_report r={0};
        int rc=mk_mrepair_soup(raw,g.nt,&o,&m,&r);
        int held=!rc && m.nt>=4;
        for (int i=0;held && i<12;i++)
            held=!memcmp(m.V+3*(size_t)m.T[i],raw+3*(size_t)i,3*sizeof(double));
        int ok=held && r.seam_edges>0 && r.exact_regions==1 && r.field_regions==0 &&
               closed_as(&m,2,0) && fabs(tm_volume(m.V,m.T,m.nt)-(1.0/6+(meet?16:15)))<1e-12;
        if (meet) {
            CHECK(ok,"unindexed boxes sharing a whole face retain their sixteen-unit exterior and distant shell");
            if (!rc) write_shape("repair_soup_adjacent",&m);
        } else {
            CHECK(ok,"unindexed boxes crossing along tessellated edges retain their fifteen-unit union and distant shell");
            if (!rc) write_shape("repair_soup_seam",&m);
        }
        free(raw); tm_free(&g); mk_gmesh_free(&m);
    }
    tm_mesh g={0};
    tm_box(&g,(double[]){0,0,0},(double[]){2,2,2},2);
    tm_box(&g,(double[]){2,2,0},(double[]){2,2,2},2);
    mk_gmesh m=take_mesh(&g),initial=saved(&m);
    mk_mrepair_report r={0};
    int rc=mk_mrepair_weld(&m,&o,&r);
    mk_gmesh part=saved(&m);
    int split_ok=!rc && mk_mrepair_split(&part,&o,&r)==0 && r.split_edges==2 &&
                 r.split_vertices==3 && closed_as(&part,2,0);
    rc=mk_mrepair(&m,&o,&r);
    int same=!rc && m.nt==initial.nt && m.nv==initial.nv;
    for (int i=0;same && i<3*m.nt;i++)
        same=!memcmp(m.V+3*(size_t)m.T[i],initial.V+3*(size_t)initial.T[i],3*sizeof(double));
    CHECK(split_ok && same && closed_as(&m,2,0) && r.split_edges==2 && r.split_vertices==3 &&
          !r.holes && !r.seam_edges && !r.exact_regions && !r.field_regions,
          "two tangent edge segments split into the original two closed boxes without moving any corner");
    if (!rc) write_shape("repair_tangent_edge",&m);
    mk_gmesh_free(&m); mk_gmesh_free(&part); mk_gmesh_free(&initial);
}
static void repeat_rows(void)
{
    mk_gmesh a=boxes(2,1),b=saved(&a);
    mk_mrepair_opts o=mk_mrepair_defaults(); o.field_h=0.35;
    mk_mrepair_report ra,rb;
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
    int first=mk_mrepair(&a,&o,&ra);
#ifdef _OPENMP
    omp_set_num_threads(4);
#endif
    int second=mk_mrepair(&b,&o,&rb);
    int stable=!first && !second && equal_bytes(&a,&b);
    mk_mrepair_report again={0};
    if (stable) stable=mk_mrepair(&a,&o,&again)==0 && !again.crossings &&
                       !again.field_regions && equal_bytes(&a,&b);
    CHECK(stable && ra.field_regions==1 &&
          !memcmp(&ra,&rb,sizeof ra),"repeat calls give identical mesh, marks and report at each thread count");
    mk_gmesh_free(&a); mk_gmesh_free(&b);
}

int main(int argc,char **argv)
{
    tm_dir=argc>1?argv[1]:NULL;
#ifdef _OPENMP
    omp_set_dynamic(0); omp_set_num_threads(2);
#endif
    cleanup_rows(); topology_rows(); hollow_rows(); mrepair_cap_rows(); crossing_rows();
    refusal_rows(); soup_seam_rows(); repeat_rows();
    return wrong;
}
