/* Reconstruct every triangle edge on a common integer lattice. Compare boundary lengths to
   source segments, triangle areas to the signed ring area, and adjacent lifted determinants
   to the exact empty-circle inequality. The fixture bounds keep these products in 128 bits. */
#include "../include/mk_poly2_mesh.h"
#include <inttypes.h>
#include <stdio.h>

__extension__ typedef __int128 mesh_i128;
typedef struct { int64_t x,y; } gp;
typedef struct { size_t lo,hi,a,b,c; } side;
typedef struct { int invalid,cover,boundary,circle,outside,too_long; int64_t area_error; size_t interior,perimeter; } audit;
static int failures;

static void row(const char *name, int64_t value, int64_t want)
{
    printf("%s constrained mesh %s measured=%" PRId64 " expected=%" PRId64 "\n",value==want?"PASS":"FAIL",name,value,want);
    failures+=value!=want;
}

static int64_t gcd64(int64_t a, int64_t b)
{
    while (b) { int64_t t=a%b; a=b; b=t; }
    return a;
}

static mesh_i128 cross(gp a, gp b, gp c)
{
    return ((mesh_i128)b.x-a.x)*((mesh_i128)c.y-a.y)-((mesh_i128)b.y-a.y)*((mesh_i128)c.x-a.x);
}

static mesh_i128 circle(gp a, gp b, gp c, gp d)
{
    mesh_i128 x[3]={(mesh_i128)a.x-d.x,(mesh_i128)b.x-d.x,(mesh_i128)c.x-d.x};
    mesh_i128 y[3]={(mesh_i128)a.y-d.y,(mesh_i128)b.y-d.y,(mesh_i128)c.y-d.y};
    return (x[0]*x[0]+y[0]*y[0])*(x[1]*y[2]-y[1]*x[2])+
           (x[1]*x[1]+y[1]*y[1])*(x[2]*y[0]-y[2]*x[0])+
           (x[2]*x[2]+y[2]*y[2])*(x[0]*y[1]-y[0]*x[1]);
}

static int sidecmp(const void *a, const void *b)
{
    const side *x=a,*y=b;
    if (x->lo!=y->lo) return x->lo<y->lo ? -1:1;
    return (x->hi>y->hi)-(x->hi<y->hi);
}

static int between(gp q, gp a, gp b)
{
    return !cross(a,b,q) && q.x>= (a.x<b.x?a.x:b.x) && q.x<=(a.x>b.x?a.x:b.x) &&
           q.y>=(a.y<b.y?a.y:b.y) && q.y<=(a.y>b.y?a.y:b.y);
}

/* The centroid is (sum.x/3,sum.y/3). Compare crossings without division. */
static int inside3(gp sum, const gp *p, const size_t *end, size_t nr)
{
    int parity=0;
    size_t start=0;
    for (size_t r=0;r<nr;++r) {
        for (size_t i=start;i<end[r];++i) {
            gp a=p[i],b=p[i+1==end[r]?start:i+1];
            a.x*=3; a.y*=3; b.x*=3; b.y*=3;
            if ((a.y>sum.y)!=(b.y>sum.y) && ((cross(a,b,sum)>0)==(b.y>a.y))) parity^=1;
        }
        start=end[r];
    }
    return parity;
}

static int small(mk_poly2_z z, int64_t *out)
{
    if (!mk_p2_ok(z) || mk_p2_bits(z)>59) return 0;
    uint64_t x=z.n ? z.d[0] : 0;
    if (mk_p2_len(z)>1) x|=(uint64_t)z.d[1]<<32;
    *out=z.n<0 ? -(int64_t)x : (int64_t)x;
    return 1;
}

static audit examine(const mk_poly2_mesh *m, const gp *source, const size_t *end, size_t nr,
                     gp origin, int64_t source_den, int64_t source_area2, int64_t max_num,
                     int64_t max_den)
{
    audit r={0};
    size_t ns=nr?end[nr-1]:0;
    int64_t den=source_den;
    gp *p=calloc(m->n ? m->n:1,sizeof(*p)), *input=calloc(ns?ns:1,sizeof(*input));
    side *s=calloc(m->nt?3*m->nt:1,sizeof(*s));
    int64_t *covered=calloc(ns?ns:1,sizeof(*covered));
    if (!p || !input || !s || !covered) { r.invalid=1; goto end; }
    for (size_t i=0;i<m->n;++i) {
        int64_t d;
        if (!small(m->p[i].w,&d) || d<=0 || d>1000000) { r.invalid=1; goto end; }
        den=den/gcd64(den,d)*d;
        if (den>1000000) { r.invalid=1; goto end; }
    }
    for (size_t i=0;i<m->n;++i) {
        mk_poly2_q q=m->p[i];
        int64_t x,y,d;
        if (!small(q.w,&d) || !small(mk_p2_sub(q.x,mk_p2_mul(q.w,mk_p2_i(origin.x))),&x) ||
            !small(mk_p2_sub(q.y,mk_p2_mul(q.w,mk_p2_i(origin.y))),&y)) { r.invalid=1; goto end; }
        p[i]=(gp){x*(den/d),y*(den/d)};
        if (llabs(p[i].x)>1000000 || llabs(p[i].y)>1000000) { r.invalid=1; goto end; }
    }
    int64_t unit=den/source_den;
    for (size_t i=0;i<ns;++i) input[i]=(gp){source[i].x*unit,source[i].y*unit};
    mesh_i128 area2=0;
    for (size_t t=0;t<m->nt;++t) {
        const size_t *v=m->tri[t];
        if (v[0]>=m->n || v[1]>=m->n || v[2]>=m->n) { r.invalid=1; goto end; }
        gp a=p[v[0]],b=p[v[1]],c=p[v[2]];
        mesh_i128 d=cross(a,b,c); r.cover+=d<=0; area2+=d;
        r.outside+=!inside3((gp){a.x+b.x+c.x,a.y+b.y+c.y},input,end,nr);
        for (int k=0;k<3;++k) {
            size_t x=v[k],y=v[(k+1)%3];
            s[3*t+(size_t)k]=(side){x<y?x:y,x<y?y:x,x,y,v[(k+2)%3]};
        }
    }
    r.area_error=(int64_t)(area2-(mesh_i128)source_area2*unit*unit);
    qsort(s,3*m->nt,sizeof(*s),sidecmp);
    for (size_t i=0;i<3*m->nt;) {
        size_t j=i+1;
        while (j<3*m->nt && s[j].lo==s[i].lo && s[j].hi==s[i].hi) ++j;
        gp a=p[s[i].a],b=p[s[i].b];
        if (max_num>0) {
            mesh_i128 dx=a.x-b.x,dy=a.y-b.y;
            r.too_long+=(dx*dx+dy*dy)*max_den*max_den > (mesh_i128)max_num*max_num*den*den;
        }
        if (j-i==2) {
            ++r.interior;
            r.cover+=s[i].a!=s[i+1].b || s[i].b!=s[i+1].a;
            r.circle+=circle(a,b,p[s[i].c],p[s[i+1].c])>0;
        } else if (j-i==1) {
            ++r.perimeter;
            int matches=0; size_t start=0;
            for (size_t h=0;h<nr;++h) {
                for (size_t k=start;k<end[h];++k) {
                    gp u=input[k],v=input[k+1==end[h]?start:k+1];
                    if (between(a,u,v) && between(b,u,v)) {
                        covered[k]+=u.x!=v.x?llabs(a.x-b.x):llabs(a.y-b.y); ++matches;
                    }
                }
                start=end[h];
            }
            r.boundary+=matches!=1;
        } else ++r.cover;
        i=j;
    }
    size_t start=0;
    for (size_t h=0;h<nr;++h) {
        for (size_t k=start;k<end[h];++k) {
            gp a=input[k],b=input[k+1==end[h]?start:k+1];
            r.boundary+=covered[k]!=(a.x!=b.x?llabs(a.x-b.x):llabs(a.y-b.y));
        }
        start=end[h];
    }
 end:
    free(p);free(input);free(s);free(covered);
    return r;
}

static int count_errors(audit a)
{
    return a.invalid+a.cover+a.circle+a.boundary+a.outside+a.too_long+(a.area_error!=0);
}

static int integer_mesh(const gp *p, const size_t *end, size_t nr, gp origin,
                        double limit, mk_poly2_mesh *mesh)
{
    size_t n=nr?end[nr-1]:0;
    mk_poly2_i *src=malloc((n?n:1)*sizeof(*src));
    if (!src) return -1;
    for (size_t i=0;i<n;++i) src[i]=(mk_poly2_i){p[i].x+origin.x,p[i].y+origin.y};
    int rc=mk_poly2_triangulate((mk_poly2_set){src,n,end,nr},limit,mesh);
    free(src); return rc;
}

static int64_t signed2(const gp *p, size_t n)
{
    int64_t a=0;
    for (size_t k=0;k<n;++k) { size_t j=(k+1)%n; a+=p[k].x*p[j].y-p[j].x*p[k].y; }
    return a;
}

static void polygon_fixtures(void)
{
    const gp p[]={{0,0},{14,0},{14,10},{10,10},{10,12},{0,12},
                  {1,1},{6,1},{6,8},{1,8}, {2,2},{5,2},{5,4},{2,4},
                  {8,1},{10,1},{10,4},{8,4}};
    const size_t end[]={6,10,14,18};
    const int64_t area2=signed2(p,6)-signed2(p+6,4)+signed2(p+10,4)-signed2(p+14,4);
    mk_poly2_mesh m={0}; gp o={0,0};
    int rc=integer_mesh(p,end,4,o,0,&m);
    audit a=examine(&m,p,end,4,o,1,area2,0,1);
    row("nested hole and island doubled-area residual",rc?INT64_MAX:a.area_error,0);
    row("nested hole and island triangle centroids outside fill",rc||a.invalid?1:a.outside,0);
    row("unrefined boundary chain failures",rc||a.invalid?1:a.boundary,0);
    row("unrefined unconstrained edges inside opposite circle",rc||a.invalid?1:a.circle,0);
    row("unrefined reversed or nonmanifold triangles",rc||a.invalid?1:a.cover,0);
    rc=integer_mesh(p,end,4,o,4,&m);
    a=examine(&m,p,end,4,o,1,area2,4,1);
    row("refined doubled-area residual",rc?INT64_MAX:a.area_error,0);
    row("refined boundary chain failures",rc||a.invalid?1:a.boundary,0);
    row("refined adjacent-circle violations",rc||a.invalid?1:a.circle,0);
    row("refined edges above four grid units",rc||a.invalid?1:a.too_long,0);
    row("refined exterior centroids or invalid faces",rc||a.invalid?1:a.cover+a.outside,0);
    const gp touch[]={{0,0},{5,0},{10,0},{10,10},{0,10},{4,10},{6,13},{2,13}};
    const size_t te[]={5,8};
    rc=integer_mesh(touch,te,2,(gp){INT64_MAX-12,INT64_MIN+5},0,&m);
    a=examine(&m,touch,te,2,(gp){INT64_MAX-12,INT64_MIN+5},1,212,0,1);
    row("translated point contact and collinear boundary defects",rc?1:count_errors(a),0);
    mk_poly2_mesh_free(&m);
}

static unsigned random_state=2317461u;
static unsigned draw(unsigned n)
{
    random_state=1664525u*random_state+1013904223u;
    return (random_state>>8)%n;
}

static void varied_polygons(void)
{
    const gp axis[]={{5,0},{3,3},{0,5},{-3,3},{-5,0},{-3,-3},{0,-5},{3,-3}};
    const size_t end[]={8,12};
    int errors=0; size_t interiors=0,bounds=0;
    mk_poly2_mesh m={0};
    for (unsigned n=0;n<128;++n) {
        gp p[12];
        for (int j=0;j<8;++j) { int64_t s=2+draw(6); p[j]=(gp){s*axis[j].x,s*axis[j].y}; }
        p[8]=(gp){-2,-1}; p[9]=(gp){3,-1}; p[10]=(gp){3,2}; p[11]=(gp){-2,2};
        int limit=n%16==0 ? 15 : 0;
        gp o={4000,-71};
        int rc=integer_mesh(p,end,2,o,(double)limit,&m);
        audit a=examine(&m,p,end,2,o,1,signed2(p,8)-30,limit,1);
        errors+=rc!=0 || count_errors(a)!=0; interiors+=a.interior; bounds+=a.perimeter;
    }
    row("128 varied holed polygons with a geometric defect",errors,0);
    printf("%s constrained mesh sampled edges interior=%zu boundary=%zu minimum_each=128\n",
           interiors>=128 && bounds>=128?"PASS":"FAIL",interiors,bounds);
    failures+=interiors<128 || bounds<128;
    mk_poly2_mesh_free(&m);
}

static int has_edge(const mk_poly2_mesh *m, size_t i, size_t j)
{
    for (size_t t=0;t<m->nt;++t) for (int k=0;k<3;++k) {
        size_t a=m->tri[t][k],b=m->tri[t][(k+1)%3];
        if ((a==i && b==j) || (a==j && b==i)) return 1;
    }
    return 0;
}

static void exact_rational(void)
{
    gp p[]={{0,0},{12,0},{12,8},{0,7}};
    mk_poly2_q q[4]; size_t end[]={4};
    for (int i=0;i<4;++i) q[i]=(mk_poly2_q){mk_p2_i(p[i].x),mk_p2_i(p[i].y),mk_p2_i(2)};
    mk_poly2_result in={q,4,end,1}; mk_poly2_mesh m={0};
    int rc=mk_poly2_triangulate_q(&in,2,&m);
    audit a=examine(&m,p,end,1,(gp){0,0},2,signed2(p,4),2,1);
    row("rational input and conforming subdivision defects",rc?1:count_errors(a),0);
    mk_poly2_z scale=mk_p2_i(1);
    for (int k=0;k<400;++k) scale=mk_p2_add(scale,scale);
    q[0]=mk_p2_qi((mk_poly2_i){0,0}); q[1]=mk_p2_qi((mk_poly2_i){1,0}); q[2]=mk_p2_qi((mk_poly2_i){1,1});
    q[3]=(mk_poly2_q){mk_p2_i(0),mk_p2_sub(scale,mk_p2_i(1)),scale};
    rc=mk_poly2_triangulate_q(&in,0,&m);
    /* Moving a square's fourth point down by 2^-400 puts it strictly inside the first three's circle. */
    row("sub-ulp circle diagonal for mixed denominators",rc || !has_edge(&m,1,3),0);
    mk_poly2_z plus=mk_p2_add(scale,mk_p2_i(1));
    q[0]=(mk_poly2_q){mk_p2_i(1),mk_p2_i(1),scale}; q[1]=(mk_poly2_q){plus,mk_p2_i(1),scale};
    q[2]=(mk_poly2_q){plus,plus,scale}; q[3]=(mk_poly2_q){mk_p2_i(1),scale,scale};
    rc=mk_poly2_triangulate_q(&in,0,&m);
    row("sub-ulp circle diagonal for common 401-bit denominator",rc || !has_edge(&m,1,3),0);
    mk_poly2_mesh_free(&m);
}

static void wide_domain(void)
{
    const mk_poly2_i p[]={{INT64_MIN,0},{INT64_MAX,0},{INT64_MAX,3},{INT64_MIN,3}};
    size_t end[]={4}; mk_poly2_mesh m={0};
    int rc=mk_poly2_triangulate((mk_poly2_set){p,4,end,1},0,&m);
    int errs=rc || m.n!=4 || m.nt!=2;
    mesh_i128 area=0;
    if (!errs) {
        for (size_t k=0;k<4;++k) {
            errs+=mk_p2_cmp(m.p[k].x,mk_p2_i(p[k].x))!=0;
            errs+=mk_p2_cmp(m.p[k].y,mk_p2_i(p[k].y))!=0 || mk_p2_cmp(m.p[k].w,mk_p2_i(1))!=0;
            errs+=!has_edge(&m,k,(k+1)%4);
        }
        for (size_t t=0;t<2;++t) {
            gp q[3];
            for (int j=0;j<3;++j) { mk_poly2_i v=p[m.tri[t][j]]; q[j]=(gp){v.x,v.y}; }
            area+=cross(q[0],q[1],q[2]);
        }
        errs+=area!=6*((mesh_i128)INT64_MAX-INT64_MIN);
    }
    row("full signed-64 span coverage and boundaries",errs,0);
    mk_poly2_mesh_free(&m);
}

static int over_wide(const mk_poly2_mesh *m, int64_t limit)
{
    int bad=0;
    for (size_t t=0;t<m->nt;++t) for (int j=0;j<3;++j) {
        mk_poly2_q a=m->p[m->tri[t][j]],b=m->p[m->tri[t][(j+1)%3]];
        int64_t ax,ay,aw,bx,by,bw;
        if (!small(a.x,&ax)||!small(a.y,&ay)||!small(a.w,&aw)||!small(b.x,&bx)||!small(b.y,&by)||!small(b.w,&bw)) return 1;
        mesh_i128 x=(mesh_i128)ax*bw-(mesh_i128)bx*aw,y=(mesh_i128)ay*bw-(mesh_i128)by*aw;
        mesh_i128 r=(mesh_i128)limit*aw*bw;
        bad+=x*x+y*y>r*r;
    }
    return bad;
}

static void edge_bounds(void)
{
    const int64_t span=INT64_C(1)<<30;
    const mk_poly2_i p[]={{0,0},{INT64_C(1)<<30,1},{0,1}};
    size_t end[]={3}; mk_poly2_set in={p,3,end,1}; mk_poly2_mesh m={0};
    int rc=mk_poly2_triangulate(in,(double)span,&m);
    row("edges above a bound rounded onto the hypotenuse",rc||!m.nt?1:over_wide(&m,span),0);
    rc=mk_poly2_triangulate(in,(double)span/2,&m);
    row("edges above bound after a rounded subdivision count",rc||!m.nt?1:over_wide(&m,span/2),0);
    mk_poly2_mesh_free(&m);
}

static void refusals(void)
{
    mk_poly2_q p[4];
    const mk_poly2_i in[]={{0,0},{2,2},{0,2},{2,0}};
    for (int j=0;j<4;++j) p[j]=mk_p2_qi(in[j]);
    size_t end[]={3}; mk_poly2_result r={p,3,end,1}; mk_poly2_mesh m={0};
    int wrong=mk_poly2_triangulate_q(&r,0,&m)!=0;
    mk_poly2_q *points=m.p; size_t (*tri)[3]=m.tri;
    r.n=4;
    wrong+=mk_poly2_triangulate_q(&r,0,&m)!=-1;
    end[0]=4;
    wrong+=mk_poly2_triangulate_q(&r,0,&m)!=-1;
    r.n=3; end[0]=3;
    wrong+=mk_poly2_triangulate_q(&r,-1,&m)!=-1;
    wrong+=mk_poly2_triangulate_q(&r,(double)NAN,&m)!=-1;
    wrong+=mk_poly2_triangulate_q(&r,(double)INFINITY,&m)!=-1;
    wrong+=mk_poly2_triangulate_q(&r,0x1p-1000,&m)!=-1;
    p[1].w.d[0]=0;
    wrong+=mk_poly2_triangulate_q(&r,0,&m)!=-1;
    wrong+=m.p!=points || m.tri!=tri || m.nt!=1;
    row("invalid input or unrepresentable size changed the result",wrong,0);
    r=(mk_poly2_result){0};
    wrong=mk_poly2_triangulate_q(&r,2,&m)!=0 || m.n || m.nt || m.p || m.tri;
    const mk_poly2_i line[]={{0,0},{0,0},{1,1},{2,2}}; end[0]=4;
    wrong+=mk_poly2_triangulate((mk_poly2_set){line,4,end,1},0,&m)!=0 || m.n || m.nt;
    row("empty or collinear input produced triangles",wrong,0);
    mk_poly2_mesh_free(&m);
}

int main(void)
{
    polygon_fixtures(); varied_polygons(); exact_rational(); wide_domain(); edge_bounds(); refusals();
    return failures;
}
