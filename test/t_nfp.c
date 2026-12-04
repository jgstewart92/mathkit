/* Compare translations with the area of the original two parts after scaling
   both to an integer lattice. In an inner fit, measure the moving part left
   outside the sheet. A separate closed-segment test distinguishes touching
   from clearance whenever this area (or the intersection area) is zero. */
#include "../include/mk_nfp.h"
#include "../include/mk_poly2_bool.h"
#include "t.h"

#define LENGTH(a) (sizeof(a) / sizeof *(a))
#define SET(p,e) ((mk_poly2_set){(p),LENGTH(p),(e),LENGTH(e)})
enum { outside=MK_POLY2_OUTSIDE, inside=MK_POLY2_INSIDE, boundary=MK_POLY2_BOUNDARY };
typedef struct { int64_t x,y,w; } location;
typedef struct { location t; int expect; } sample;
typedef struct { mk_poly2_set fixed,moving; int inner; } pair;
typedef struct { int bad; size_t tested; } count;

static const size_t n3[]={3}, n4[]={4}, n6[]={6}, n8[]={8}, two4[]={4,8};
static const mk_poly2_i fixed_box[]={{-2,3},{7,3},{7,9},{-2,9}};
static const mk_poly2_i moving_box[]={{2,1},{6,1},{6,3},{2,3}};

static mk_poly2_q rational(location t)
{
    return (mk_poly2_q){mk_p2_i(t.x),mk_p2_i(t.y),mk_p2_i(t.w)};
}

/* All fixture vertices are within 16 units of the origin. Restrict an
   unexpected returned coordinate before using it in signed 64-bit products. */
static int small(mk_poly2_q q, location *t)
{
    if (q.x.n < -1 || q.x.n > 1 || q.y.n < -1 || q.y.n > 1 ||
        q.w.n != 1 || !q.w.d[0] || q.w.d[0] > 256 ||
        q.x.d[0] > 8192 || q.y.d[0] > 8192) return 0;
    *t=(location){(int64_t)q.x.n*q.x.d[0],(int64_t)q.y.n*q.y.d[0],q.w.d[0]};
    return 1;
}

static int equal(location a, location b)
{
    return a.x*b.w == b.x*a.w && a.y*b.w == b.y*a.w;
}

static int64_t turn(mk_poly2_i a, mk_poly2_i b, mk_poly2_i c)
{
    return (b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x);
}

static int straddles(int64_t a,int64_t b)
{
    return !a || !b || (a<0)!=(b<0);
}

static int below(int64_t a, int64_t b, int64_t c, int64_t d)
{
    return a<c && a<d && b<c && b<d;
}

static int touches(mk_poly2_set f,mk_poly2_set p)
{
    size_t f0=0;
    for (size_t i=0;i<f.nr;f0=f.end[i++]) {
        for (size_t j=f0;j<f.end[i];j++) {
            mk_poly2_i a=f.p[j], b=f.p[j+1==f.end[i]?f0:j+1];
            size_t p0=0;
            for (size_t k=0;k<p.nr;p0=p.end[k++]) {
                for (size_t l=p0;l<p.end[k];l++) {
                    mk_poly2_i c=p.p[l], d=p.p[l+1==p.end[k]?p0:l+1];
                    if (below(a.x,b.x,c.x,d.x) || below(c.x,d.x,a.x,b.x) ||
                        below(a.y,b.y,c.y,d.y) || below(c.y,d.y,a.y,b.y)) continue;
                    if (straddles(turn(a,b,c),turn(a,b,d)) &&
                        straddles(turn(c,d,a),turn(c,d,b))) return 1;
                }
            }
        }
    }
    return 0;
}

static int area_class(pair shapes, location t)
{
    mk_poly2_i fixed[24],moving[24];
    mk_poly2_set a=shapes.fixed,b=shapes.moving;
    if (a.n>LENGTH(fixed) || b.n>LENGTH(moving)) return -1;
    for (size_t i=0;i<a.n;i++)
        fixed[i]=(mk_poly2_i){a.p[i].x*t.w,a.p[i].y*t.w};
    for (size_t i=0;i<b.n;i++)
        moving[i]=(mk_poly2_i){b.p[i].x*t.w+t.x,b.p[i].y*t.w+t.y};
    a.p=fixed;
    b.p=moving;
    mk_poly2_result clipped={0};
    mk_poly2_z num,den;
    int rc=mk_poly2_boolean(b,a,MK_POLY2_EVEN_ODD,
                            shapes.inner?MK_POLY2_DIFFERENCE:MK_POLY2_INTERSECTION,&clipped);
    if (!rc) rc=mk_poly2_result_area2(&clipped,&num,&den);
    mk_poly2_result_free(&clipped);
    if (rc || num.n<0 || den.n<=0) return -1;
    if (num.n) return shapes.inner?outside:inside;
    if (touches(a,b)) return boundary;
    return shapes.inner?inside:outside;
}

static void compare(pair shapes,const mk_nfp_result *map,location t,int exact,count *c)
{
    int from_area=area_class(shapes,t);
    c->tested++;
    c->bad+=from_area<0 || (exact>=0 && from_area!=exact) ||
            mk_nfp_locate(map,rational(t))!=from_area;
}

static void edge(pair shapes,const mk_nfp_result *map,mk_poly2_q a,mk_poly2_q b,count *c)
{
    location v,w;
    if (!small(a,&v) || !small(b,&w) || equal(v,w)) { c->bad++; return; }
    location mid={v.x*w.w+w.x*v.w,v.y*w.w+w.y*v.w,2*v.w*w.w};
    compare(shapes,map,v,boundary,c);
    compare(shapes,map,mid,boundary,c);
}

/* Visit every output ring edge, embedded line and isolated point. On the
   original shapes also test independently chosen points throughout the box
   and the named placements that distinguish each fixture. */
static count inspect(pair shapes,const mk_nfp_result *map,const sample *probes,size_t n)
{
    count c={0};
    const mk_poly2_result *r=&map->area;
    if ((r->n&&!r->p) || (r->nr&&!r->end) || (map->nlines&&!map->lines) ||
        (map->npoints&&!map->points)) return (count){1,0};
    size_t start=0;
    for (size_t k=0;k<r->nr;k++) {
        size_t stop=r->end[k];
        if (stop<start || stop-start<3 || stop>r->n) return (count){c.bad+1,c.tested};
        for (size_t j=start;j<stop;j++) edge(shapes,map,r->p[j],r->p[j+1==stop?start:j+1],&c);
        start=stop;
    }
    c.bad+=start!=r->n;
    for (size_t j=0;j<map->nlines;j++) {
        edge(shapes,map,map->lines[j].a,map->lines[j].b,&c);
        location end;
        if (small(map->lines[j].b,&end)) compare(shapes,map,end,boundary,&c);
        else c.bad++;
    }
    for (size_t j=0;j<map->npoints;j++) {
        location point;
        if (small(map->points[j],&point)) compare(shapes,map,point,boundary,&c);
        else c.bad++;
    }
    for (int y=-3;y<=15;y+=5)
        for (int x=-4;x<=15;x+=5) compare(shapes,map,(location){2*x+1,2*y-1,2},-1,&c);
    for (size_t j=0;j<n;j++) compare(shapes,map,probes[j].t,probes[j].expect,&c);
    return c;
}

static count build(pair shapes,mk_nfp_result *r,const sample *probes,size_t n)
{
    int rc=shapes.inner?mk_nfp_inner(shapes.fixed,shapes.moving,r):
                        mk_nfp_build(shapes.fixed,shapes.moving,r);
    return rc?(count){1,0}:inspect(shapes,r,probes,n);
}

static int area2_is(const mk_nfp_result *r,int64_t num,int64_t den)
{
    mk_poly2_z n,d;
    return !mk_poly2_result_area2(&r->area,&n,&d) &&
           !mk_p2_cmp(mk_p2_mul(n,mk_p2_i(den)),mk_p2_mul(d,mk_p2_i(num)));
}

static int has_vertex(const mk_poly2_result *r,location t)
{
    for (size_t i=0;i<r->n;i++) {
        location v;
        if (small(r->p[i],&v) && equal(v,t)) return 1;
    }
    return 0;
}

static int sole_point(const mk_nfp_result *map,int x,int y)
{
    location p;
    return !map->nlines && map->npoints==1 && small(map->points[0],&p) &&
           equal(p,(location){x,y,1});
}

/* Trace all line pieces, in either order and direction, exactly once. */
static int vertical(const mk_nfp_result *r,int x,int lo,int hi)
{
    location head={x,lo,1};
    if (!r->nlines || r->npoints) return 0;
    for (size_t k=0;k<r->nlines;k++) {
        int matches=0;
        location next=head;
        for (size_t j=0;j<r->nlines;j++) {
            location a,b;
            if (!small(r->lines[j].a,&a) || !small(r->lines[j].b,&b) ||
                a.x!=x*a.w || b.x!=x*b.w || equal(a,b)) return 0;
            if (a.y*b.w>b.y*a.w) { location tmp=a; a=b; b=tmp; }
            if (equal(a,head)) { matches++; next=b; }
        }
        if (matches!=1) return 0;
        head=next;
    }
    return equal(head,(location){x,hi,1});
}

static void row(const char *name,count c)
{
    CHECK(!c.bad,"%s, %d mismatches, %zu area/contact placements",name,c.bad,c.tested);
}

static void rectangles(void)
{
    pair shapes={SET(fixed_box,n4),SET(moving_box,n4),0};
    const sample outer[]={{{-8,0,1},boundary},{{5,8,1},boundary},{{-7,1,1},inside},
                          {{6,0,1},outside},{{1,9,1},outside}};
    mk_nfp_result r={0};
    count c=build(shapes,&r,outer,LENGTH(outer));
    c.bad+=r.area.nr!=1 || !area2_is(&r,208,1) || r.nlines || r.npoints;
    row("rectangle no-fit bounds and reflected reference",c);

    const sample inner[]={{{-4,2,1},boundary},{{1,6,1},boundary},{{-3,3,1},inside},
                          {{-5,3,1},outside},{{0,7,1},outside}};
    shapes.inner=1;
    c=build(shapes,&r,inner,LENGTH(inner));
    c.bad+=r.area.nr!=1 || !area2_is(&r,40,1) || r.nlines || r.npoints;
    row("rectangle inner-fit bounds",c);

    mk_poly2_i rotated[4];
    for (size_t j=0;j<LENGTH(rotated);j++)
        rotated[j]=(mk_poly2_i){-moving_box[j].y,moving_box[j].x};
    shapes=(pair){SET(fixed_box,n4),SET(rotated,n4),0};
    const sample turned[]={{{-1,-3,1},boundary},{{10,7,1},boundary},
                           {{8,0,1},inside},{{-2,0,1},outside}};
    c=build(shapes,&r,turned,LENGTH(turned));
    c.bad+=!area2_is(&r,220,1);
    row("caller quarter-turn about the moving origin",c);
    mk_nfp_free(&r);
}

static void interlock(void)
{
    const mk_poly2_i u[]={{0,0},{8,0},{8,8},{6,8},{6,2},{2,2},{2,8},{0,8}};
    const mk_poly2_i l[]={{0,0},{3,0},{3,1},{1,1},{1,4},{0,4}};
    pair shapes={SET(u,n8),SET(l,n6),0};
    const sample probes[]={{{2,2,1},boundary},{{5,6,2},outside},{{4,4,1},inside},
                           {{1,3,1},inside},{{2,8,1},boundary}};
    mk_nfp_result r={0};
    count c=build(shapes,&r,probes,LENGTH(probes));
    row("L interlocking with a U",c);
    mk_nfp_free(&r);
}

static void holes(void)
{
    const mk_poly2_i frame[]={{0,0},{16,0},{16,16},{0,16},
                              {2,2},{14,2},{14,14},{2,14},{7,7},{9,7},{9,9},{7,9}};
    const size_t ends[]={4,8,12};
    const mk_poly2_i moving[]={{0,0},{8,0},{8,8},{0,8},{2,2},{6,2},{6,6},{2,6}};
    pair shapes={SET(frame,ends),SET(moving,two4),0};
    const sample probes[]={{{4,4,1},outside},{{5,4,1},boundary},{{6,4,1},inside},
                           {{2,2,1},inside},{{-8,3,1},boundary}};
    mk_nfp_result r={0};
    count c=build(shapes,&r,probes,LENGTH(probes));
    row("fixed hole and island inside the moving aperture",c);
    mk_nfp_free(&r);
}

static void thin_contacts(void)
{
    const mk_poly2_i slot[]={{0,0},{12,0},{12,12},{0,12},{3,2},{7,2},{7,8},{3,8}};
    const mk_poly2_i block[]={{0,0},{4,0},{4,2},{0,2}};
    pair shapes={SET(slot,two4),SET(block,n4),0};
    const sample slide[]={{{3,2,1},boundary},{{6,7,2},boundary},{{3,6,1},boundary},
                          {{5,7,2},inside},{{7,7,2},inside},{{3,7,1},inside}};
    mk_nfp_result r={0};
    count c=build(shapes,&r,slide,LENGTH(slide));
    c.bad+=!vertical(&r,3,2,6);
    row("sliding contact trapped between overlapping placements",c);

    const mk_poly2_i keyed[]={{0,0},{12,0},{12,12},{0,12},
                              {3,3},{8,3},{8,5},{6,5},{6,8},{3,8}};
    const size_t ends[]={4,10};
    const mk_poly2_i key[]={{0,0},{5,0},{5,2},{3,2},{3,5},{0,5}};
    shapes=(pair){SET(keyed,ends),SET(key,n6),0};
    const sample jigsaw[]={{{3,3,1},boundary},{{7,6,2},inside},{{5,6,2},inside},
                           {{6,7,2},inside},{{6,5,2},inside}};
    c=build(shapes,&r,jigsaw,LENGTH(jigsaw));
    c.bad+=!sole_point(&r,3,3);

    /* A chamber open to the exterior through a stem-width neck. The key's
       stem protrudes from the chamber and past the fixed piece's left edge. */
    const mk_poly2_i chamber[]={{0,0},{12,0},{12,12},{0,12},{0,7},{3,7},
                                {3,9},{8,9},{8,3},{3,3},{3,5},{0,5}};
    const mk_poly2_i headed[]={{0,0},{5,0},{5,6},{0,6},{0,4},{-4,4},{-4,2},{0,2}};
    const size_t n12[]={12};
    shapes=(pair){SET(chamber,n12),SET(headed,n8),0};
    count d=build(shapes,&r,jigsaw,LENGTH(jigsaw));
    int isolated=0;
    for (size_t i=0;i<r.npoints;i++) {
        location v;
        if (small(r.points[i],&v) && equal(v,(location){3,3,1})) isolated++;
    }
    c.bad+=d.bad+(isolated!=1);
    c.tested+=d.tested;
    row("isolated exact fits in a keyed pocket and an open-neck jigsaw",c);
    mk_nfp_free(&r);
}

static void inner_contacts(void)
{
    const mk_poly2_i sheet[]={{3,2},{7,2},{7,8},{3,8}};
    const mk_poly2_i short_part[]={{0,0},{4,0},{4,2},{0,2}};
    const mk_poly2_i long_part[]={{0,0},{4,0},{4,6},{0,6}};
    const mk_poly2_i oversize[]={{0,0},{5,0},{5,2},{0,2}};
    pair shapes={SET(sheet,n4),SET(short_part,n4),1};
    const sample line[]={{{3,2,1},boundary},{{3,4,1},boundary},{{3,6,1},boundary},
                         {{2,4,1},outside},{{4,4,1},outside}};
    mk_nfp_result r={0};
    count c=build(shapes,&r,line,LENGTH(line));
    c.bad+=r.area.nr!=0 || !vertical(&r,3,2,6);
    const mk_poly2_i notched[]={{3,2},{7,2},{7,6},{5,6},{5,8},{7,8},{7,12},{3,12}};
    shapes.fixed=SET(notched,n8);
    const sample split[]={{{3,2,1},boundary},{{3,4,1},boundary},{{3,6,1},outside},
                          {{3,8,1},boundary},{{3,10,1},boundary},{{4,8,1},outside}};
    count d=build(shapes,&r,split,LENGTH(split));
    c.bad+=d.bad+(r.area.nr!=0 || r.nlines<2 || r.npoints!=0);
    c.tested+=d.tested;
    row("sheet just wide enough for a sliding fit with and without a notch",c);

    shapes.fixed=SET(sheet,n4);
    shapes.moving=SET(long_part,n4);
    const sample point[]={{{3,2,1},boundary},{{7,4,2},outside},{{6,5,2},outside}};
    c=build(shapes,&r,point,LENGTH(point));
    c.bad+=r.area.nr!=0 || !sole_point(&r,3,2);
    const mk_poly2_i cutout[]={{3,2},{7,2},{7,8},{3,8},{4,4},{5,4},{5,6},{4,6}};
    shapes.fixed=SET(cutout,two4);
    const sample blocked[]={{{3,2,1},outside}};
    d=build(shapes,&r,blocked,LENGTH(blocked));
    c.bad+=d.bad+(r.area.nr!=0 || r.nlines!=0 || r.npoints!=0);
    c.tested+=d.tested;
    row("equal bounds enclosing an exact fit or a blocked placement",c);

    shapes.fixed=SET(sheet,n4);
    shapes.moving=SET(oversize,n4);
    const sample none[]={{{3,2,1},outside},{{2,4,1},outside}};
    c=build(shapes,&r,none,LENGTH(none));
    c.bad+=r.area.nr!=0 || r.nlines || r.npoints;
    row("part wider than its sheet",c);
    mk_nfp_free(&r);
}

static void holed_sheet(void)
{
    const mk_poly2_i sheet[]={{0,0},{14,0},{14,14},{8,14},{8,10},{0,10},
                              {4,4},{6,4},{6,6},{4,6}};
    const size_t ends[]={6,10};
    const mk_poly2_i part[]={{0,0},{6,0},{6,6},{0,6},{1,1},{5,1},{5,5},{1,5}};
    pair shapes={SET(sheet,ends),SET(part,two4),1};
    const sample probes[]={{{2,2,1},inside},{{1,2,1},boundary},{{0,2,1},outside},
                           {{1,7,1},outside},{{8,8,1},boundary}};
    mk_nfp_result r={0};
    count c=build(shapes,&r,probes,LENGTH(probes));
    row("concave sheet with a hole surrounded by the moving part",c);
    mk_nfp_free(&r);
}

/* A sheet given as a slanted outline with even-odd triangles removed. The
   outline runs outside the filled region's bounding rectangle and crosses
   its lower edge at (-0.5,4). The map must equal the plain outline's. */
static void outlined_sheet(void)
{
    const mk_poly2_i rings[]={{10,10},{1,1},{-5,13},{4,22},{7,7},{4,13},{10,10},
                              {7,16},{4,13},{10,10},{4,13},{7,7},{4,4},{4,13},{1,10},{4,4},
                              {-2,7},{1,1},{4,4},{1,19},{4,13},{1,10},{1,19},{-2,16},{1,10},
                              {-2,16},{1,10},{-5,13}};
    const size_t ends[]={4,7,10,13,16,19,22,25,28};
    const mk_poly2_i plain[]={{-5,13},{-2,7},{4,4},{1,10},{1,19},{4,13},{7,16},{4,22}};
    const mk_poly2_i part[]={{-20,-14},{-17,-11},{-20,-5},{-23,-8}};
    mk_nfp_result r={0}, s={0};
    int made=!mk_nfp_inner(SET(rings,ends),SET(part,n4),&r) &&
             !mk_nfp_inner(SET(plain,two4),SET(part,n4),&s);
    count c={!made,0};
    for (int x=34;made && x<=50;x++)
        for (int y=34;y<=56;y++) {
            mk_poly2_q t=rational((location){x,y,2});
            c.bad+=mk_nfp_locate(&r,t)!=mk_nfp_locate(&s,t);
            c.tested++;
        }
    row("sheet outline crossing its bounding rectangle off the grid",c);
    mk_nfp_free(&r);
    mk_nfp_free(&s);
}

static void rational_edges(void)
{
    const mk_poly2_i tri[]={{2,2},{10,2},{4,8}};
    const mk_poly2_i framed[]={{0,0},{14,0},{14,14},{0,14},{2,2},{10,2},{4,8}};
    const size_t ends[]={4,7};
    const mk_poly2_i block[]={{0,0},{2,0},{2,1},{0,1}};
    pair shapes={SET(tri,n3),SET(block,n4),1};
    const sample all[]={{{7,6,3},boundary},{{7,11,2},boundary},{{7,2,1},boundary},
                        {{3,3,1},inside},{{3,5,1},outside}};
    mk_nfp_result r={0};
    count c=build(shapes,&r,all,LENGTH(all));
    c.bad+=r.area.nr!=1 || !has_vertex(&r.area,(location){7,6,3}) ||
           !has_vertex(&r.area,(location){7,11,2}) || !area2_is(&r,49,3);
    /* At the apex, change y by one unit in the numerator at a denominator
       of 2^401. All three placements round to the same binary64 point. */
    mk_poly2_z scale={.n=13,.d={[12]=UINT32_C(1)<<16}};
    mk_poly2_q apex={mk_p2_mul(mk_p2_i(7),scale),mk_p2_mul(mk_p2_i(11),scale),
                     mk_p2_mul(mk_p2_i(2),scale)};
    c.bad+=mk_nfp_locate(&r,apex)!=boundary;
    apex.y=mk_p2_sub(apex.y,mk_p2_i(1));
    c.bad+=mk_nfp_locate(&r,apex)!=inside;
    apex.y=mk_p2_add(apex.y,mk_p2_i(2));
    c.bad+=mk_nfp_locate(&r,apex)!=outside;
    shapes=(pair){SET(framed,ends),SET(block,n4),0};
    sample reversed[LENGTH(all)];
    for (size_t i=0;i<LENGTH(all);i++) {
        reversed[i]=all[i];
        if (all[i].expect!=boundary) reversed[i].expect=all[i].expect==inside?outside:inside;
    }
    count d=build(shapes,&r,reversed,LENGTH(reversed));
    c.bad+=d.bad+(r.area.nr!=2 || !has_vertex(&r.area,(location){7,11,2}) ||
                  !area2_is(&r,1391,3));
    c.tested+=d.tested;
    row("fractional triangular window in inner-fit and no-fit maps",c);
    mk_nfp_free(&r);
}

static void extreme(void)
{
    mk_poly2_i a[4],b[4];
    for (size_t i=0;i<4;i++) {
        a[i]=(mk_poly2_i){INT64_MAX-7+fixed_box[i].x,INT64_MIN+(fixed_box[i].y-1)};
        b[i]=(mk_poly2_i){INT64_MAX-7+moving_box[i].x,INT64_MIN+(moving_box[i].y-1)};
    }
    const sample probes[]={{{-8,0,1},boundary},{{5,8,1},boundary},{{-7,1,1},inside}};
    pair normal={SET(fixed_box,n4),SET(moving_box,n4),0};
    mk_nfp_result r={0};
    count c={1,0};
    if (!mk_nfp_build(SET(a,n4),SET(b,n4),&r)) c=inspect(normal,&r,probes,LENGTH(probes));
    c.bad+=!area2_is(&r,208,1);
    row("common translation near both signed coordinate limits",c);
    mk_nfp_free(&r);
}

static int unchanged(const mk_nfp_result *a,const mk_nfp_result *b)
{
    return a->area.p==b->area.p && a->area.end==b->area.end && a->area.n==b->area.n &&
           a->area.nr==b->area.nr && a->lines==b->lines && a->nlines==b->nlines &&
           a->points==b->points && a->npoints==b->npoints;
}

static void refusals(void)
{
    mk_nfp_result r={0};
    mk_poly2_set f=SET(fixed_box,n4),p=SET(moving_box,n4),empty={0};
    int bad=mk_nfp_build(f,p,&r)!=0;
    const mk_nfp_result saved=r;
    const mk_poly2_i remote[]={{INT64_MIN,0},{INT64_MIN+1,0},{INT64_MIN+1,1},{INT64_MIN,1}};
    const size_t wrong_stop[]={5};
    bad+=mk_nfp_build(f,SET(moving_box,wrong_stop),&r)!=-1 || !unchanged(&r,&saved);
    bad+=mk_nfp_build(f,SET(remote,n4),&r)!=-1 || !unchanged(&r,&saved);
    bad+=mk_nfp_build(SET(remote,n4),p,&r)!=-1 || !unchanged(&r,&saved);
    const mk_poly2_i bow[]={{0,0},{5,4},{0,4},{5,0}};
    bad+=mk_nfp_build(SET(bow,n4),p,&r)!=-1 || !unchanged(&r,&saved);
    bad+=mk_nfp_inner(f,empty,&r)!=-1 || !unchanged(&r,&saved) || !area2_is(&r,208,1);
    bad+=mk_nfp_locate(&r,rational((location){0,1,1}))!=inside ||
         mk_nfp_locate(&r,rational((location){0,1,0}))!=-1;
    mk_poly2_q wide=rational((location){0,1,1});
    wide.x=(mk_poly2_z){.n=16,.d={[15]=UINT32_C(1)<<20}};
    bad+=mk_nfp_locate(&r,wide)!=-1;
    bad+=mk_nfp_build(empty,p,&r)!=0 || r.area.nr!=0 || r.nlines!=0 || r.npoints!=0;
    mk_nfp_free(&r);
    bad+=r.area.p!=NULL || r.area.end!=NULL || r.lines!=NULL || r.points!=NULL;
    CHECK(!bad,"invalid and unbounded requests preserve a live result, empty no-fit clears it, %d mismatches",bad);
}

int main(void)
{
    rectangles();
    interlock();
    holes();
    thin_contacts();
    inner_contacts();
    holed_sheet();
    outlined_sheet();
    rational_edges();
    extreme();
    refusals();
    return wrong;
}
