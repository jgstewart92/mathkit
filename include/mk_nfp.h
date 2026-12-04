/* Translation maps for planar polygon sets with holes. A placement t adds t
   to every moving vertex. mk_nfp_build gives the no-fit polygon: inside means
   positive-area overlap, boundary means contact, outside means separation.
   mk_nfp_inner gives the positions of a part wholly inside a sheet: inside
   means clearance, boundary means a fit with contact, outside means no fit.
   Both use even-odd fill, independently of the orientation of each ring.

   area holds oriented rational contours, with the selected faces on the left.
   lines are closed contact segments not represented by those contours, split
   at arrangement vertices. points are the remaining isolated contacts. Use
   mk_nfp_locate to include these zero-clearance placements in a point query.
   Initialize outputs with {0}. Success (0) replaces prior contents; failure
   (-1) preserves them. Release with mk_nfp_free. Empty material has an empty
   no-fit map. The inner map of an empty moving part is unbounded and refused.

   Convex decomposition distributes over A + (-B). Each pair of open
   convex pieces contributes the interior of its convex sum. Positive winding
   counts these interiors on faces; at edges we subtract cells that only
   touch, and at candidate isolated vertices test strict membership. This
   preserves exact fits even where a regularized union covers them.
   Burke et al., Eur. J. Oper. Res. 179 (2007), pp. 28-32, 43-45,
   doi:10.1016/j.ejor.2006.03.011.
   Input material corners after simplification and each constructed lattice
   edge endpoint must fit int64_t. Intersections between those edges remain
   rational. Inputs are straight-sided; the caller supplies oriented shapes
   and applies any cutting allowance before building a map. */
#ifndef MK_NFP_H
#define MK_NFP_H

#include "mk_poly2_bool.h"
#include "mk_poly2_mesh.h"

typedef struct { mk_poly2_q a, b; } mk_nfp_segment;
typedef struct {
    mk_poly2_result area;
    mk_nfp_segment *lines;
    size_t nlines;
    mk_poly2_q *points;
    size_t npoints;
} mk_nfp_result;

static inline void mk_nfp_free(mk_nfp_result *r)
{
    if (r) {
        mk_poly2_result_free(&r->area);
        free(r->lines);
        free(r->points);
        *r = (mk_nfp_result){0};
    }
}

typedef struct { mk_poly2_i lo, hi; } mk_nfp_box_;
typedef struct { mk_poly2_i *p; size_t n; } mk_nfp_cell_;
/* A convex contour stays whole; otherwise each piece has three vertices. */
typedef struct { mk_poly2_i *p; size_t width, count; } mk_nfp_parts_;

static inline int mk_nfp_grid_(mk_poly2_q q, mk_poly2_i *p)
{
    return q.w.n == 1 && q.w.d[0] == 1 && mk_poly2_snap(q,p) == 0;
}

static inline int mk_nfp_bounds_(const mk_poly2_result *r, mk_nfp_box_ *b)
{
    for (size_t i = 0; i < r->n; i++) {
        mk_poly2_i p;
        if (!mk_nfp_grid_(r->p[i],&p)) return -1;
        if (!i || p.x < b->lo.x) b->lo.x = p.x;
        if (!i || p.y < b->lo.y) b->lo.y = p.y;
        if (!i || p.x > b->hi.x) b->hi.x = p.x;
        if (!i || p.y > b->hi.y) b->hi.y = p.y;
    }
    return 0;
}

static inline int mk_nfp_convex_(const mk_poly2_result *r)
{
    if (r->nr != 1) return 0;
    for (size_t i = 0; i < r->n; i++)
        if (mk_p2_qort(r->p[i],r->p[(i+1)%r->n],r->p[(i+2)%r->n]) < 0) return 0;
    return 1;
}

static inline int mk_nfp_decompose_(const mk_poly2_result *r, mk_nfp_parts_ *parts)
{
    if (mk_nfp_convex_(r)) {
        parts->p = mk_p2_buf_(r->n,sizeof *parts->p);
        if (!parts->p) return -1;
        for (size_t k = 0; k < r->n; k++)
            if (!mk_nfp_grid_(r->p[k],&parts->p[k])) return -1;
        parts->width = r->n;
        parts->count = 1;
        return 0;
    }
    mk_poly2_mesh m = {0};
    if (mk_poly2_triangulate_q(r,0,&m)) return -1;
    int status = -1;
    parts->p = mk_p2_buf_(m.nt,3 * sizeof *parts->p);
    if (m.nt && !parts->p) goto done;
    for (size_t i = 0; i < m.nt; i++)
        for (size_t k = 0; k < 3; k++)
            if (!mk_nfp_grid_(m.p[m.tri[i][k]],&parts->p[3*i+k])) goto done;
    parts->width = 3;
    parts->count = m.nt;
#if defined(MK_MUTATE) && MK_MUTATE == 3561
    if (parts->count > 1) parts->count--;
#endif
    status = 0;
done:
    mk_poly2_mesh_free(&m);
    return status;
}

/* Subtract before reflection so INT64_MIN itself is a valid input. */
static inline int mk_nfp_sub_(int64_t a, int64_t b, int64_t *v)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3579
    if (a == INT64_MIN || b == INT64_MIN) return -1;
#endif
    if ((b > 0 && a < INT64_MIN+b) || (b < 0 && a > INT64_MAX+b)) return -1;
    *v = a-b;
    return 0;
}

static inline int mk_nfp_difference_(mk_poly2_i a, mk_poly2_i b, mk_poly2_i *p)
{
    return mk_nfp_sub_(a.x,b.x,&p->x) || mk_nfp_sub_(a.y,b.y,&p->y);
}

/* Compare directed edges by angle from +x in [0,2*pi), without subtracting
   their integer endpoints in machine precision. */
static inline int mk_nfp_angle_(mk_poly2_i a, mk_poly2_i b, mk_poly2_i c, mk_poly2_i d)
{
    int h = b.y < a.y || (b.y == a.y && b.x < a.x);
    int k = d.y < c.y || (d.y == c.y && d.x < c.x);
    if (h != k) return h-k;
    return -mk_p2_sgn(mk_p2_cross(mk_p2_delta(b.x,a.x),mk_p2_delta(b.y,a.y),
                                  mk_p2_delta(d.x,c.x),mk_p2_delta(d.y,c.y)));
}

static inline int mk_nfp_sum_(const mk_poly2_i *a, size_t m, const mk_poly2_i *b, size_t n,
                             mk_nfp_cell_ *s)
{
    size_t i = 0, j = 0;
    for (size_t k = 1; k < m; k++)
        if (a[k].y < a[i].y || (a[k].y == a[i].y && a[k].x < a[i].x)) i = k;
    for (size_t k = 1; k < n; k++)
        if (b[k].y > b[j].y || (b[k].y == b[j].y && b[k].x > b[j].x)) j = k;
    s->n = 0;
    size_t na = m, nb = n;
    while (na || nb) {
        if (mk_nfp_difference_(a[i],b[j],&s->p[s->n])) return -1;
        s->n++;
        size_t ai = (i+1)%m, bj = (j+1)%n;
        int order = !na ? 1 : !nb ? -1 : mk_nfp_angle_(a[i],a[ai],b[bj],b[j]);
        if (order <= 0) { i = ai; na--; }
        if (order >= 0) { j = bj; nb--; }
    }
    return 0;
}

static inline void mk_nfp_corners_(mk_nfp_box_ box, mk_poly2_i corners[4])
{
    corners[0] = box.lo;
    corners[1] = (mk_poly2_i){box.hi.x,box.lo.y};
    corners[2] = box.hi;
    corners[3] = (mk_poly2_i){box.lo.x,box.hi.y};
}

static inline int mk_nfp_in_box_(mk_nfp_box_ b, mk_poly2_q p)
{
    mk_poly2_q lo = mk_p2_qi(b.lo), hi = mk_p2_qi(b.hi);
    return mk_p2_qcmp(p,lo,0) >= 0 && mk_p2_qcmp(p,hi,0) <= 0 &&
           mk_p2_qcmp(p,lo,1) >= 0 && mk_p2_qcmp(p,hi,1) <= 0;
}

static inline int mk_nfp_obstructed_(const mk_nfp_cell_ *cells, size_t n, const mk_p2_node_ *p)
{
    for (size_t i = 0; i < n; i++) {
        const mk_nfp_cell_ *c = &cells[i];
        size_t k = 0;
        for (; k < c->n; k++) {
            mk_poly2_i a = c->p[k], b = c->p[(k+1)%c->n];
            int turn = p->lattice ? mk_p2_iort(a,b,p->i) :
                       mk_p2_qort(mk_p2_qi(a),mk_p2_qi(b),p->q);
#if defined(MK_MUTATE) && MK_MUTATE == 3569
            if (turn < 0) break;
#else
            if (turn <= 0) break;
#endif
        }
        if (k == c->n) return 1;
    }
    return 0;
}

static inline int mk_nfp_face_(const mk_p2_half_ *edge, int inner)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3572
    if (!inner) return (edge->winding[0] % 2) != 0;
#endif
    return inner ? edge->winding[1] > 0 && edge->winding[0] == 0 : edge->winding[0] > 0;
}

/* In a CCW convex cell a forward edge borders the left face from within.
   Subtract all such incidences from the left face's coverage to get the
   number of cells whose interior covers the relative interior of this edge.
   g->queue temporarily holds selected indices. g->pos records whether a
   vertex meets a selected face (1) or is already on a reported edge (2). */
static inline int mk_nfp_select_(mk_p2_arr_ *g, size_t nv, size_t nh, size_t npiece,
                                const mk_nfp_cell_ *cells, size_t n, int inner,
                                mk_nfp_box_ box, mk_nfp_result *out)
{
    for (size_t v = 0; v < nv; v++) g->pos[v] = 0;
    size_t boundary = 0, lines = 0, piece = 0;
    for (size_t h = 0; h < nh; h += 2) {
        mk_p2_half_ *a = &g->h[h], *b = &g->h[h+1];
        ptrdiff_t strict = a->winding[0];
        int in_box = a->winding[1] > 0 || b->winding[1] > 0;
        while (piece < npiece && g->piece[piece].lo == a->from && g->piece[piece].hi == a->to) {
            mk_p2_piece_ p = g->piece[piece++];
            if (g->s[p.segment].operand == 1) in_box = 1;
            else if (p.sign > 0) strict--;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 3567
        strict = a->winding[0];
#elif defined(MK_MUTATE) && MK_MUTATE == 3568
        strict = 0;
#elif defined(MK_MUTATE) && MK_MUTATE == 3571
        in_box = a->winding[1] > 0 || b->winding[1] > 0;
#endif
        int l = mk_nfp_face_(a,inner), r = mk_nfp_face_(b,inner);
        size_t mark = 0;
        if (l != r) {
            (l ? a : b)->keep = 1;
            boundary++;
            mark = 2;
        } else if (!strict && (inner ? in_box && !l : l)) {
            g->queue[lines++] = h;
            mark = 2;
        } else if (l) mark = 1;
        g->pos[a->from] |= mark;
        g->pos[a->to] |= mark;
    }
    if (lines && !(out->lines = mk_p2_buf_(lines,sizeof *out->lines))) return -1;
    for (size_t k = 0; k < lines; k++) {
        mk_p2_half_ e = g->h[g->queue[k]];
        out->lines[k] = (mk_nfp_segment){g->vertices[e.from]->q,g->vertices[e.to]->q};
    }
    out->nlines = lines;
    size_t points = 0;
    for (size_t v = 0; v < nv; v++) {
        const mk_p2_node_ *p = g->vertices[v];
        if (inner ? g->pos[v] != 0 || !mk_nfp_in_box_(box,p->q) : g->pos[v] != 1) continue;
        if (!mk_nfp_obstructed_(cells,n,p)) g->queue[points++] = v;
    }
    if (points && !(out->points = mk_p2_buf_(points,sizeof *out->points))) return -1;
    for (size_t k = 0; k < points; k++) out->points[k] = g->vertices[g->queue[k]]->q;
    out->npoints = points;
#if defined(MK_MUTATE) && MK_MUTATE == 3574
    for (size_t v = 0; v < nv; v++) {
        mk_poly2_i p;
        if (!mk_poly2_snap(g->vertices[v]->q,&p)) g->vertices[v]->q = mk_p2_qi(p);
    }
#endif
    return mk_p2_contours_(g,nh,nv,boundary,&out->area);
}

static inline int mk_nfp_arrangement_(const mk_nfp_cell_ *cells, size_t n, int inner,
                                     mk_nfp_box_ box, mk_nfp_result *out)
{
    if (inner && !mk_p2_ilex_(box.lo,box.hi)) {
        mk_p2_node_ p = {mk_p2_qi(box.lo),box.lo,1};
        int blocked = mk_nfp_obstructed_(cells,n,&p);
#if defined(MK_MUTATE) && MK_MUTATE == 3570
        blocked = 0;
#endif
        if (!blocked) {
            out->points = mk_p2_buf_(1,sizeof *out->points);
            if (!out->points) return -1;
            out->points[0] = p.q;
            out->npoints = 1;
        }
        return 0;
    }
    mk_p2_arr_ g = {0};
    size_t capacity = inner ? 4 : 0;
    for (size_t i = 0; i < n; i++) {
        if (cells[i].n > SIZE_MAX-capacity) return -1;
        capacity += cells[i].n;
    }
    if (!capacity) return 0;
    if (capacity > (size_t)PTRDIFF_MAX / sizeof *g.s) return -1;
    g.s = mk_p2_buf_(capacity,sizeof *g.s);
    if (!g.s) return -1;
    size_t ns = 0, nv, nh, pieces;
    for (size_t i = 0; i < n; i++) {
        mk_poly2_set ring = {cells[i].p,cells[i].n,&cells[i].n,1};
        ns += mk_p2_segments_(ring,0,g.s+ns);
    }
    if (inner) {
        mk_poly2_i corners[4];
        size_t four = 4;
        mk_nfp_corners_(box,corners);
        ns += mk_p2_segments_((mk_poly2_set){corners,4,&four,1},1,g.s+ns);
    }
    int status = mk_p2_arrange_(&g,ns,&nv,&nh,&pieces);
    if (!status) status = mk_nfp_select_(&g,nv,nh,pieces,cells,n,inner,box,out);
    mk_p2_arr_free_(g);
    return status;
}

static inline int mk_nfp_run_(mk_poly2_set fixed, mk_poly2_set moving, int inner, mk_nfp_result *out)
{
    if (!out || !mk_p2_valid(fixed) || !mk_p2_valid(moving)) return -1;
    mk_poly2_result a = {0}, b = {0};
    mk_nfp_parts_ pa = {0}, pb = {0};
    mk_nfp_cell_ *cells = NULL;
    mk_poly2_i *vertices = NULL;
    mk_nfp_result result = {0};
    mk_nfp_box_ ba = {{0,0},{0,0}}, bb = ba, domain = ba;
    size_t n = 0;
    int status = -1;
    mk_poly2_fill fill = MK_POLY2_EVEN_ODD;
#if defined(MK_MUTATE) && MK_MUTATE == 3562
    fill = MK_POLY2_NONZERO;
#endif
    if (mk_poly2_simplify(fixed,fill,&a) || mk_poly2_simplify(moving,fill,&b)) goto done;
    if (inner && !b.nr) {
#if defined(MK_MUTATE) && MK_MUTATE == 3573
        goto accept;
#else
        goto done;
#endif
    }
    if (!a.nr || !b.nr) goto accept;
    if (mk_nfp_bounds_(&a,&ba) || mk_nfp_bounds_(&b,&bb)) goto done;
    if (inner) {
#if defined(MK_MUTATE) && MK_MUTATE == 3564
        bb.hi = bb.lo;
#elif defined(MK_MUTATE) && MK_MUTATE == 3565
        bb.lo = bb.hi;
#endif
        if (mk_nfp_difference_(ba.lo,bb.lo,&domain.lo) ||
            mk_nfp_difference_(ba.hi,bb.hi,&domain.hi)) goto done;
        if (domain.lo.x > domain.hi.x || domain.lo.y > domain.hi.y) {
#if defined(MK_MUTATE) && MK_MUTATE == 3566
            goto done;
#else
            goto accept;
#endif
        }
        /* Within this domain every part point is already inside the sheet's
           bounding rectangle. Only material missing from the rectangle can
           obstruct placement. This also covers holes and disconnected sheets. */
        mk_poly2_i corners[4];
        size_t four = 4;
        mk_nfp_corners_(ba,corners);
        /* Subtract the simplified sheet, whose corners are on the grid. Input
           rings can run outside this rectangle and cross its edges between
           grid points, leaving such points on the difference's contours. */
        mk_poly2_i *grid = mk_p2_buf_(a.n ? a.n : 1,sizeof *grid);
        if (!grid) goto done;
        for (size_t i = 0; i < a.n; i++) mk_nfp_grid_(a.p[i],&grid[i]);
        mk_poly2_result rest = {0};
        int failed = mk_poly2_boolean((mk_poly2_set){corners,4,&four,1},
                                      (mk_poly2_set){grid,a.n,a.end,a.nr},
                                      MK_POLY2_EVEN_ODD,MK_POLY2_DIFFERENCE,&rest);
        free(grid);
        if (failed) goto done;
        mk_poly2_result_free(&a);
        a = rest;
#if defined(MK_MUTATE) && MK_MUTATE == 3563
        mk_poly2_result_free(&a);
#endif
    }
    if (a.nr) {
        if (mk_nfp_decompose_(&a,&pa) || mk_nfp_decompose_(&b,&pb)) goto done;
        if (!pa.count || !pb.count || pa.count > SIZE_MAX/pb.count ||
            pa.width > SIZE_MAX-pb.width) goto done;
        n = pa.count*pb.count;
        size_t width = pa.width+pb.width;
        if (n > SIZE_MAX/width) goto done;
        cells = mk_p2_buf_(n,sizeof *cells);
        vertices = mk_p2_buf_(n*width,sizeof *vertices);
        if (!cells || !vertices) goto done;
        for (size_t i = 0; i < pa.count; i++) {
            for (size_t j = 0; j < pb.count; j++) {
                size_t k = i*pb.count+j;
                cells[k].p = vertices+k*width;
                if (mk_nfp_sum_(pa.p+i*pa.width,pa.width,pb.p+j*pb.width,pb.width,&cells[k])) goto done;
            }
        }
    }
    if (mk_nfp_arrangement_(cells,n,inner,domain,&result)) goto done;
accept:
    mk_nfp_free(out);
    *out = result;
    status = 0;
done:
    if (status) mk_nfp_free(&result);
    free(pa.p); free(pb.p); free(cells); free(vertices);
    mk_poly2_result_free(&a); mk_poly2_result_free(&b);
    return status;
}

static inline int mk_nfp_build(mk_poly2_set fixed, mk_poly2_set moving, mk_nfp_result *out)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3560
    return mk_nfp_run_(moving,fixed,0,out);
#else
    return mk_nfp_run_(fixed,moving,0,out);
#endif
}

static inline int mk_nfp_inner(mk_poly2_set sheet, mk_poly2_set part, mk_nfp_result *out)
{
    return mk_nfp_run_(sheet,part,1,out);
}

static inline int mk_nfp_between_(mk_poly2_q p, mk_poly2_q a, mk_poly2_q b)
{
    for (int axis = 0; axis < 2; axis++) {
        int ca = mk_p2_qcmp(p,a,axis), cb = mk_p2_qcmp(p,b,axis);
        if ((ca > 0 && cb > 0) || (ca < 0 && cb < 0)) return 0;
    }
    return 1;
}

/* Query a produced map or a zero-initialized empty one. Each homogeneous
   query component may have up to 500 significant bits, as in mk_poly2_mesh;
   three such components and their signed determinant fit the exact scratch. */
static inline int mk_nfp_locate(const mk_nfp_result *r, mk_poly2_q p)
{
    if (!r || !mk_p2_valid_z(p.x) || !mk_p2_valid_z(p.y) || !mk_p2_valid_z(p.w) ||
        !mk_p2_mcoord_(p)) {
#if defined(MK_MUTATE) && MK_MUTATE == 3578
        return MK_POLY2_OUTSIDE;
#else
        return -1;
#endif
    }
#if !defined(MK_MUTATE) || MK_MUTATE != 3575
    for (size_t k = 0; k < r->npoints; k++)
        if (mk_p2_msame_(p,r->points[k])) return MK_POLY2_BOUNDARY;
#endif
#if !defined(MK_MUTATE) || MK_MUTATE != 3576
    for (size_t k = 0; k < r->nlines; k++) {
        mk_nfp_segment s = r->lines[k];
        if (mk_nfp_between_(p,s.a,s.b) && !mk_p2_qort(s.a,s.b,p)) return MK_POLY2_BOUNDARY;
    }
#endif
    size_t first = 0;
    int inside = 0;
    for (size_t k = 0; k < r->area.nr; k++) {
        size_t end = r->area.end[k];
        for (size_t i = first; i < end; i++) {
            mk_poly2_q a = r->area.p[i], b = r->area.p[i+1 == end ? first : i+1];
            int ay = mk_p2_qcmp(a,p,1), by = mk_p2_qcmp(b,p,1);
            if ((ay > 0 && by > 0) || (ay < 0 && by < 0)) continue;
            int turn = mk_p2_qort(a,b,p);
            if (!turn && mk_nfp_between_(p,a,b)) {
#if defined(MK_MUTATE) && MK_MUTATE == 3577
                return MK_POLY2_INSIDE;
#else
                return MK_POLY2_BOUNDARY;
#endif
            }
            if ((ay <= 0 && by > 0 && turn > 0) || (by <= 0 && ay > 0 && turn < 0))
                inside = !inside;
        }
        first = end;
    }
    return inside ? MK_POLY2_INSIDE : MK_POLY2_OUTSIDE;
}

#endif
