/* Exact boolean operations on closed rings of signed 64-bit lattice points.
   mk_poly2_boolean(a,b,fill,op,out) and mk_poly2_simplify(a,fill,out) return 0
   on success, -1 on invalid input or unavailable workspace. Initialize out to
   {0}; a successful call replaces its contents. mk_poly2_result_free releases
   the result. Ring ends are cumulative and exclusive. Closing edges are
   implicit. Repeated points, retraced edges and self-crossings are accepted.
   Output contours have the filled region on the left, with exact homogeneous
   rational coordinates. Integer clipping edges can meet off the input lattice.

   Following the split/select/join construction of Martínez, Rueda and Feito,
   "A new algorithm for computing Boolean operations on polygons" (2009),
   doi:10.1016/j.cageo.2008.08.009, section 2. Segment intersections come
   from the two line equations. A directed boundary raises winding by one
   going from right to left; tracing this relation through the arrangement
   labels both operand windings. An edge is retained when its two side labels
   differ under the selected operation. With s segments and k cut incidences
   the storage is O(s+k); the bounding-box pair search is O(s^2) worst case,
   followed by O((s+k) log(s+k)) sorting and one ray count per component. */
#ifndef MK_POLY2_BOOL_H
#define MK_POLY2_BOOL_H

#include "mk_poly2_exact.h"
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

typedef struct {
    mk_poly2_i a, b;
    int64_t xmin, xmax, ymin, ymax;
    int operand;
} mk_p2_segment_;

typedef struct {
    mk_poly2_q q;
    mk_poly2_i i;
    int lattice;
} mk_p2_node_;

typedef struct { size_t segment, node; } mk_p2_cut_;
typedef struct { size_t lo, hi, segment; int sign; } mk_p2_piece_;

typedef struct {
    size_t from, to, prev;
    const mk_p2_segment_ *s;
    ptrdiff_t jump[2], winding[2];
    int along;
    unsigned char labeled, keep, used;
} mk_p2_half_;

typedef struct {
    mk_p2_segment_ *s;
    mk_p2_node_ *node;
    mk_p2_node_ **vertices;
    size_t *rank;
    mk_p2_cut_ *cut;
    mk_p2_piece_ *piece;
    mk_p2_half_ *h;
    mk_p2_half_ **fan;
    size_t *queue, *pos;
} mk_p2_arr_;

static inline void *mk_p2_buf_(size_t n, size_t width)
{
    return n > SIZE_MAX / width ? NULL : malloc(n * width);
}

static inline void mk_p2_arr_free_(mk_p2_arr_ g)
{
    free(g.s); free(g.node); free(g.vertices); free(g.rank); free(g.cut);
    free(g.piece); free(g.h); free(g.fan); free(g.queue); free(g.pos);
}

static inline int mk_p2_scmp_(size_t a, size_t b)
{
    return (a > b) - (a < b);
}

static inline int mk_p2_ilex_(mk_poly2_i a, mk_poly2_i b)
{
    if (a.x != b.x) return (a.x > b.x) - (a.x < b.x);
    return (a.y > b.y) - (a.y < b.y);
}

static inline int mk_p2_segment_cmp_(const void *ap, const void *bp)
{
    const mk_p2_segment_ *a = ap, *b = bp;
    return (a->xmin > b->xmin) - (a->xmin < b->xmin);
}

static inline size_t mk_p2_segments_(mk_poly2_set p, int operand, mk_p2_segment_ *s)
{
    size_t count = 0, first = 0;
    for (size_t r = 0; r < p.nr; r++) {
        const size_t last = p.end[r];
        for (size_t k = first; k < last; k++) {
            mk_poly2_i a = p.p[k], b = p.p[k+1 == last ? first : k+1];
            if (a.x == b.x && a.y == b.y) continue;
            s[count++] = (mk_p2_segment_) {a, b, a.x < b.x ? a.x : b.x,
                a.x > b.x ? a.x : b.x, a.y < b.y ? a.y : b.y,
                a.y > b.y ? a.y : b.y, operand};
        }
        first = last;
    }
    return count;
}

/* The caller has established collinearity. Only interior endpoints need a
   new cut; coincident endpoints acquire the same vertex in the global sort. */
static inline int mk_p2_between_(mk_poly2_i p, const mk_p2_segment_ *s)
{
    return (p.x > s->xmin && p.x < s->xmax) || (p.y > s->ymin && p.y < s->ymax);
}

static inline unsigned mk_p2_contacts_(const mk_p2_segment_ *a, const mk_p2_segment_ *b)
{
    if (b->ymin > a->ymax || a->ymin > b->ymax) return 0;
    int ba = mk_p2_iort(a->a,a->b,b->a), bb = mk_p2_iort(a->a,a->b,b->b);
    if (ba * bb > 0) return 0;
    int aa = mk_p2_iort(b->a,b->b,a->a), ab = mk_p2_iort(b->a,b->b,a->b);
    if (ba * bb < 0 && aa * ab < 0) return 16;
#if defined(MK_MUTATE) && MK_MUTATE == 2212
    return 0;
#else
    return (unsigned)(!aa && mk_p2_between_(a->a,b)) |
        ((unsigned)(!ab && mk_p2_between_(a->b,b)) << 1) |
        ((unsigned)(!ba && mk_p2_between_(b->a,a)) << 2) |
        ((unsigned)(!bb && mk_p2_between_(b->b,a)) << 3);
#endif
}

static inline mk_poly2_q mk_p2_intersection_(const mk_p2_segment_ *a, const mk_p2_segment_ *b)
{
    mk_poly2_z dx = mk_p2_delta(a->b.x,a->a.x), dy = mk_p2_delta(a->b.y,a->a.y);
    mk_poly2_z ex = mk_p2_delta(b->b.x,b->a.x), ey = mk_p2_delta(b->b.y,b->a.y);
    mk_poly2_z w = mk_p2_cross(dx,dy,ex,ey);
    mk_poly2_z t = mk_p2_cross(mk_p2_delta(b->a.x,a->a.x),mk_p2_delta(b->a.y,a->a.y),ex,ey);
    if (mk_p2_sgn(w) < 0) { w = mk_p2_neg(w); t = mk_p2_neg(t); }
#if defined(MK_MUTATE) && MK_MUTATE == 2211
    t = mk_p2_i(0);
#endif
    mk_poly2_q q = {mk_p2_add(mk_p2_mul(mk_p2_i(a->a.x),w),mk_p2_mul(dx,t)),
                    mk_p2_add(mk_p2_mul(mk_p2_i(a->a.y),w),mk_p2_mul(dy,t)),w};
    return mk_p2_qreduce(q);
}

/* Count first, then write exactly that many entries without growing a buffer
   in the traversal. Every segment already has both its endpoint cuts. */
static inline int mk_p2_events_(mk_p2_arr_ *g, size_t ns, size_t *points, size_t *cuts)
{
    size_t p = ns*2, c = ns*2;
    for (size_t i = 0; i < ns; i++) {
        for (size_t j = i+1; j < ns && g->s[j].xmin <= g->s[i].xmax; j++) {
            unsigned event = mk_p2_contacts_(&g->s[i],&g->s[j]);
            if (!event) continue;
            if (p == SIZE_MAX || c > SIZE_MAX-4) return -1;
            if (event == 16) {
                if (g->node) {
                    g->node[p] = (mk_p2_node_){mk_p2_intersection_(&g->s[i],&g->s[j]), {0,0}, 0};
                    g->cut[c] = (mk_p2_cut_){i,p};
                    g->cut[c+1] = (mk_p2_cut_){j,p};
                }
                p++; c += 2;
            } else {
                for (unsigned bit = 0; bit < 4; bit++) if ((event >> bit) & 1u) {
                    size_t seg = bit < 2 ? j : i, src = bit < 2 ? i : j;
                    if (g->cut) g->cut[c] = (mk_p2_cut_){seg, 2*src + (bit & 1u)};
                    c++;
                }
            }
        }
    }
    *points = p; *cuts = c;
    return 0;
}

static inline int mk_p2_node_order_(const mk_p2_node_ *a, const mk_p2_node_ *b)
{
    if (a->lattice && b->lattice) return mk_p2_ilex_(a->i,b->i);
    int x = mk_p2_qcmp(a->q,b->q,0);
    return x ? x : mk_p2_qcmp(a->q,b->q,1);
}

static inline int mk_p2_node_cmp_(const void *ap, const void *bp)
{
    const mk_p2_node_ *a = *(mk_p2_node_ *const *)ap, *b = *(mk_p2_node_ *const *)bp;
    int cmp = mk_p2_node_order_(a,b);
    return cmp ? cmp : b->lattice - a->lattice;
}

static inline int mk_p2_cut_cmp_(const void *ap, const void *bp)
{
    const mk_p2_cut_ *a = ap, *b = bp;
    if (a->segment != b->segment) return mk_p2_scmp_(a->segment,b->segment);
    return mk_p2_scmp_(a->node,b->node);
}

static inline int mk_p2_piece_cmp_(const void *ap, const void *bp)
{
    const mk_p2_piece_ *a = ap, *b = bp;
    if (a->lo != b->lo) return mk_p2_scmp_(a->lo,b->lo);
    return mk_p2_scmp_(a->hi,b->hi);
}

static inline size_t mk_p2_vertices_(mk_p2_arr_ *g, size_t np, size_t nc)
{
    for (size_t i = 0; i < np; i++) g->vertices[i] = &g->node[i];
    qsort(g->vertices,np,sizeof *g->vertices,mk_p2_node_cmp_);
    size_t nv = 0;
    for (size_t i = 0; i < np; i++) {
        mk_p2_node_ *p = g->vertices[i];
        if (!nv || mk_p2_node_order_(g->vertices[nv-1],p) != 0) g->vertices[nv++] = p;
        g->rank[(size_t)(p-g->node)] = nv-1;
    }
    for (size_t i = 0; i < nc; i++) g->cut[i].node = g->rank[g->cut[i].node];
    qsort(g->cut,nc,sizeof *g->cut,mk_p2_cut_cmp_);
    return nv;
}

static inline size_t mk_p2_pieces_(mk_p2_arr_ *g, size_t nc)
{
    size_t n = 0;
    for (size_t i = 1; i < nc; i++) {
        mk_p2_cut_ a = g->cut[i-1], b = g->cut[i];
        if (a.segment != b.segment || a.node == b.node) continue;
        const mk_p2_segment_ *s = &g->s[a.segment];
        g->piece[n++] = (mk_p2_piece_){a.node,b.node,a.segment,mk_p2_ilex_(s->b,s->a)};
    }
    qsort(g->piece,n,sizeof *g->piece,mk_p2_piece_cmp_);
    return n;
}

static inline size_t mk_p2_halfedges_(mk_p2_arr_ *g, size_t pieces)
{
    size_t n = 0;
    for (size_t i = 0; i < pieces;) {
        mk_p2_piece_ p = g->piece[i];
        mk_p2_half_ a = {.from=p.lo, .to=p.hi, .s=&g->s[p.segment], .along=p.sign};
        size_t j = i;
        while (j < pieces && g->piece[j].lo == p.lo && g->piece[j].hi == p.hi) {
            mk_p2_piece_ q = g->piece[j++];
            a.jump[g->s[q.segment].operand] += q.sign;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2213
        if (j-i > 1) a.jump[0] = a.jump[1] = 0;
#endif
        g->h[n++] = a;
        mk_p2_half_ b = {.from=p.hi, .to=p.lo, .s=a.s, .along=-a.along,
                         .jump={-a.jump[0],-a.jump[1]}};
        g->h[n++] = b;
        i = j;
    }
    return n;
}

/* Order directions by angle in (-pi,pi]; a vertex of minimum (x,y) has the
   exterior sector immediately counter-clockwise of its last outgoing ray. */
static inline int mk_p2_fan_cmp_(const void *ap, const void *bp)
{
    const mk_p2_half_ *a = *(mk_p2_half_ *const *)ap, *b = *(mk_p2_half_ *const *)bp;
    if (a->from != b->from) return mk_p2_scmp_(a->from,b->from);
    mk_poly2_i ao = a->along > 0 ? a->s->a : a->s->b, at = a->along > 0 ? a->s->b : a->s->a;
    mk_poly2_i bo = b->along > 0 ? b->s->a : b->s->b, bt = b->along > 0 ? b->s->b : b->s->a;
    int ah = at.y > ao.y || (at.y == ao.y && at.x < ao.x);
    int bh = bt.y > bo.y || (bt.y == bo.y && bt.x < bo.x);
    if (ah != bh) return ah - bh;
    int sign;
    if (ao.x == bo.x && ao.y == bo.y) sign = mk_p2_iort(ao,at,bt);
    else sign = mk_p2_sgn(mk_p2_cross(mk_p2_delta(at.x,ao.x),mk_p2_delta(at.y,ao.y),
                                       mk_p2_delta(bt.x,bo.x),mk_p2_delta(bt.y,bo.y)));
    return sign ? -sign : mk_p2_scmp_(a->to,b->to);
}

static inline void mk_p2_fans_(mk_p2_arr_ *g, size_t nh)
{
    for (size_t i = 0; i < nh; i++) g->fan[i] = &g->h[i];
    qsort(g->fan,nh,sizeof *g->fan,mk_p2_fan_cmp_);
    for (size_t i = 0; i < nh;) {
        size_t j = i+1;
        while (j < nh && g->fan[j]->from == g->fan[i]->from) j++;
        for (size_t k = i; k < j; k++) {
            size_t prev = k == i ? j-1 : k-1;
#if defined(MK_MUTATE) && MK_MUTATE == 2214
            prev = k+1 == j ? i : k+1;
#endif
            g->fan[k]->prev = (size_t)(g->fan[prev]-g->h);
        }
        i = j;
    }
}

/* A horizontal ray to the left of the component's least vertex. Its own
   edges have no strict crossing to the left, but an enclosing component may. */
static inline void mk_p2_exterior_(const mk_p2_segment_ *s, size_t ns, mk_poly2_i p, ptrdiff_t w[2])
{
    w[0] = w[1] = 0;
    for (size_t i = 0; i < ns; i++) {
        if (s[i].xmin >= p.x || p.y < s[i].ymin || p.y >= s[i].ymax) continue;
        int dir = s[i].b.y > s[i].a.y ? 1 : -1;
        if (s[i].xmax < p.x || mk_p2_iort(s[i].a,s[i].b,p) == -dir) w[s[i].operand] -= dir;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2215
    w[0] = w[1] = 0;
#endif
}

static inline int mk_p2_labels_(mk_p2_arr_ *g, size_t ns, size_t nh)
{
    for (size_t f = 0; f < nh;) {
        size_t last = f+1;
        while (last < nh && g->fan[last]->from == g->fan[f]->from) last++;
        mk_p2_half_ *seed = g->fan[last-1];
        f = last;
        if (seed->labeled) continue;
        mk_p2_node_ *p = g->vertices[seed->from];
        if (!p->lattice) return -1;
        mk_p2_exterior_(g->s,ns,p->i,seed->winding);
        seed->labeled = 1;
        size_t tail = 1;
        g->queue[0] = (size_t)(seed-g->h);
        for (size_t head = 0; head < tail; head++) {
            size_t i = g->queue[head], twin = i ^ (size_t)1;
            size_t step[2] = {g->h[twin].prev,twin};
            for (int across = 0; across < 2; across++) {
                size_t j = step[across];
                ptrdiff_t a = g->h[i].winding[0] - (across ? g->h[i].jump[0] : 0);
                ptrdiff_t b = g->h[i].winding[1] - (across ? g->h[i].jump[1] : 0);
                if (g->h[j].labeled) {
                    if (g->h[j].winding[0] != a || g->h[j].winding[1] != b) return -1;
                } else {
                    g->h[j].labeled = 1;
                    g->h[j].winding[0] = a;
                    g->h[j].winding[1] = b;
                    g->queue[tail++] = j;
                }
            }
        }
    }
    return 0;
}

static inline int mk_p2_filled_(ptrdiff_t w, mk_poly2_fill rule)
{
    if (rule == MK_POLY2_EVEN_ODD) {
#if defined(MK_MUTATE) && MK_MUTATE == 2209
        return w != 0;
#else
        return w % 2 != 0;
#endif
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2210
    return w > 0;
#else
    return w != 0;
#endif
}

static inline int mk_p2_select_(const ptrdiff_t w[2], mk_poly2_fill fa, mk_poly2_fill fb, mk_poly2_op op)
{
    int a = mk_p2_filled_(w[0],fa), b = mk_p2_filled_(w[1],fb);
    switch (op) {
    case MK_POLY2_UNION:
#if defined(MK_MUTATE) && MK_MUTATE == 2205
        return a;
#else
        return a || b;
#endif
    case MK_POLY2_INTERSECTION:
#if defined(MK_MUTATE) && MK_MUTATE == 2206
        return a || b;
#else
        return a && b;
#endif
    case MK_POLY2_DIFFERENCE:
#if defined(MK_MUTATE) && MK_MUTATE == 2207
        return b && !a;
#else
        return a && !b;
#endif
    default:
#if defined(MK_MUTATE) && MK_MUTATE == 2208
        return a || b;
#else
        return a != b;
#endif
    }
}

/* Pair each incoming boundary side with the nearest clockwise outgoing
   boundary. Split a walk that revisits a vertex into vertex-simple rings. */
static inline int mk_p2_trace_(mk_p2_arr_ *g, size_t nh, size_t nv, mk_poly2_result *out)
{
    for (size_t i = 0; i < nv; i++) g->pos[i] = SIZE_MAX;
    for (size_t i = 0; i < nh; i++) {
        if (!g->h[i].keep || g->h[i].used) continue;
        size_t j = i, top = 0;
        for (;;) {
            size_t v = g->h[j].from, at = g->pos[v];
            if (at < top) {
#if defined(MK_MUTATE) && MK_MUTATE == 2218
                if (j != i) return -1;
#endif
                if (top-at < 3) return -1;
                for (size_t k = at; k < top; k++) {
                    size_t x = g->queue[k];
                    out->p[out->n++] = g->vertices[x]->q;
                    g->pos[x] = SIZE_MAX;
                }
                out->end[out->nr++] = out->n;
                top = at;
            }
            if (g->h[j].used) {
                if (j != i || top != 0) return -1;
                break;
            }
            g->h[j].used = 1;
            g->pos[v] = top;
            g->queue[top++] = v;
            size_t rev = j ^ (size_t)1;
            j = g->h[rev].prev;
            while (!g->h[j].keep && j != rev) j = g->h[j].prev;
            if (!g->h[j].keep) return -1;
        }
    }
    return 0;
}

/* Split nonempty g->s at all contacts and label the faces on both sides.
   Keep the piece incidences as well as the faces for lower-dimensional results. */
static inline int mk_p2_arrange_(mk_p2_arr_ *g, size_t ns, size_t *nv, size_t *nh, size_t *pieces)
{
    size_t np, nc;
    qsort(g->s,ns,sizeof *g->s,mk_p2_segment_cmp_);
    if (mk_p2_events_(g,ns,&np,&nc) != 0) return -1;
    g->node = mk_p2_buf_(np,sizeof *g->node);
    g->vertices = mk_p2_buf_(np,sizeof *g->vertices);
    g->rank = mk_p2_buf_(np,sizeof *g->rank);
    g->cut = mk_p2_buf_(nc,sizeof *g->cut);
    if (!g->node || !g->vertices || !g->rank || !g->cut) return -1;
    for (size_t i = 0; i < ns; i++) {
        mk_poly2_i point[2] = {g->s[i].a,g->s[i].b};
        for (size_t k = 0; k < 2; k++) {
            g->node[2*i+k] = (mk_p2_node_){mk_p2_qi(point[k]),point[k],1};
            g->cut[2*i+k] = (mk_p2_cut_){i,2*i+k};
        }
    }
    if (mk_p2_events_(g,ns,&np,&nc) != 0) return -1;
    *nv = mk_p2_vertices_(g,np,nc);
    g->piece = mk_p2_buf_(nc,sizeof *g->piece);
    if (!g->piece) return -1;
    *pieces = mk_p2_pieces_(g,nc);
    if (*pieces > SIZE_MAX/2) return -1;
    g->h = mk_p2_buf_(2 * *pieces,sizeof *g->h);
    if (!g->h) return -1;
    *nh = mk_p2_halfedges_(g,*pieces);
    g->fan = mk_p2_buf_(*nh,sizeof *g->fan);
    g->queue = mk_p2_buf_(*nh,sizeof *g->queue);
    g->pos = mk_p2_buf_(*nv,sizeof *g->pos);
    if (!g->fan || !g->queue || !g->pos) return -1;
    mk_p2_fans_(g,*nh);
    return mk_p2_labels_(g,ns,*nh);
}

static inline int mk_p2_contours_(mk_p2_arr_ *g, size_t nh, size_t nv,
                                 size_t boundary, mk_poly2_result *result)
{
    if (!boundary) return 0;
    result->p = mk_p2_buf_(boundary,sizeof *result->p);
    result->end = mk_p2_buf_(boundary/3,sizeof *result->end);
    if (!result->p || !result->end) return -1;
    return mk_p2_trace_(g,nh,nv,result);
}

static inline int mk_p2_boolean_fills_(mk_poly2_set a, mk_poly2_set b, mk_poly2_fill fa,
                                     mk_poly2_fill fb, mk_poly2_op op, mk_poly2_result *out)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2217
    if ((unsigned)op > (unsigned)MK_POLY2_XOR) op = MK_POLY2_UNION;
#endif
    if (!out || !mk_p2_valid(a) || !mk_p2_valid(b) ||
        (fa != MK_POLY2_EVEN_ODD && fa != MK_POLY2_NONZERO) ||
        (fb != MK_POLY2_EVEN_ODD && fb != MK_POLY2_NONZERO) ||
        (op != MK_POLY2_UNION && op != MK_POLY2_INTERSECTION &&
         op != MK_POLY2_DIFFERENCE && op != MK_POLY2_XOR)) return -1;
    if (a.n > SIZE_MAX-b.n || a.n+b.n > (size_t)PTRDIFF_MAX / sizeof(mk_p2_segment_)) return -1;
    mk_p2_arr_ g = {0};
    mk_poly2_result result = {0};
    int status = -1;
    size_t ns = 0, nv, nh, pieces;
    if (a.n+b.n) {
        g.s = mk_p2_buf_(a.n+b.n,sizeof *g.s);
        if (!g.s) goto finish;
        ns = mk_p2_segments_(a,0,g.s);
        ns += mk_p2_segments_(b,1,g.s+ns);
    }
    if (ns == 0) goto success;
    if (mk_p2_arrange_(&g,ns,&nv,&nh,&pieces) != 0) goto finish;
    size_t boundary = 0;
    for (size_t i = 0; i < nh; i += 2) {
        int l = mk_p2_select_(g.h[i].winding,fa,fb,op);
        int r = mk_p2_select_(g.h[i+1].winding,fa,fb,op);
        if (l == r) continue;
        g.h[l ? i : i+1].keep = 1;
        boundary++;
    }
    if (mk_p2_contours_(&g,nh,nv,boundary,&result) != 0) goto finish;
success:
    mk_poly2_result_free(out);
    *out = result;
    status = 0;
finish:
    if (status) mk_poly2_result_free(&result);
    mk_p2_arr_free_(g);
    return status;
}

static inline int mk_poly2_boolean(mk_poly2_set a, mk_poly2_set b, mk_poly2_fill fill,
                                  mk_poly2_op op, mk_poly2_result *out)
{
    return mk_p2_boolean_fills_(a,b,fill,fill,op,out);
}

static inline int mk_poly2_simplify(mk_poly2_set a, mk_poly2_fill fill, mk_poly2_result *out)
{
    mk_poly2_set empty = {0};
#if defined(MK_MUTATE) && MK_MUTATE == 2216
    return mk_poly2_boolean(a,empty,fill,MK_POLY2_INTERSECTION,out);
#else
    return mk_poly2_boolean(a,empty,fill,MK_POLY2_UNION,out);
#endif
}
#endif
