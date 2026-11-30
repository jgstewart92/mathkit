/* mathkit: shortest paths and distances over a mesh. Header only, C23.
   - mk_edge_graph: the edge graph of a mesh of simplices as an mk_csr (mk_sparse.h): cell c's k vertices are
     C[k c + j] (k 2 an edge list, 3 triangles, 4 tetrahedra), every two different vertices of a cell are joined once,
     both ways, by their Euclidean distance (the same double each way), each row's columns sorted. A vertex in no cell
     has an empty row; a cell that repeats a vertex adds only its distinct pairs.
   - mk_dijkstra: the distances from one or several sources over a graph with finite lengths >= 0 (an mk_csr, row u's
     entries u's edges out, col the far end, val the length; it need not be symmetric), by Dijkstra's method (1959)
     with a binary heap that holds each vertex once and orders by (distance, index). Source i starts at d0[i] (0 for
     all when d0 is NULL; a vertex listed twice keeps the smaller, of equal ones the first). The distance of a vertex
     is the least, over paths from a source, of the source's start plus the path's lengths added in order along it,
     each addition rounded: one value, whatever the order of the graph's entries or of the sources. pred[v] is the
     vertex before v on such a path: of the vertices that offer v its distance before v settles, the smallest index
     (a vertex at v's own distance across a zero length that settles after v is not one of them, so the paths stay a
     tree; -1 for a source that keeps its own start and for an unreached vertex), so following pred from v walks a
     shortest path back to a source; lab[v] is that source's place in src (-1 unreached). Vertices farther than dmax
     are left unreached (INFINITY for no limit); the others get their exact values.
   - mk_dijkstra_near: many limited searches on one graph, each costing what it reaches, not the graph's size. It
     finds the vertices mk_dijkstra reaches with the same sources, starts and dmax, with the same distances bit for
     bit, and lists them in the order mk_dijkstra settles them (of the vertices waiting, the least distance next, of
     equal ones the smaller index; so the distances never fall) as v[], their distances as d[] (NULL to skip), and
     returns how many. A workspace (mk_dijkstra_ws_init for the graph's vertex count, mk_dijkstra_ws_free) keeps a
     distance and a heap place for every vertex between calls, each back to unreached when a call ends, so a call
     works only on the vertices it settles and their edges (an offer past dmax is not kept), with no step over all
     the vertices, and allocates nothing. It checks the graph as it reads it: each settled vertex's row, and each
     column and length in that row; a bad one refuses the call, and what the search never reads is not looked at. No
     predecessors or labels (mk_dijkstra gives them). A workspace serves one call at a time; threads keep one each and
     may share the graph.
   - mk_fastmarch: distances over the surface of a triangle mesh by fast marching (Kimmel and Sethian 1998): the
     vertices settle nearest first, as in mk_dijkstra (ties by index), and a vertex's value is the least of its edge
     updates (mk_dijkstra's own) and the plane-wave updates across each triangle whose other two corners are
     settled. The plane wave through corners A and B at times ta, tb meets the third corner x at
     (ta e.(B - x) - tb e.(A - x) + |(A - x) x (B - x)| sqrt(|e|^2 - (tb - ta)^2)) / |e|^2, e = B - A (A the lower
     index), used only when the wave arrives through the edge AB (its direction inside the triangle's angle at x)
     and not before ta or tb; otherwise the edges serve. A plane wave comes out exact to rounding inside a mesh
     without obtuse angles; elsewhere the value is a first-order estimate of the surface's geodesic distance, never
     above mk_dijkstra's on the same mesh and starts. Obtuse angles are not unfolded: there it falls back towards the
     edge distances.
   The mesh is flat arrays (vertex v at V[3 v + k], triangle t's corners T[3 t + j]); units are the caller's. Each
   call is serial. mk_dijkstra and mk_fastmarch return the number of vertices reached (within dmax), or -1 for a
   bad argument (an index out of range, a length negative or not finite, a start not finite, dmax NaN, a malformed
   mk_csr) or no memory, with dist untouched; mk_edge_graph returns 0, or -1 for a bad argument, a coordinate that is
   not finite, more than INT_MAX entries or no memory, leaving an empty graph that mk_csr_free accepts.
   mk_dijkstra_near returns the number of vertices reached, or -1 for a bad argument: a NULL graph, workspace or v, a
   workspace made for another vertex count, a source out of range, a start not finite, dmax NaN, a graph without its
   arrays or whose first row does not start at 0, or, met while it searches, a row out of order or past the end, a
   column out of range or a length negative or not finite. Refused before it searches it leaves v and d untouched; refused while it searches,
   v and d hold what had settled. The workspace is clean again after every call. mk_dijkstra_ws_init returns 0, or -1
   for a NULL workspace, a negative count or no memory, leaving an empty workspace that mk_dijkstra_ws_free accepts.
   Scratch: mk_dijkstra 8 to 12 bytes a vertex, mk_fastmarch 12 a vertex and 12 a triangle, mk_edge_graph 16 bytes a
   vertex and 8 a vertex pair of every cell while it builds; a workspace 16 bytes a vertex. */
#ifndef MK_GEOD_H
#define MK_GEOD_H
#include "mk_sparse.h"
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

static inline int mk_int_cmp_(const void *x, const void *y)
{
    const int a = *(const int *)x, b = *(const int *)y;
    return (a > b) - (a < b);
}
static inline double mk_edge_len_(const double *V, int a, int b)
{
    const double *p = V + 3 * (size_t)a, *q = V + 3 * (size_t)b, dx = p[0] - q[0], dy = p[1] - q[1], dz = p[2] - q[2];
#if defined(MK_MUTATE) && MK_MUTATE == 771
    return sqrt(dx * dx + dy * dy) + 0 * dz; /* planted fault: z left out */
#else
    const double s = dx * dx + dy * dy + dz * dz;
#if defined(MK_MUTATE) && MK_MUTATE == 1058
    return sqrt(s); /* planted fault 1058: the squares past the range */
#else
    return s >= DBL_MIN && isfinite(s) ? sqrt(s) : hypot(hypot(dx, dy), dz);
#endif
#endif
}
/* the edge graph of nc cells of k (2 to 4) vertices C over the nv vertices V; 0 or -1 */
static inline int mk_edge_graph(mk_csr *G, int nv, const double *V, int k, long nc, const int *C)
{
    G->n = 0, G->rowptr = G->col = NULL, G->val = NULL;
    if (nv < 0 || k < 2 || k > 4 || nc < 0 || nc > LONG_MAX / 8 || (nv > 0 && !V) || (nc > 0 && !C)) return -1;
    for (size_t i = 0; i < 3 * (size_t)nv; i++)
        if (!isfinite(V[i])) return -1;
    for (long i = 0; i < k * nc; i++)
        if (C[i] < 0 || C[i] >= nv) return -1;
    /* each vertex's neighbours in its cells, repeats and all, then each row sorted and its repeats dropped */
    long *off = calloc((size_t)nv + 1, sizeof *off), *at = malloc(sizeof *at * (size_t)(nv ? nv : 1));
    if (!off || !at) { free(off), free(at); return -1; }
    for (long c = 0; c < nc; c++)
        for (int i = 0; i < k; i++)
            for (int j = 0; j < k; j++)
                if (C[k * c + i] != C[k * c + j]) off[C[k * c + i] + 1]++;
    for (int v = 0; v < nv; v++) off[v + 1] += off[v], at[v] = off[v];
    int *nb = malloc(sizeof *nb * (size_t)(off[nv] ? off[nv] : 1));
    if (!nb) { free(off), free(at); return -1; }
    for (long c = 0; c < nc; c++)
        for (int i = 0; i < k; i++)
            for (int j = 0; j < k; j++)
                if (C[k * c + i] != C[k * c + j]) nb[at[C[k * c + i]]++] = C[k * c + j];
    long ne = 0; /* the entries kept, rows packed to the front as they go */
    for (int v = 0; v < nv; v++) {
        int *r = nb + off[v];
        const long len = off[v + 1] - off[v];
        if (len > 32) qsort(r, (size_t)len, sizeof *r, mk_int_cmp_);
        else
            for (long i = 1; i < len; i++) {
                const int x = r[i];
                long j = i;
                for (; j > 0 && r[j - 1] > x; j--) r[j] = r[j - 1];
                r[j] = x;
            }
        at[v] = ne;
        for (long i = 0; i < len; i++)
#if defined(MK_MUTATE) && MK_MUTATE == 770
            nb[ne++] = r[i]; /* planted fault: an edge of two cells kept twice */
#else
            if (i == 0 || r[i] != r[i - 1]) nb[ne++] = r[i];
#endif
    }
    if (ne > INT_MAX) { free(off), free(at), free(nb); return -1; }
    G->rowptr = malloc(sizeof *G->rowptr * ((size_t)nv + 1));
    G->col = malloc(sizeof *G->col * (size_t)(ne ? ne : 1));
    G->val = malloc(sizeof *G->val * (size_t)(ne ? ne : 1));
    if (!G->rowptr || !G->col || !G->val) { free(off), free(at), free(nb); mk_csr_free(G); return -1; }
    for (int v = 0; v < nv; v++) G->rowptr[v] = (int)at[v];
    G->rowptr[nv] = (int)ne;
    for (int v = 0; v < nv; v++)
        for (int e = G->rowptr[v]; e < G->rowptr[v + 1]; e++) {
            const int w = nb[e];
            G->col[e] = w, G->val[e] = v < w ? mk_edge_len_(V, v, w) : mk_edge_len_(V, w, v);
        }
    G->n = nv;
    free(off), free(at), free(nb);
    return 0;
}

/* a binary heap of vertex indices ordered by (d, index); pos[v] its place, -1 never in it, -2 settled */
typedef struct { int *h, *pos, n; const double *d; } mk_vheap_;
static inline int mk_vless_(const double *d, int a, int b) { return d[a] < d[b] || (d[a] == d[b] && a < b); }
static inline void mk_vheap_up_(mk_vheap_ *H, int i)
{
    const int v = H->h[i];
    while (i > 0) {
        const int p = (i - 1) / 2;
        if (!mk_vless_(H->d, v, H->h[p])) break;
        H->h[i] = H->h[p], H->pos[H->h[i]] = i, i = p;
    }
    H->h[i] = v, H->pos[v] = i;
}
/* v in (its d lowered) */
static inline void mk_vheap_push_(mk_vheap_ *H, int v)
{
    if (H->pos[v] >= 0) mk_vheap_up_(H, H->pos[v]);
    else H->h[H->n] = v, mk_vheap_up_(H, H->n++);
}
static inline int mk_vheap_pop_(mk_vheap_ *H)
{
    const int top = H->h[0], v = H->h[--H->n];
    H->pos[top] = -1;
    if (!H->n) return top;
    int i = 0;
    for (;;) {
        int c = 2 * i + 1;
        if (c >= H->n) break;
        if (c + 1 < H->n && mk_vless_(H->d, H->h[c + 1], H->h[c])) c++;
        if (!mk_vless_(H->d, H->h[c], v)) break;
        H->h[i] = H->h[c], H->pos[H->h[i]] = i, i = c;
    }
    H->h[i] = v, H->pos[v] = i;
    return top;
}
/* the sources (checked by the caller) into the heap */
static inline void mk_vheap_seed_(mk_vheap_ *H, int ns, const int *src, const double *d0, double *dist, int *lab)
{
    for (int i = 0; i < ns; i++) {
        const int v = src[i];
        const double s = d0 ? d0[i] : 0;
#if defined(MK_MUTATE) && MK_MUTATE == 774
        if (s <= dist[v]) { /* planted fault: of equal starts the last */
#else
        if (s < dist[v]) {
#endif
            dist[v] = s;
            if (lab) lab[v] = i;
            mk_vheap_push_(H, v);
        }
    }
}
/* what the heap still holds (beyond dmax) back to unreached */
static inline void mk_vheap_drop_(mk_vheap_ *H, double *dist, int *pred, int *lab)
{
    for (int j = 0; j < H->n; j++) {
        const int v = H->h[j];
#if defined(MK_MUTATE) && MK_MUTATE == 773
        (void)dist; /* planted fault: distances past dmax left as they were */
#else
        dist[v] = INFINITY;
#endif
        if (pred) pred[v] = -1;
        if (lab) lab[v] = -1;
        H->pos[v] = -1;
    }
    H->n = 0;
}

/* distances from the ns sources src (starts d0, or NULL for 0) over G, up to dmax; pred and lab may be NULL. Returns
   the vertices reached, or -1 */
static inline int mk_dijkstra(const mk_csr *G, int ns, const int *src, const double *d0, double dmax, double *dist, int *pred, int *lab)
{
    if (!G || G->n < 0 || ns < 0 || (ns > 0 && !src) || isnan(dmax)) return -1;
    const int n = G->n;
    if (n > 0 && (!dist || !G->rowptr || G->rowptr[0] != 0)) return -1;
    for (int v = 0; v < n; v++)
        if (G->rowptr[v + 1] < G->rowptr[v]) return -1;
    if (n > 0 && G->rowptr[n] > 0 && (!G->col || !G->val)) return -1;
    for (long e = 0; e < (n ? G->rowptr[n] : 0); e++)
#if defined(MK_MUTATE) && MK_MUTATE == 775
        if (G->col[e] < 0 || G->col[e] >= n || isnan(G->val[e])) return -1; /* planted fault: negative lengths taken */
#else
        if (G->col[e] < 0 || G->col[e] >= n || !(G->val[e] >= 0 && G->val[e] < (double)INFINITY)) return -1;
#endif
    for (int i = 0; i < ns; i++)
        if (src[i] < 0 || src[i] >= n || (d0 && !isfinite(d0[i]))) return -1;
    if (n == 0) return 0;
    int *mem = malloc(sizeof *mem * (size_t)n * (pred || !lab ? 2 : 3));
    if (!mem) return -1;
    int *pr = pred ? pred : lab ? mem + 2 * (size_t)n : NULL; /* (the labels follow the predecessors' ties) */
    mk_vheap_ H = {mem, mem + n, 0, dist};
    for (int v = 0; v < n; v++) {
        dist[v] = INFINITY, H.pos[v] = -1;
        if (pr) pr[v] = -1;
        if (lab) lab[v] = -1;
    }
    mk_vheap_seed_(&H, ns, src, d0, dist, lab);
    int reached = 0;
    while (H.n) {
        if (dist[H.h[0]] > dmax) { mk_vheap_drop_(&H, dist, pr, lab); break; }
        const int u = mk_vheap_pop_(&H);
        const double du = dist[u];
        H.pos[u] = -2, reached++;
        for (int e = G->rowptr[u]; e < G->rowptr[u + 1]; e++) {
            const int w = G->col[e];
            const double nd = du + G->val[e];
            if (nd < dist[w]) { /* (never a settled vertex: its distance is at most du) */
                dist[w] = nd;
                if (pr) pr[w] = u;
                if (lab) lab[w] = lab[u];
                mk_vheap_push_(&H, w);
            }
#if !(defined(MK_MUTATE) && MK_MUTATE == 772) /* planted fault: of equal offers the first */
            else if (pr && nd == dist[w] && u < pr[w] && H.pos[w] != -2) {
                pr[w] = u;
#if !(defined(MK_MUTATE) && MK_MUTATE == 779) /* planted fault: the label not carried with the tie */
                if (lab) lab[w] = lab[u];
#endif
            }
#endif
        }
    }
    free(mem);
    return reached;
}

/* mk_dijkstra_near's workspace for graphs of n vertices: between calls every dist INFINITY and every pos -1 (heap is
   scratch) */
typedef struct { int n; double *dist; int *pos, *heap; } mk_dijkstra_ws;
static inline void mk_dijkstra_ws_free(mk_dijkstra_ws *W)
{
    if (!W) return;
    free(W->dist);
    W->n = 0, W->dist = NULL, W->pos = W->heap = NULL;
}
/* a workspace for graphs of n vertices; 0, or -1 with W empty */
static inline int mk_dijkstra_ws_init(mk_dijkstra_ws *W, int n)
{
    if (!W) return -1;
    W->n = 0, W->dist = NULL, W->pos = W->heap = NULL;
    if (n < 0) return -1;
    double *mem = malloc((sizeof(double) + 2 * sizeof(int)) * (size_t)(n ? n : 1));
    if (!mem) return -1;
    W->dist = mem, W->pos = (int *)(mem + n), W->heap = W->pos + n;
    for (int v = 0; v < n; v++) W->dist[v] = INFINITY, W->pos[v] = -1;
    W->n = n;
    return 0;
}
/* the vertices within dmax of the ns sources src (starts d0, or NULL for 0) over G, in the order they settle, into v
   (room for every vertex the call can reach: G->n at most) and their distances into d (NULL to skip). Returns how
   many, or -1 */
static inline int mk_dijkstra_near(const mk_csr *G, mk_dijkstra_ws *W, int ns, const int *src, const double *d0, double dmax, int *v, double *d)
{
#if defined(MK_MUTATE) && MK_MUTATE == 853
    if (!G || !W || G->n < 0 || W->n < G->n || ns < 0 || (ns > 0 && !src) || isnan(dmax)) return -1; /* planted fault: a workspace for more vertices taken */
#else
    if (!G || !W || G->n < 0 || W->n != G->n || ns < 0 || (ns > 0 && !src) || isnan(dmax)) return -1;
#endif
    const int n = G->n;
    if (n > 0 && (!v || !G->rowptr || G->rowptr[0] != 0)) return -1;
    const int nnz = n > 0 ? G->rowptr[n] : 0;
    if (nnz < 0 || (nnz > 0 && (!G->col || !G->val))) return -1;
    for (int i = 0; i < ns; i++)
        if (src[i] < 0 || src[i] >= n || (d0 && !isfinite(d0[i]))) return -1;
    if (n == 0) return 0;
    double *dist = W->dist;
    mk_vheap_ H = {W->heap, W->pos, 0, dist};
#if defined(MK_MUTATE) && MK_MUTATE == 856
    mk_vheap_seed_(&H, ns, src, NULL, dist, NULL); /* planted fault: the starts ignored */
#else
    mk_vheap_seed_(&H, ns, src, d0, dist, NULL);
#endif
    int m = 0, bad = 0;
    while (H.n) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 858) /* planted fault: a source started past dmax settled */
        if (dist[H.h[0]] > dmax) break; /* (only a source can wait past dmax: no offer past it is kept) */
#endif
        const int u = mk_vheap_pop_(&H);
        const double du = dist[u];
        v[m] = u;
        if (d) d[m] = du;
        m++;
        const int lo = G->rowptr[u], hi = G->rowptr[u + 1];
#if !(defined(MK_MUTATE) && MK_MUTATE == 857) /* planted fault: a row's bounds not checked */
        if (lo < 0 || hi < lo || hi > nnz) { bad = 1; goto out; }
#endif
        for (int e = lo; e < hi; e++) {
            const int w = G->col[e];
            const double len = G->val[e], nd = du + len;
            if ((unsigned)w >= (unsigned)n) { bad = 1; goto out; }
#if defined(MK_MUTATE) && MK_MUTATE == 854
            if (isnan(len) || len == (double)INFINITY) { bad = 1; goto out; } /* planted fault: a negative length taken */
#elif defined(MK_MUTATE) && MK_MUTATE == 855
            if (len < 0 || len == (double)INFINITY) { bad = 1; goto out; } /* planted fault: a NaN length taken */
#else
            if (!(len >= 0 && len < (double)INFINITY)) { bad = 1; goto out; }
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 852
            if (nd < dmax && nd < dist[w]) dist[w] = nd, mk_vheap_push_(&H, w); /* planted fault: an offer at dmax dropped */
#else
            if (nd <= dmax && nd < dist[w]) dist[w] = nd, mk_vheap_push_(&H, w);
#endif
        }
    }
out:
#if defined(MK_MUTATE) && MK_MUTATE == 859
    if (bad) return -1; /* planted fault: a refused call left as it stood */
#endif
    /* back to unreached: what settled (its heap place is already -1) and what still waits */
#if !(defined(MK_MUTATE) && MK_MUTATE == 851) /* planted fault: the settled vertices keep their distances */
    for (int j = 0; j < m; j++) dist[v[j]] = INFINITY;
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 850) /* planted fault: what still waits keeps its distance and place */
    for (int j = 0; j < H.n; j++) dist[H.h[j]] = INFINITY, W->pos[H.h[j]] = -1;
#endif
    return bad ? -1 : m;
}

/* the time at x from times ta at A and tb at B of triangle (A, B, x) by a plane wave across it; INFINITY where the
   wave would not arrive through the edge AB, would arrive before ta or tb, or the triangle has no area */
static inline double mk_fm_tri_(const double *x, const double *A, const double *B, double ta, double tb)
{
    double a[3], b[3], e[3];
    for (int k = 0; k < 3; k++) a[k] = A[k] - x[k], b[k] = B[k] - x[k], e[k] = B[k] - A[k];
    double m = 0;
    for (int k = 0; k < 3; k++) m = fmax(m, fmax(fabs(a[k]), fmax(fabs(b[k]), fabs(e[k]))));
    if (!(m > 0) || !isfinite(m)) return INFINITY;
#if defined(MK_MUTATE) && MK_MUTATE == 1059
    if (0) { /* planted fault 1059: never scaled */
#else
    if (m > 0x1p200 || m < 0x1p-200 || fabs(ta) > 0x1p200 || fabs(tb) > 0x1p200) {
#endif
        const int ex = ilogb(m);
        const double zero[3] = {0,0,0}, dt = scalbn(tb - ta, -ex);
        if (!isfinite(dt)) return INFINITY;
        for (int k = 0; k < 3; k++) a[k] = scalbn(a[k], -ex), b[k] = scalbn(b[k], -ex), e[k] = scalbn(e[k], -ex);
        if (!(dt * dt < e[0] * e[0] + e[1] * e[1] + e[2] * e[2])) return INFINITY;
        return ta + scalbn(mk_fm_tri_(zero, a, b, 0, dt), ex);
    }
    const double c0 = a[1] * b[2] - a[2] * b[1], c1 = a[2] * b[0] - a[0] * b[2], c2 = a[0] * b[1] - a[1] * b[0];
    const double ar2 = sqrt(c0 * c0 + c1 * c1 + c2 * c2), ee = e[0] * e[0] + e[1] * e[1] + e[2] * e[2], del = tb - ta;
    if (!(ar2 > 0) || !(del * del < ee)) return INFINITY;
    const double ea = e[0] * a[0] + e[1] * a[1] + e[2] * a[2], eb = e[0] * b[0] + e[1] * b[1] + e[2] * b[2];
#if defined(MK_MUTATE) && MK_MUTATE == 778
    const double p = (ta * eb - tb * ea - ar2 * sqrt(ee - del * del)) / ee; /* planted fault: the other root */
#else
    const double p = (ta * eb - tb * ea + ar2 * sqrt(ee - del * del)) / ee;
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 776) /* planted fault: a wave from outside the triangle taken */
    const double aa = a[0] * a[0] + a[1] * a[1] + a[2] * a[2], bb = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
    const double ab = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    /* the wave's backward direction from x, as a b-combination, has both weights >= 0, and it is not early */
    if (!(bb * (p - ta) - ab * (p - tb) >= 0 && aa * (p - tb) - ab * (p - ta) >= 0 && p >= fmax(ta, tb))) return INFINITY;
#endif
    return p;
}
/* distances over the surface of the nt triangles T on the nv vertices V from the ns sources src (starts d0, or NULL
   for 0), up to dmax. Returns the vertices reached, or -1 */
static inline int mk_fastmarch(int nv, const double *V, int nt, const int *T, int ns, const int *src, const double *d0, double dmax, double *dist)
{
    if (nv < 0 || nt < 0 || ns < 0 || (ns > 0 && !src) || isnan(dmax) || (nv > 0 && (!V || !dist)) || (nt > 0 && !T) || nt > INT_MAX / 3) return -1;
    for (size_t i = 0; i < 3 * (size_t)nv; i++)
        if (!isfinite(V[i])) return -1;
    for (size_t i = 0; i < 3 * (size_t)nt; i++)
        if (T[i] < 0 || T[i] >= nv) return -1;
    for (int i = 0; i < ns; i++)
        if (src[i] < 0 || src[i] >= nv || (d0 && !isfinite(d0[i]))) return -1;
    if (nv == 0) return 0;
    /* each vertex's triangles */
    int *mem = malloc(sizeof *mem * (3 * (size_t)nv + 1 + 3 * (size_t)nt));
    if (!mem) return -1;
    int *hh = mem, *pos = mem + nv, *off = mem + 2 * (size_t)nv, *inc = off + nv + 1;
    /* a corner listed once a triangle, at its first place there */
#define MK_FM_FIRST_(c, j) ((j) == 0 || ((j) == 1 && (c)[1] != (c)[0]) || ((j) == 2 && (c)[2] != (c)[0] && (c)[2] != (c)[1]))
    for (int v = 0; v <= nv; v++) off[v] = 0;
    for (int t = 0; t < nt; t++)
        for (int j = 0; j < 3; j++)
            if (MK_FM_FIRST_(T + 3 * (size_t)t, j)) off[T[3 * (size_t)t + j] + 1]++;
    for (int v = 0; v < nv; v++) off[v + 1] += off[v];
    for (int v = 0; v < nv; v++) pos[v] = off[v];
    for (int t = 0; t < nt; t++)
        for (int j = 0; j < 3; j++)
            if (MK_FM_FIRST_(T + 3 * (size_t)t, j)) inc[pos[T[3 * (size_t)t + j]]++] = t;
#undef MK_FM_FIRST_
    mk_vheap_ H = {hh, pos, 0, dist};
    for (int v = 0; v < nv; v++) dist[v] = INFINITY, pos[v] = -1;
    mk_vheap_seed_(&H, ns, src, d0, dist, NULL);
    int reached = 0;
    while (H.n) {
        if (dist[H.h[0]] > dmax) { mk_vheap_drop_(&H, dist, NULL, NULL); break; }
        const int u = mk_vheap_pop_(&H);
        pos[u] = -2, reached++;
        for (int q = off[u]; q < off[u + 1]; q++) {
            const int *c = T + 3 * (size_t)inc[q];
            const int iu = c[0] == u ? 0 : c[1] == u ? 1 : 2;
            for (int s = 1; s <= 2; s++) {
                const int x = c[(iu + s) % 3], y = c[(iu + 3 - s) % 3];
                if (x == u || pos[x] == -2) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 777
                double nd = INFINITY; /* planted fault: no edge update */
#else
                double nd = dist[u] + mk_edge_len_(V, u, x);
#endif
                if (y != u && y != x && pos[y] == -2) {
                    const int A = u < y ? u : y, B = u < y ? y : u;
                    nd = fmin(nd, mk_fm_tri_(V + 3 * (size_t)x, V + 3 * (size_t)A, V + 3 * (size_t)B, dist[A], dist[B]));
                }
                if (nd < dist[x]) dist[x] = nd, mk_vheap_push_(&H, x);
            }
        }
    }
    free(mem);
    return reached;
}
#endif
