/* mathkit: indexed topology for flattening a triangulated disk. Header only, C23.
   Faces meet along indexed edges. Distinct vertex indices may occupy the same position along a cut.
   The first face sets the winding. Other faces retain their indices and first corner, with corners 1 and 2
   interchanged when necessary. Halfedge 3*f+k runs from corner k to (k+1)%3, twin is the reverse halfedge
   (-1 on the rim), order is a breadth-first traversal of the faces, and boundary lists the rim vertices once
   in induced order, starting at the smallest index. Every vertex must be used. A disk has one path or cycle of
   incident faces per vertex, is connected and orientable, has one boundary, and has Euler characteristic one. */
#ifndef MK_FLAT_TOPO_H
#define MK_FLAT_TOPO_H
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>

enum {
    MK_FLAT_OK = 0, MK_FLAT_ARGUMENT, MK_FLAT_MEMORY, MK_FLAT_DEGENERATE, MK_FLAT_NONMANIFOLD,
    MK_FLAT_DISCONNECTED, MK_FLAT_NONORIENTABLE, MK_FLAT_BOUNDARY, MK_FLAT_GENUS, MK_FLAT_SOLVE,
    MK_FLAT_RANGE, MK_FLAT_CLOSED
};

static inline const char *mk_flat_reason(int status)
{
    switch (status) {
    case MK_FLAT_OK: return "success";
    case MK_FLAT_ARGUMENT: return "invalid argument, index or unused vertex";
    case MK_FLAT_MEMORY: return "allocation failed";
    case MK_FLAT_DEGENERATE: return "degenerate triangle";
    case MK_FLAT_NONMANIFOLD: return "nonmanifold edge or vertex, or repeated face";
    case MK_FLAT_DISCONNECTED: return "disconnected patches";
    case MK_FLAT_NONORIENTABLE: return "surface cannot be consistently oriented";
    case MK_FLAT_BOUNDARY: return "surface has several boundary loops";
    case MK_FLAT_GENUS: return "surface has a handle";
    case MK_FLAT_SOLVE: return "flattening solve failed";
    case MK_FLAT_RANGE: return "size or number out of range";
    case MK_FLAT_CLOSED: return "surface is closed";
    default: return "unknown flattening status";
    }
}

typedef struct {
    int *tri, *twin, *order, *boundary;
    int nb;
} mk_flat_topo_;

static inline void mk_flat_topo_free_(mk_flat_topo_ *s)
{
    if (!s) return;
    free(s->tri); free(s->twin); free(s->order); free(s->boundary);
    *s = (mk_flat_topo_){0};
}

static inline int mk_flat_he_next_(int h) { return h % 3 == 2 ? h - 2 : h + 1; }
static inline int mk_flat_he_prev_(int h) { return h % 3 == 0 ? h + 2 : h - 1; }
typedef struct { int lo, hi, half; } mk_flat_edge_;

static inline int mk_flat_edge_cmp_(const void *a, const void *b)
{
    const mk_flat_edge_ *x = a, *y = b;
    if (x->lo != y->lo) return x->lo < y->lo ? -1 : 1;
    return (x->hi > y->hi) - (x->hi < y->hi);
}

static inline int mk_flat_pairs_(int nv, int nh, const int *tri, int *twin, mk_flat_edge_ *e)
{
    for (int h = 0; h < nh; h++) {
        const int a = tri[h], b = tri[mk_flat_he_next_(h)];
        if (a < 0 || a >= nv) return MK_FLAT_ARGUMENT;
#if !defined(MK_MUTATE) || MK_MUTATE != 3550
        if (a == b) return MK_FLAT_DEGENERATE;
#endif
        e[h] = (mk_flat_edge_){a < b ? a : b, a < b ? b : a, h};
        twin[h] = -1;
    }
    qsort(e, (size_t)nh, sizeof *e, mk_flat_edge_cmp_);
    for (int i = 0; i < nh;) {
        int j = i + 1;
        while (j < nh && e[i].lo == e[j].lo && e[i].hi == e[j].hi) j++;
        if (j - i > 2) {
#if defined(MK_MUTATE) && MK_MUTATE == 3552
            return MK_FLAT_BOUNDARY; /* an overused edge mistaken for a regular open edge */
#else
            return MK_FLAT_NONMANIFOLD;
#endif
        }
        if (j - i == 2) {
            const int h = e[i].half, other = e[i + 1].half;
            twin[h] = other;
            twin[other] = h;
        }
        i = j;
    }
#if !defined(MK_MUTATE) || MK_MUTATE != 3553
    for (int h = 0; h < nh; h += 3) {
        const int a = twin[h], b = twin[h + 1];
        if (a >= 0 && b >= 0 && a / 3 == b / 3) return MK_FLAT_NONMANIFOLD;
    }
#endif
    return MK_FLAT_OK;
}

static inline int mk_flat_orient_(int nf, const int *tri, mk_flat_topo_ *s, unsigned char *winding, int *pieces)
{
    int end = 0;
    for (int root = 0; root < nf; root++) {
        if (winding[root]) continue;
        int front = end;
        (*pieces)++;
        winding[root] = 1;
        s->order[end++] = root;
        while (front < end) {
            const int f = s->order[front++];
            for (int k = 0; k < 3; k++) {
                const int h = 3 * f + k, q = s->twin[h];
                if (q < 0) continue;
                const int g = q / 3;
#if defined(MK_MUTATE) && MK_MUTATE == 3546
                const int want = winding[f]; /* assume adjacent faces already have opposite edge directions */
#else
                const int want = tri[h] == tri[q] ? 3 - winding[f] : winding[f];
#endif
                if (!winding[g]) {
                    if (end == nf) return MK_FLAT_NONMANIFOLD;
                    winding[g] = (unsigned char)want;
                    s->order[end++] = g;
                }
#if !defined(MK_MUTATE) || MK_MUTATE != 3556
                else if (winding[g] != want) return MK_FLAT_NONORIENTABLE;
#endif
            }
        }
    }
    for (int h = 0; h < 3 * nf; h++) {
        const int q = s->twin[h];
        if (q >= 0 && winding[q / 3] == 2) s->twin[h] = q - (q % 3) + 2 - (q % 3);
    }
    for (int f = 0; f < nf; f++) {
        const int h = 3 * f, rev = winding[f] == 2;
        s->tri[h] = tri[h];
        s->tri[h + 1] = tri[h + (rev ? 2 : 1)];
        s->tri[h + 2] = tri[h + (rev ? 1 : 2)];
        if (rev) {
            const int q = s->twin[h];
            s->twin[h] = s->twin[h + 2];
            s->twin[h + 2] = q;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 3547
        s->order[f] = f; /* storage order instead of traversal order */
#endif
    }
    return MK_FLAT_OK;
}

static inline int mk_flat_links_(int nv, int nh, const mk_flat_topo_ *s, int *head, int *degree, int *rim)
{
    for (int v = 0; v < nv; v++) head[v] = -1;
    for (int h = 0; h < nh; h++) {
        const int v = s->tri[h];
        if (head[v] < 0 || s->twin[h] < 0) head[v] = h;
        degree[v]++;
    }
    for (int v = 0; v < nv; v++) {
        const int start = head[v];
        if (start < 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 3551
            continue; /* an isolated vertex left in the patch */
#else
            return MK_FLAT_ARGUMENT;
#endif
        }
        if (s->twin[start] < 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 3548
            *rim = v;
#else
            if (*rim < 0) *rim = v;
#endif
        }
#if !defined(MK_MUTATE) || MK_MUTATE != 3554
        /* Walk the link from its boundary end, or from any corner on an interior cycle. One visit must reach
           every incident face; edge multiplicity and even the Euler characteristic alone miss pinched vertices. */
        int h = start, n = 0;
        do {
            if (s->tri[h] != v || n == degree[v]) return MK_FLAT_NONMANIFOLD;
            n++;
            h = s->twin[mk_flat_he_prev_(h)];
        } while (h >= 0 && h != start);
        if (n != degree[v] || ((h < 0) != (s->twin[start] < 0))) return MK_FLAT_NONMANIFOLD;
#endif
    }
    return MK_FLAT_OK;
}

/* out starts zeroed or holds a previous successful call; a refusal leaves it untouched. */
static inline int mk_flat_topology_(int nv, int nf, const int *tri, mk_flat_topo_ *out)
{
    if (!out || !tri || nv < 3 || nf < 1) return MK_FLAT_ARGUMENT;
    if (nf > INT_MAX / 3) return MK_FLAT_RANGE;
    const int nh = 3 * nf;
    if (nv > nh) return MK_FLAT_ARGUMENT;
    if ((size_t)nh > SIZE_MAX / sizeof(mk_flat_edge_)) return MK_FLAT_RANGE;

    mk_flat_topo_ s = {0};
    mk_flat_edge_ *edges = malloc((size_t)nh * sizeof *edges);
    unsigned char *winding = calloc((size_t)nf, sizeof *winding);
    int *head = malloc((size_t)nv * sizeof *head), *degree = calloc((size_t)nv, sizeof *degree);
    int pieces = 0, rim = -1, rc = MK_FLAT_MEMORY;
    s.tri = malloc((size_t)nh * sizeof *s.tri);
    s.twin = malloc((size_t)nh * sizeof *s.twin);
    s.order = malloc((size_t)nf * sizeof *s.order);
    if (!edges || !winding || !head || !degree || !s.tri || !s.twin || !s.order) goto done;
    rc = mk_flat_pairs_(nv, nh, tri, s.twin, edges);
    if (rc != MK_FLAT_OK) goto done;
    rc = mk_flat_orient_(nf, tri, &s, winding, &pieces);
    if (rc != MK_FLAT_OK) goto done;
    rc = mk_flat_links_(nv, nh, &s, head, degree, &rim);
    if (rc != MK_FLAT_OK) goto done;
#if !defined(MK_MUTATE) || MK_MUTATE != 3555
    if (pieces != 1) { rc = MK_FLAT_DISCONNECTED; goto done; }
#endif
    if (rim < 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 3557
        rc = MK_FLAT_BOUNDARY;
#else
        rc = MK_FLAT_CLOSED;
#endif
        goto done;
    }
    for (int h = 0; h < nh; h++) s.nb += s.twin[h] < 0;
    s.boundary = malloc((size_t)s.nb * sizeof *s.boundary);
    if (!s.boundary) { rc = MK_FLAT_MEMORY; goto done; }
    int v = rim, count = 0;
    do {
        s.boundary[count++] = v;
        v = s.tri[mk_flat_he_next_(head[v])];
    } while (v != rim && count < s.nb);
#if !defined(MK_MUTATE) || MK_MUTATE != 3558
    if (count != s.nb || v != rim) { rc = MK_FLAT_BOUNDARY; goto done; }
#endif
#if !defined(MK_MUTATE) || MK_MUTATE != 3559
    if ((int64_t)nv + nf - ((int64_t)nh + s.nb) / 2 != 1) { rc = MK_FLAT_GENUS; goto done; }
#endif
    mk_flat_topo_free_(out);
    *out = s;
    s = (mk_flat_topo_){0};
done:
#if defined(MK_MUTATE) && MK_MUTATE == 3549
    if (rc == MK_FLAT_MEMORY) out->nb = 0; /* lose the old rim on allocation failure */
#endif
    free(edges); free(winding); free(head); free(degree);
    mk_flat_topo_free_(&s);
    return rc;
}

#endif
