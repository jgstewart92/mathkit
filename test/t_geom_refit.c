/* Moving triangle meshes: every box against the coordinates of all its descendant triangles, and query answers
   against a fresh build on the same moved vertices, including ties and crossings. */
#include "../include/mk_geom.h"
#include "t.h"
#include <float.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static void descendant_range(const mk_bvh *b, int node, double lo[3], double hi[3])
{
    const mk_bvh_node *n = &b->node[node];
    if (!n->count) {
        descendant_range(b, n->first, lo, hi);
        descendant_range(b, n->first + 1, lo, hi);
        return;
    }
    for (int i = n->first; i < n->first + n->count; i++)
        for (int j = 0; j < 3; j++) {
            const int v = b->T[3 * b->tri[i] + j];
            for (int k = 0; k < 3; k++) {
                const double x = b->V[3 * v + k];
                if (x < lo[k]) lo[k] = x;
                if (x > hi[k]) hi[k] = x;
            }
        }
}
static int exact_boxes(const mk_bvh *b)
{
    for (int n = 0; n < b->nnode; n++) {
        double lo[3] = {DBL_MAX, DBL_MAX, DBL_MAX}, hi[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
        descendant_range(b, n, lo, hi);
        for (int k = 0; k < 3; k++)
            if (b->node[n].box.lo[k] != lo[k] || b->node[n].box.hi[k] != hi[k]) return 0;
    }
    return 1;
}
static void empty_and_refusals(void)
{
    mk_bvh b = {0};
    CHECK(mk_bvh_refit(NULL) == -1, "null tree refused");
    CHECK(mk_bvh_refit(&b) == -1, "unbuilt tree refused");
    if (mk_bvh_build(&b, NULL, NULL, 0)) { CHECK(0, "empty build"); return; }
    const mk_bvh_node empty = b.node[0];
    CHECK(mk_bvh_refit(&b) == 0 && !memcmp(&empty, b.node, sizeof empty), "built empty tree retains its empty root");
    mk_bvh_free(&b);
    CHECK(mk_bvh_refit(&b) == -1, "freed tree refused");

    double v[9 * 3 + 3] = {0,0,0, 0,1,0, 1,0,0, 3,0,0, 3,1,0, 4,0,0, 1,1,0, 2,0,0, 2,0,1,
                            (double)NAN, (double)INFINITY, -(double)INFINITY};
    const int t[] = {0,1,2, 3,4,5, 6,7,8};
    if (mk_bvh_build(&b,v,t,3)) { CHECK(0, "three-triangle build"); return; }
    const mk_bvh_node saved = b.node[0];
    mk_bvh q = b;
    q.V = NULL;
    int missing = mk_bvh_refit(&q) == -1;
    q = b; q.T = NULL; missing &= mk_bvh_refit(&q) == -1;
    q = b; q.node = NULL; missing &= mk_bvh_refit(&q) == -1;
    q = b; q.tri = NULL; missing &= mk_bvh_refit(&q) == -1;
    q = b; q.nt = -1; missing &= mk_bvh_refit(&q) == -1;
    q = b; q.nnode = 0; missing &= mk_bvh_refit(&q) == -1;
    CHECK(missing && !memcmp(&saved, b.node, sizeof saved), "missing mesh or tree storage and invalid counts refused");
    const double bad[] = {(double)NAN, (double)INFINITY, -(double)INFINITY};
    int refused = 1, intact = 1;
    for (int i = 0; i < 27; i++) {
        const double old = v[i];
        for (int j = 0; j < 3; j++) {
            v[i] = bad[j];
            refused &= mk_bvh_refit(&b) == -1;
            intact &= !memcmp(&saved, b.node, sizeof saved);
            b.node[0] = saved;
        }
        v[i] = old;
    }
    CHECK(refused, "NaN and either infinity in every referenced coordinate refused");
    CHECK(intact, "bounds unchanged on refusal");
    v[0] = -DBL_MAX; v[3] = DBL_MAX; v[8] = DBL_TRUE_MIN;
    CHECK(mk_bvh_refit(&b) == 0 && exact_boxes(&b), "repair succeeds with finite extremes and unused nonfinite vertices");
    mk_bvh_free(&b);
}

static void tied_queries(void)
{
    enum { NT = 12 };
    double v[9*NT];
    int t[3*NT];
    for (int i = 0; i < NT; i++)
        for (int j = 0; j < 3; j++) {
            t[3*i + j] = 3*i + j;
            v[9*i + 3*j] = 2*i + (j == 1);
            v[9*i + 3*j+1] = j == 2;
            v[9*i + 3*j+2] = 0;
        }
    mk_bvh b, fresh;
    if (mk_bvh_build(&b,v,t,NT)) { CHECK(0, "tie build"); return; }
    memcpy(v+9*(NT-1),v,9*sizeof(double));
    const double p[] = {0.25,0.25,2}, d[] = {0,0,-1};
    if (mk_bvh_build(&fresh,v,t,NT)) { CHECK(0, "tie rebuild"); mk_bvh_free(&b); return; }
    int good = mk_bvh_refit(&b) == 0;
    for (int i = 0; i < 2; i++) {
        const mk_bvh *tree = i ? &fresh : &b;
        double hit, bary[3], q[3];
        int tr;
        good &= mk_bvh_first_hit(tree,p,d,0,4,&hit,bary) == 0 && hit == 2 && bary[0] == 0.5;
        good &= mk_bvh_nearest(tree,p,9,&tr,q) == 4 && tr == 0 && q[2] == 0;
    }
    CHECK(good, "coincident triangles in different original leaves tie to the lower index");
    mk_bvh_free(&fresh); mk_bvh_free(&b);
}

enum { NSOLID = 12, NT = 4*NSOLID };
static void moving_meshes(void)
{
    /* Separately indexed tetrahedra start in a row. Each move clusters, intersects, and distorts the solids. */
    const double corner[4][3] = {{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    const int face[4][3] = {{0,2,1},{0,1,3},{1,2,3},{2,0,3}};
    int t[3*NT];
    double v[12*NSOLID], centre[NSOLID][3];
    for (int h = 0; h < NSOLID; h++)
        for (int j = 0; j < 4; j++)
            for (int k = 0; k < 3; k++) {
                v[12*h+3*j+k] = corner[j][k] + (k == 0 ? 3*h : 0);
                /* Interleave face IDs across solids so omitting the leaf permutation changes its bounds. */
                const int id = 13*(4*h+j) % NT;
                t[3*id+k] = 4*h+face[j][k];
            }
    mk_bvh b;
    if (mk_bvh_build(&b,v,t,NT)) { CHECK(0, "moving mesh build"); return; }
    const mk_bvh original = b;
    mk_bvh_node nodes[2*NT+1], fitted[2*NT+1];
    int perm[NT];
    const size_t nb = (size_t)b.nnode*sizeof(*nodes);
    memcpy(nodes,b.node,nb); memcpy(perm,b.tri,sizeof perm);
    unsigned char mark[NT];
    for (int i = 0; i < NT; i++) mark[i] = i%4 == 2;
    int ok = 1, boxes = 1, topology = 1, rays = 1, near = 1, inside = 1, cross = 1, bytes = 1;
    int hits = 0, misses = 0, found = 0, clipped = 0, in = 0, out = 0, changed = 0;
    long intersections = 0;
#ifdef _OPENMP
    const int save_threads = omp_get_max_threads();
#endif
    for (int frame = 0; frame < 10; frame++) {
        for (int h = 0; h < NSOLID; h++)
            for (int k = 0; k < 3; k++) {
                const double offset = 1.5*t_rand(), scale = 1.1 + 0.3*t_rand();
                centre[h][k] = 0;
                for (int j = 0; j < 4; j++) {
                    double x = offset + scale*corner[j][k] + 0.1*t_rand();
                    v[12*h+3*j+k] = x; centre[h][k] += 0.25*x;
                }
            }
        mk_bvh fresh;
        if (mk_bvh_build(&fresh,v,t,NT)) { ok = 0; break; }
        changed += fresh.nnode != b.nnode || memcmp(fresh.tri,b.tri,sizeof perm) != 0;
        for (int rep = 0; rep < 3; rep++) {
#ifdef _OPENMP
            static const int threads[] = {1,2,12};
            omp_set_num_threads(threads[rep]);
#endif
            memcpy(b.node,nodes,nb);
            ok &= mk_bvh_refit(&b) == 0;
            if (!rep) memcpy(fitted,b.node,nb);
            else bytes &= !memcmp(fitted,b.node,nb);
        }
        boxes &= exact_boxes(&b);
        topology &= b.node == original.node && b.tri == original.tri && b.nt == NT && b.nnode == original.nnode &&
                    b.V == v && b.T == t && !memcmp(perm,b.tri,sizeof perm);
        for (int n = 0; n < b.nnode; n++)
            topology &= b.node[n].first == nodes[n].first && b.node[n].count == nodes[n].count;
        for (int j = 0; j < 300; j++) {
            double o[3], d[3], p[3];
            for (int k = 0; k < 3; k++) { o[k] = 2*t_rand(); d[k] = 0.2*t_rand(); p[k] = 2*t_rand(); }
            o[2] = 3; d[2] = -1;
            if (j%5 == 0) memcpy(p,centre[j%NSOLID],sizeof p);
            double hit[2] = {-1,-1}, bary[2][3] = {{-1,-1,-1},{-1,-1,-1}};
            const int a = mk_bvh_first_hit(&b,o,d,0,8,&hit[0],bary[0]);
            const int c = mk_bvh_first_hit(&fresh,o,d,0,8,&hit[1],bary[1]);
            rays &= a == c && !memcmp(hit,hit+1,sizeof *hit) && !memcmp(bary[0],bary[1],sizeof bary[0]);
            rays &= mk_bvh_any_hit(&b,o,d,0,8) == (c >= 0);
            rays &= mk_bvh_count_hits(&b,o,d) == mk_bvh_count_hits(&fresh,o,d);
            if (c >= 0) hits++; else misses++;
            const double limit = j%3 ? DBL_MAX : 0.01;
            int tr1, tr2;
            double q[2][3] = {{-1,-1,-1},{-1,-1,-1}};
            double d1 = mk_bvh_nearest(&b,p,limit,&tr1,q[0]);
            double d2 = mk_bvh_nearest(&fresh,p,limit,&tr2,q[1]);
            near &= tr1 == tr2 && !memcmp(&d1,&d2,sizeof d1) && !memcmp(q[0],q[1],sizeof q[0]);
            if (tr2 >= 0) found++; else clipped++;
            const int i1 = mk_bvh_inside(&b,p), i2 = mk_bvh_inside(&fresh,p);
            inside &= i1 == i2;
            if (i2) in++; else out++;
        }
        long all = 0, selected = 0;
        for (int i = 0; i < NT; i++)
            for (int j = i+1; j < NT; j++) {
                int pair = mk_tri_cross(v,t+3*i,t+3*j);
                all += pair; selected += pair && (mark[i] || mark[j]);
            }
        cross &= mk_bvh_crossings(&b,NULL) == all && mk_bvh_crossings(&fresh,NULL) == all &&
                 mk_bvh_crossings(&b,mark) == selected && mk_bvh_crossings(&fresh,mark) == selected;
        intersections += all;
        mk_bvh_free(&fresh);
    }
#ifdef _OPENMP
    omp_set_num_threads(save_threads);
#endif
    CHECK(ok && changed == 10, "ten random moves refit; fresh builds choose a different layout");
    CHECK(boxes, "every node has the extrema of all and only its descendant triangles");
    CHECK(topology, "allocations, tree links, leaf ranges and triangle permutation kept");
    CHECK(bytes, "refit repeats the same node bytes at each thread setting");
    CHECK(rays && hits > 100 && misses > 100, "3000 moved-mesh rays: first hit, barycentrics, any hit and hit count agree");
    CHECK(near && found > 100 && clipped > 100, "3000 nearest queries agree in distance bits, face, point and cutoff");
    CHECK(inside && in > 100 && out > 100, "3000 inside queries agree on interiors and exteriors");
    CHECK(cross && intersections > 0, "all and marked crossing pairs match brute force and each fresh build");
    memcpy(fitted,b.node,nb);
    v[0] += 10; v[12*NSOLID-1] = (double)NAN;
    CHECK(mk_bvh_refit(&b) == -1 && !memcmp(fitted,b.node,nb), "late nonfinite vertex leaves every node unchanged");
    mk_bvh_free(&b);
}
int main(void)
{
    empty_and_refusals();
    tied_queries();
    moving_meshes();
    return wrong;
}
