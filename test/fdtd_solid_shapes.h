/* closed triangle meshes for the automatic grid's tests: prisms, tubes and boxes, turned and moved */
#ifndef FDTD_SOLID_SHAPES_H
#define FDTD_SOLID_SHAPES_H
#include <math.h>
#include <string.h>
enum { SOLID_MAX = 1024 };
typedef struct { double v[3*SOLID_MAX]; int t[6*SOLID_MAX], nv, nt; } solid;

static inline void solid_tri(solid *s, int a, int b, int c) { int *t = s->t + 3*s->nt++; t[0] = a, t[1] = b, t[2] = c; }
static inline void solid_quad(solid *s, int a, int b, int c, int d) { solid_tri(s,a,b,c); solid_tri(s,a,c,d); }

/* n-sided prism between z0 and z1 about (x,y), a tube when inner > 0; radii to the corners, the first at angle start */
static inline void solid_ring(solid *s, int n, double inner, double outer, double x, double y, double z0, double z1, double start)
{
    int base = s->nv, rings = inner > 0 ? 2 : 1;
    for (int r = 0; r < rings; ++r) for (int top = 0; top < 2; ++top) for (int k = 0; k < n; ++k) {
        double a = start+6.28318530717958647692*k/n, q = r ? inner : outer, *p = s->v+3*s->nv++;
        p[0] = x+q*cos(a), p[1] = y+q*sin(a), p[2] = top ? z1 : z0;
    }
    int lo = base, hi = base+n, li = base+2*n, ti = base+3*n;
    for (int k = 0; k < n; ++k) {
        int m = (k+1)%n;
        solid_quad(s,lo+k,lo+m,hi+m,hi+k);
        if (rings == 2) {
            solid_quad(s,li+m,li+k,ti+k,ti+m);
            solid_quad(s,lo+m,lo+k,li+k,li+m);
            solid_quad(s,hi+k,hi+m,ti+m,ti+k);
        } else if (k && m) {
            solid_tri(s,lo,lo+m,lo+k);
            solid_tri(s,hi,hi+k,hi+m);
        }
    }
}

/* out 1: a surface facing out; -1: a cavity's, facing in */
static inline void solid_box(solid *s, const double lo[3], const double hi[3], int out)
{
    static const int face[6][4] = {{0,2,3,1},{4,5,7,6},{0,1,5,4},{2,6,7,3},{0,4,6,2},{1,3,7,5}}; /* bit 0 x, 1 y, 2 z */
    int base = s->nv;
    for (int k = 0; k < 8; ++k) for (int a = 0; a < 3; ++a) s->v[3*(base+k)+a] = k>>a&1 ? hi[a] : lo[a];
    s->nv += 8;
    for (int f = 0; f < 6; ++f) {
        const int *q = face[f];
        if (out > 0) solid_quad(s,base+q[0],base+q[1],base+q[2],base+q[3]);
        else solid_quad(s,base+q[3],base+q[2],base+q[1],base+q[0]);
    }
}

/* turn by angles a about z then b about x, then move */
static inline void solid_turn(solid *s, double a, double b, double x, double y, double z)
{
    for (int k = 0; k < s->nv; ++k) {
        double *p = s->v+3*k, q[3] = {cos(a)*p[0]-sin(a)*p[1], sin(a)*p[0]+cos(a)*p[1], p[2]};
        p[0] = q[0]+x, p[1] = cos(b)*q[1]-sin(b)*q[2]+y, p[2] = sin(b)*q[1]+cos(b)*q[2]+z;
    }
}
#define SOLID_SHAPE(s,m,rank) {.kind=MK_FDTD_AUTO_MESH,.material=m,.priority=rank,.vertices=(s)->v,.triangles=(s)->t,.nv=(s)->nv,.nt=(s)->nt}
#endif
