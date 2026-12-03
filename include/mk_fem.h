/* mathkit: P1 finite elements on oriented triangles in 3-D or positive tetrahedra. mk_fem_init copies cell indices
   and builds a fixed CSR pattern. mk_fem_assemble rebuilds its values, without allocation, for the supplied geometry.
   L is the symmetric negative stiffness, M the consistent mass, lump the barycentric (row-sum) mass. M u' = L u.
   Open boundaries carry natural zero flux. Isolated vertices have zero mass. To impose zero Dirichlet values restrict
   BOTH matrices to free rows and columns. The matrices share their pattern: release the whole object with mk_fem_free.
   For a simplex of measure v with k vertices, M_ij = v (1 + delta_ij)/(k (k+1)), lump_i = v/k. Thus positive lumped
   weights integrate constants exactly, even on obtuse elements. L_ij = -v grad(N_i)^T D grad(N_j). For triangles
   with D = I this gives half the cotangent opposite edge ij; an obtuse angle can make an off-diagonal negative,
   while -L is still positive semidefinite. See Meyer et al., Discrete Differential-Geometry Operators (2003), Eq. 5;
   Long Chen, Programming of Finite Element Methods in MATLAB, sections 3 and 4 (simplex assembly and quadrature).
   Persistent storage, besides the struct: 20 bytes per CSR entry, 12 per vertex (plus the row pointer's last int),
   and 4 k (k+1) bytes per element. Initialization also sorts n + k(k-1)ne triplets through mk_csr_from_triplets.
   Header only; double precision, LP64. */
#ifndef MK_FEM_H
#define MK_FEM_H
#include "mk_sparse.h"
#include "mk_vec.h"

typedef struct {
    mk_csr L, M;
    double *lump;
    int k, ne, *cell, *slot;
} mk_fem;

static inline void mk_fem_free(mk_fem *p)
{
    if (p) {
        mk_csr_free(&p->L);
        free(p->M.val);
        free(p->lump);
        free(p->cell);
        free(p->slot);
        *p = (mk_fem){0};
    }
}

/* Start with an empty object. k=3 or 4; cell[k*ne] in local order. Repeated indices, out-of-range indices, and
   triangle edges traversed twice in the same direction (inconsistent winding or nonmanifold edge) are refused.
   A boundary edge is valid. The relative winding test does not prescribe the absolute normal of a component.
   Returns 0 or -1 (also invalid size, n+k(k-1)ne > INT_MAX, or no memory). On failure p is empty. Both public calls
   put the first bad element's zero-based index in optional bad; -1 means no identified element. */
static inline int mk_fem_init(mk_fem *p, int n, int k, int ne, const int *cell, int *bad)
{
    if (bad) *bad = -1;
    if (!p) return -1;
    *p = (mk_fem){0};
    if ((k != 3 && k != 4) || n < 0 || ne < 0 || (ne && !cell)) return -1;
    const long nt = n + (long)k * (k - 1) * ne;
    if (nt > INT_MAX) return -1;
    const size_t nc = (size_t)k * ne;
    for (int f = 0; f < ne; f++) {
        const int *v = cell + (size_t)k * f;
        int b = 0;
        for (int i = 0; i < k; i++) {
            b |= v[i] < 0 || v[i] >= n;
            for (int j = 0; j < i; j++) b |= v[i] == v[j];
        }
        if (b) { /* the first bad element: a winding fault among the valid triangles before f comes first */
            int w = -1;
            if (k == 3 && f > 1 && !mk_fem_init(p, n, 3, f, cell, &w)) mk_fem_free(p), w = -1;
#if defined(MK_MUTATE) && MK_MUTATE == 2868
            w = -1; /* planted fault: this element reported before a winding fault among the triangles before it */
#endif
            if (bad) *bad = w >= 0 ? w : f;
            return -1;
        }
    }
    const size_t count = (size_t)(nt ? nt : 1);
    int *ij = malloc(2 * count * sizeof *ij);
    double *zero = calloc(count, sizeof *zero);
    if (!ij || !zero) { free(ij); free(zero); return -1; }
    int *col = ij + count;
    int t = 0;
    for (int i = 0; i < n; i++, t++) ij[t] = col[t] = i;
    for (int f = 0; f < ne; f++) {
        const int *v = cell + (size_t)k * f;
        for (int i = 0; i < k; i++)
            for (int j = 0; j < k; j++)
                if (i != j) { ij[t] = v[i]; col[t++] = v[j]; }
    }
    const int rc = mk_csr_from_triplets(&p->L, n, nt, ij, col, zero);
    free(ij); free(zero);
    if (rc) return -1;
    const int nnz = p->L.rowptr[n];
    p->M = (mk_csr){n, p->L.rowptr, p->L.col, calloc((size_t)(nnz ? nnz : 1), sizeof(double))};
    p->cell = malloc((nc ? nc : 1) * sizeof *p->cell);
    p->slot = malloc((nc ? nc * k : 1) * sizeof *p->slot);
    p->lump = calloc((size_t)(n ? n : 1), sizeof *p->lump);
    if (!p->M.val || !p->cell || !p->slot || !p->lump) { mk_fem_free(p); return -1; }
    p->k = k;
    p->ne = ne;
    if (nc) memcpy(p->cell, cell, nc * sizeof *cell);
    for (int f = 0; f < ne; f++) {
        const int *v = p->cell + (size_t)k * f;
        int *slot = p->slot + (size_t)k * k * f;
        for (int i = 0; i < k; i++) {
            for (int j = 0; j < k; j++) {
                int lo = p->L.rowptr[v[i]], hi = p->L.rowptr[v[i] + 1];
                while (lo < hi) {
                    const int m = lo + (hi - lo) / 2;
                    if (p->L.col[m] < v[j]) lo = m + 1; else hi = m;
                }
                slot[k * i + j] = lo;
            }
            if (k == 3) {
                const int e = slot[3 * i + (i + 1) % 3];
#if !(defined(MK_MUTATE) && MK_MUTATE == 2700)
                if (p->L.val[e] != 0) { if (bad) *bad = f; mk_fem_free(p); return -1; }
#endif
                p->L.val[e] = 1;
            }
        }
    }
    memset(p->L.val, 0, (size_t)nnz * sizeof *p->L.val);
    return 0;
}

static inline mk_v3 mk_fem_v_(const double *v) { return mk_v3_make(v[0], v[1], v[2]); }

/* Keep cross products, dot products and intermediate powers of lengths in range. The ordinary size path has no
   scaling. The final measure/entry must still be representable; an unresolvable area, volume or weight is refused. */
static inline int mk_fem_scale_(mk_v3 *e, int n)
{
    double m = 0;
    for (int i = 0; i < n; i++) m = fmax(m, fmax(fabs(e[i].x), fmax(fabs(e[i].y), fabs(e[i].z))));
    if (m == 0 || !isfinite(m) || (m >= 0x1p-150 && m <= 0x1p150)) return 0;
    const int s = ilogb(m);
    for (int i = 0; i < n; i++) e[i] = mk_v3_make(scalbn(e[i].x, -s), scalbn(e[i].y, -s), scalbn(e[i].z, -s));
    return s;
}

/* Compare d01^2 <= d00*d11 for finite nonnegative diagonals. Scaled products avoid overflow at either extreme.
   Rounded products can coincide for an indefinite tensor; their exact product remainders then decide the sign. */
static inline int mk_fem_psd_(double d00, double d01, double d11)
{
    if (d01 == 0) return 1;
    if (d00 == d11) return fabs(d01) <= d00;
    if (d00 == 0 || d11 == 0) return 0;
    int ex, ey, ez;
    double a = frexp(d00, &ex);
    const double b = frexp(fabs(d01), &ey), c = frexp(d11, &ez);
    const int e = ex + ez - 2 * ey;
    if (e >= 2) return 1;
    if (e <= -2) return 0;
    a = scalbn(a, e);
    const double ac = a*c, bb = b*b;
    return ac != bb ? ac > bb : fma(a, c, -ac) >= fma(b, b, -bb);
}

static inline int mk_fem_tri_(const mk_v3 *e, int s, const double *d, const double *normal, double *measure, double *w)
{
    const mk_v3 a = e[0], b = e[1], z = mk_v3_cross(a, b);
    const double area2 = mk_v3_len(z);
    if (!(area2 > 0) || !isfinite(area2)) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 2718
    (void)s;
    *measure = 0.5 * area2; /* rescaling the coordinates forgotten */
#else
    *measure = scalbn(0.5 * area2, 2 * s);
#endif
    if (normal) {
        const mk_v3 r = mk_fem_v_(normal);
        if (!isfinite(r.x) || !isfinite(r.y) || !isfinite(r.z)) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2701)
        if (!(mk_v3_dot(z, mk_v3_norm(r)) > 0)) return -1;
#endif
    }
    if (d) {
        if (!isfinite(d[0]) || !isfinite(d[1]) || !isfinite(d[2]) || d[0] < 0 || d[2] < 0) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2702)
        if (!mk_fem_psd_(d[0], d[1], d[2])) return -1;
#endif
    }
    if (!d || (d[1] == 0 && d[0] == d[2])) {
#if defined(MK_MUTATE) && MK_MUTATE == 2719
        const double c = 1;
#else
        const double c = d ? d[0] : 1;
#endif
        const mk_v3 ba = mk_v3_sub(b, a);
#if defined(MK_MUTATE) && MK_MUTATE == 2703
        const double factor = 1.0;
#else
        const double factor = 0.5;
#endif
        w[0] = c * (factor * (mk_v3_dot(b, ba) / area2));
        w[1] = c * (factor * (-mk_v3_dot(a, ba) / area2));
        w[2] = c * (factor * (mk_v3_dot(a, b) / area2));
#if defined(MK_MUTATE) && MK_MUTATE == 2704
        for (int j = 0; j < 3; j++) w[j] = fabs(w[j]);
#endif
    } else {
        /* In the positively oriented orthonormal frame a=(ax,0), b=(bx,by), these rows are twice the area times
           the shape gradients. Use the same off-diagonal bilinear form in both CSR triangles. */
        const double ax = mk_v3_len(a), by = area2 / ax;
#if defined(MK_MUTATE) && MK_MUTATE == 2720
        const double bx = 0; /* assume a right angle at the first vertex */
#else
        const double bx = mk_v3_dot(a, b) / ax;
#endif
        const double gx[3] = {-by, by, 0}, gy[3] = {bx - ax, -bx, ax};
        int q = 0;
        for (int i = 0; i < 3; i++)
            for (int j = i + 1; j < 3; j++) {
#if defined(MK_MUTATE) && MK_MUTATE == 2705
                const double cross = 0;
#else
                const double cross = d[1] * (gx[i] * gy[j] + gy[i] * gx[j]);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2706
                const double yy = d[0];
#else
                const double yy = d[2];
#endif
                w[q++] = -0.5 * ((d[0] * gx[i] * gx[j] + cross + yy * gy[i] * gy[j]) / area2);
            }
    }
    return 0;
}

static inline int mk_fem_tet_(const mk_v3 *e, int s, double *measure, double *w)
{
    mk_v3 g[4];
    g[1] = mk_v3_cross(e[1], e[2]);
    g[2] = mk_v3_cross(e[2], e[0]);
    g[3] = mk_v3_cross(e[0], e[1]);
#if defined(MK_MUTATE) && MK_MUTATE == 2721
    g[2].z = 0; /* omit the second cofactor's out-of-plane component */
#endif
    g[0] = mk_v3_scale(mk_v3_add(mk_v3_add(g[1], g[2]), g[3]), -1);
    double det = mk_v3_dot(e[0], g[1]);
#if defined(MK_MUTATE) && MK_MUTATE == 2707
    det = fabs(det);
#endif
    if (!(det > 0) || !isfinite(det)) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 2708
    *measure = scalbn(det, 3 * s);
#else
    *measure = scalbn(det / 6, 3 * s);
#endif
    int q = 0;
    for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++) {
#if defined(MK_MUTATE) && MK_MUTATE == 2722
            w[q++] = -mk_v3_dot(g[i], g[j]) / (6 * det); /* omit length scale */
#elif defined(MK_MUTATE) && MK_MUTATE == 2709
            w[q++] = scalbn(mk_v3_dot(g[i], g[j]) / (6 * det), s);
#else
            w[q++] = scalbn(-mk_v3_dot(g[i], g[j]) / (6 * det), s);
#endif
        }
    return 0;
}

static inline void mk_fem_zero_(mk_fem *p)
{
    const size_t nz = (size_t)p->L.rowptr[p->L.n];
    memset(p->L.val, 0, nz * sizeof *p->L.val);
    memset(p->M.val, 0, nz * sizeof *p->M.val);
    memset(p->lump, 0, (size_t)p->L.n * sizeof *p->lump);
}

/* xyz[3*n] in node order. On triangles, tensor[3*ne] holds (D00,D01,D11) in an orthonormal frame: first axis along
   vertex 0 to 1, second toward vertex 2. NULL means I; scalar multiples of I use the isotropic cotangent path.
   A tensor must be finite positive semidefinite. Optional normal[3*ne] is a caller's reference direction: each
   oriented face normal must have positive dot with it (supply a correspondingly rotated normal under rigid motion).
   On tetrahedra both optional arrays must be NULL. Distinct input/output storage. Success 0; -1 on invalid arguments,
   winding or degeneracy, nonfinite input, or unrepresentable arithmetic. A refused rebuild clears all three value
   arrays; connectivity and pointers survive for a retry. No scale-dependent quality threshold or cotangent clipping. */
static inline int mk_fem_assemble(mk_fem *p, const double *xyz, const double *tensor, const double *normal, int *bad)
{
    if (bad) *bad = -1;
    if (!p || !p->L.rowptr) return -1;
    const int k = p->k, n = p->L.n;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2710)
    mk_fem_zero_(p);
#endif
    if ((n && !xyz) || (k == 4 && (tensor || normal))) return -1;
    for (size_t i = 0; i < (size_t)n * 3; i++) if (!isfinite(xyz[i])) return -1;
    for (int f = 0; f < p->ne; f++) {
        const int *v = p->cell + (size_t)k * f, *slot = p->slot + (size_t)k * k * f;
        const mk_v3 p0 = mk_fem_v_(xyz + (size_t)3 * v[0]);
        mk_v3 e[3];
        for (int i = 1; i < k; i++) e[i-1] = mk_v3_sub(mk_fem_v_(xyz + (size_t)3 * v[i]), p0);
        const int s = mk_fem_scale_(e, k - 1);
        double measure, w[6];
        const double *d = tensor ? tensor + (size_t)3*f : NULL;
#if defined(MK_MUTATE) && MK_MUTATE == 2723
        d = tensor; /* reuse the first face's tensor on each face */
#endif
        const int rc = k == 3 ? mk_fem_tri_(e, s, d,
                                             normal ? normal + (size_t)3*f : NULL, &measure, w)
                              : mk_fem_tet_(e, s, &measure, w);
        if (rc || !(measure > 0) || !isfinite(measure)) { if (bad) *bad = f; goto failed; }
        const double share = measure / k, m = share / (k + 1);
        if (!(m > 0)) { if (bad) *bad = f; goto failed; }
        int q = 0;
        for (int i = 0; i < k; i++) {
#if defined(MK_MUTATE) && MK_MUTATE == 2711
            p->lump[v[i]] += m;
#else
            p->lump[v[i]] += share;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2712
            p->M.val[slot[k*i+i]] += m;
#else
            p->M.val[slot[k*i+i]] += 2*m;
#endif
            for (int j = i + 1; j < k; j++, q++) {
                if (!isfinite(w[q])) { if (bad) *bad = f; goto failed; }
                const int a = slot[k*i+j], b = slot[k*j+i];
#if defined(MK_MUTATE) && MK_MUTATE == 2713
                p->L.val[a] = w[q];
#else
                p->L.val[a] += w[q];
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 2714)
                p->L.val[b] += w[q];
#endif
                p->M.val[a] += m;
#if defined(MK_MUTATE) && MK_MUTATE == 2715
                p->M.val[b] += 2*m;
#else
                p->M.val[b] += m;
#endif
            }
        }
    }
    for (int i = 0; i < n; i++) {
        double sum = 0;
        int diag = p->L.rowptr[i];
        for (int j = p->L.rowptr[i]; j < p->L.rowptr[i+1]; j++) {
            if (p->L.col[j] == i) diag = j;
            else sum += p->L.val[j];
            if (!isfinite(p->M.val[j])) goto failed;
        }
        if (!isfinite(sum) || !isfinite(p->lump[i])) goto failed;
#if defined(MK_MUTATE) && MK_MUTATE == 2716
        p->L.val[diag] = sum;
#else
        p->L.val[diag] = -sum;
#endif
    }
    return 0;
failed:
#if !(defined(MK_MUTATE) && MK_MUTATE == 2717)
    mk_fem_zero_(p);
#endif
    return -1;
}
#endif
