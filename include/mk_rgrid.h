/* mathkit: graded rectilinear axes. The vacuum or material wavelength supplied by the caller, divided by the
   requested cells per wavelength, bounds each interval. Fixed coordinates are vertices. A metal edge separates
   two vertices of a cell: fraction is the share inside metal. On nearly square cells the discrete electrostatic
   half-plane symbol is proportional to |sin(k/2)| sqrt(1+sin(k/2)^2). Its edge displacement is sqrt(2)/4 of a
   cell. Two shielded microstrip cross-sections test this placement against edge-on-node, thirds and other
   choices. Each free span grows from its ends with capped geometric widths and is scaled to fit. The geometric
   bound and endpoint scale bound together control adjacent cell ratios. */
#ifndef MK_RGRID_H
#define MK_RGRID_H
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>

#define MK_RGRID_AUTO_EDGE (-1.0)

enum mk_rgrid_reason {
    MK_RGRID_BOUNDARY, MK_RGRID_FIXED, MK_RGRID_METAL, MK_RGRID_WAVELENGTH, MK_RGRID_RATIO
};
typedef struct {
    double x;
    int inside; /* 0 fixes a vertex, -1 places metal at smaller x, +1 at larger x */
} mk_rgrid_edge;

static inline double mk_rgrid_edge_fraction(void)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2110
    return 0.0; /* use the last metal vertex as the physical edge */
#else
    return 0.35355339059327376220;
#endif
}

/* Add the free cells between two required vertices. Choose the fewest capped symmetric geometric weights whose
   sum covers the gap. Writing starts only after the caller's count pass. -2 requests a smaller common edge
   cell. */
static inline int mk_rgrid_span_(double low, double high, double pitch, double maxstep,
                                double growth, int room, double *x, unsigned char *why)
{
    const double length = high - low;
    if (!(length > 0.0)) return -2;
    const double lower = length * (1.0 - 8.0 * DBL_EPSILON);
    int n = 0;
    double sum = 0.0, weight = pitch;
    while (sum < lower) {
#if defined(MK_MUTATE) && MK_MUTATE == 2118
        if (n >= room - 1) return -1; /* reject an exactly sized final cell */
#else
        if (n >= room) return -1;
#endif
        if (weight >= maxstep || growth == 1.0) {
            const double more = ceil((lower - sum) / weight);
            if (!(more >= 1.0 && more <= room - n)) return -1;
            n += (int)more;
            sum += more * weight;
            break;
        }
        n++;
        sum += weight;
        if (sum >= lower) break;
        if (n >= room) return -1;
        n++;
        sum += weight;
        weight = fmin(maxstep, weight * growth);
    }
    if (n == 0 || !isfinite(sum)) return -1;
    const double scale = length / sum;
    if (scale * growth < 1.0 - 8.0 * DBL_EPSILON) return -2;
    if (x) {
        weight = pitch;
        double from_end = 0.0;
        for (int j = 1; j <= n / 2; j++) {
            /* For equal weights, direct interpolation also avoids cumulative roundoff. */
            from_end = pitch == maxstep || growth == 1.0 ? length * ((double)j / n) : from_end + weight * scale;
            x[j] = low + from_end;
            x[n - j] = high - from_end;
            if (why) {
#if defined(MK_MUTATE) && MK_MUTATE == 2111
                const unsigned char label = MK_RGRID_WAVELENGTH; /* discard the grading constraint */
#else
                const unsigned char label = weight >= maxstep ? MK_RGRID_WAVELENGTH : MK_RGRID_RATIO;
#endif
                why[j] = label;
                why[n - j] = label;
            }
            weight = fmin(maxstep, weight * growth);
        }
        x[n] = high;
    }
    return n;
}

static inline int mk_rgrid_layout_(double low, double high, const mk_rgrid_edge *edges, int ne,
                                  double pitch, double maxstep, double growth, double fraction,
                                  double *x, unsigned char *why, int capacity)
{
    int n = 1;
    double left = low;
    if (x) x[0] = low;
    if (why) why[0] = MK_RGRID_BOUNDARY;
    for (int i = 0; i <= ne; i++) {
        const int side = i == ne ? 0 : edges[i].inside;
        double first = i == ne ? high : edges[i].x, last = first;
        if (side) {
#if defined(MK_MUTATE) && MK_MUTATE == 2112
            const double share = fraction; /* both metal orientations treated alike */
#else
            const double share = side < 0 ? fraction : 1.0 - fraction;
#endif
            first -= share * pitch;
            last += (1.0 - share) * pitch;
            if (!(first < last)) return -1;
        }
        if (!(first > left) || (side && last >= high)) return -2;
        const int cells = mk_rgrid_span_(left, first, pitch, maxstep, growth, capacity - n,
                                        x ? x + n - 1 : NULL, why ? why + n - 1 : NULL);
        if (cells < 0) return cells;
        n += cells;
        if (why) why[n - 1] = i == ne ? MK_RGRID_BOUNDARY : side ? MK_RGRID_METAL : MK_RGRID_FIXED;
        if (side) {
            if (n == capacity) return -1;
            if (x) x[n] = last;
            if (why) why[n] = MK_RGRID_METAL;
            n++;
        }
        left = last;
    }
    return n;
}

/* Return the number of grid vertices, or -1 for invalid, unrepresentable or over-capacity data. low <
   edges[0].x < ... < high. edge_pitch caps the preferred cell at each feature and end; tight clearances can
   reduce it. max_ratio >= 1; at exactly 1 the requested lattice must realize identical floating-point widths,
   including at every feature. fraction in [0,1] applies to metal edges only; MK_RGRID_AUTO_EDGE selects the
   measured near-square placement. Passing x=NULL and why=NULL counts the planned vertices up to capacity
   without allocation; writing also checks coordinate representability. Otherwise x has capacity entries and why
   may receive the active constraint on each vertex. An invalid call's output is unspecified. Max step is
   enforced to coordinate roundoff. */
static inline int mk_rgrid_axis(double low, double high, const mk_rgrid_edge *edges, int ne,
                               double wavelength, double cells_per_wavelength, double edge_pitch,
                               double max_ratio, double fraction, double *x, unsigned char *why, int capacity)
{
    if (fraction == MK_RGRID_AUTO_EDGE) {
#if defined(MK_MUTATE) && MK_MUTATE == 2117
        fraction = 1.0/3.0; /* disregard the measured placement */
#else
        fraction = mk_rgrid_edge_fraction();
#endif
    }
    if (!isfinite(low) || !isfinite(high) || !(high > low) || !isfinite(high - low) ||
        ne < 0 || ne == INT_MAX || (ne && !edges) || capacity < 2 || (!x && why) ||
        !(wavelength > 0.0) || !isfinite(wavelength) || !(cells_per_wavelength > 0.0) ||
        !isfinite(cells_per_wavelength) || !(edge_pitch > 0.0) || !isfinite(edge_pitch) ||
        !(max_ratio >= 1.0) || !isfinite(max_ratio) || !(fraction >= 0.0 && fraction <= 1.0)) return -1;
    double prev = low;
    for (int i = 0; i < ne; i++) {
#if defined(MK_MUTATE) && MK_MUTATE == 2113
        if (!(edges[i].x > prev && edges[i].x < high)) return -1; /* accept invalid inside direction */
#else
        if (!(edges[i].x > prev && edges[i].x < high) || edges[i].inside < -1 || edges[i].inside > 1) return -1;
#endif
        prev = edges[i].x;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2114
    double limit = wavelength; /* discard the requested wavelength resolution */
#else
    double limit = wavelength / cells_per_wavelength;
#endif
    if (!(limit > 0.0) || !isfinite(limit)) return -1;
    double pitch = fmin(edge_pitch, limit);
    if (max_ratio == 1.0) {
        const double cells = ceil((high - low) / pitch);
        if (!(cells >= 1.0 && cells < capacity)) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 2121
        pitch = (high - low) / (cells + 1.0); /* subdivide a full uniform grid one cell too far */
#else
        pitch = (high - low) / cells;
#endif
        limit = pitch;
    }
    /* Leave room for the scaling that closes each free span and for coordinate subtraction. */
#if defined(MK_MUTATE) && MK_MUTATE == 2115
    max_ratio *= 4.0; /* misread the caller's maximum adjacent ratio */
#endif
    const double growth = sqrt(max_ratio);
    for (;;) {
        const int n = mk_rgrid_layout_(low, high, edges, ne, pitch, limit, growth, fraction, NULL, NULL, capacity);
        if (n == -2) {
#if defined(MK_MUTATE) && MK_MUTATE == 2116
            return -1; /* a close pair of edges cannot reduce the preferred pitch */
#else
            pitch *= 0.5;
            if (pitch == 0.0) return -1;
            continue;
#endif
        }
        if (n < 0) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 2120
        if (!x) return n - 1; /* report intervals as the vertex count */
#else
        if (!x) return n;
#endif
        if (mk_rgrid_layout_(low, high, edges, ne, pitch, limit, growth, fraction, x, why, capacity) != n) return -1;
        double previous = 0.0;
        for (int i = 1; i < n; i++) {
            const double dx = x[i] - x[i-1];
#if defined(MK_MUTATE) && MK_MUTATE == 2119
            (void)previous;
            if (!(dx > 0.0)) return -1; /* skip the ratio of rounded coordinates */
#else
            if (!(dx > 0.0) || (i > 1 && fmax(dx, previous) / fmin(dx, previous) > max_ratio)) return -1;
#endif
            previous = dx;
        }
        return n;
    }
}
#endif
