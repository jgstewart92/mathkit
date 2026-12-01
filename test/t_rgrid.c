/* Graded axis constraints and the quasi-static impedance and edge charge of a shielded microstrip. Fourier
   elimination of each dielectric layer gives the surface Green function of the discrete electrostatic
   equations. On the strip the potential is one volt. The physical edge-charge region occupies the outer half of
   each half-width. */
#include "../include/mk_rgrid.h"
#include "../include/mk_fft.h"
#include "../include/mk_linalg.h"
#include "t.h"

struct strip { double z, q; };

/* Normal electric flux per interface node and unit depth, divided by permittivity and interface potential. The
   horizontal half of the boundary volume supplies (cosh(gamma)-1), leaving sinh(gamma)*coth(Nz*gamma). */
static double layer_flux(double sint, double dx, double height, int rows)
{
    const double dz = height / rows;
    if (sint == 0.0) return dx / height;
    const double gamma = 2.0 * asinh(dz * sint / dx);
    return (dx / dz) * sinh(gamma) / tanh(rows * gamma);
}

/* Invert the strip submatrix of the interface Green function. The sqrt(2) weights form an orthonormal even
   basis for the two equal halves of the strip. capacitance and edge charge are in units of vacuum permittivity,
   at one volt. */
static int strip_charge(int m, int period, const double *x, double dx, double height, double er,
                        double *cap, double *edge)
{
    const int count = m + 1;
    const int below = (int)lround(height / dx), above = (int)lround(2.0 / dx);
    double complex *green = malloc((size_t)period * sizeof *green);
    double *matrix = malloc((size_t)count * (size_t)count * sizeof *matrix);
    double *q = malloc((size_t)count * sizeof *q);
    mk_fft plan = {0};
    int status = -1;
    if (!green || !matrix || !q || mk_fft_plan(&plan, period)) goto cleanup;
    for (int k = 0; k <= period/2; k++) {
        const double sint = sin(MK_FFT_PI * k / period);
        green[k] = 1.0 / (er * layer_flux(sint, dx, height, below) + layer_flux(sint, dx, 2.0, above));
        if (k) green[period-k] = green[k];
    }
    mk_fft_c(&plan, green, 1);
    const double pair = sqrt(2.0);
    for (int i = 0; i < count; i++) {
        q[i] = i == 0 ? 1.0 : pair;
        for (int j = 0; j <= i; j++) {
            double gij = creal(green[i-j]);
            if (j > 0) gij += creal(green[i+j]);
            else if (i > 0) gij *= pair;
            matrix[(size_t)i * count + j] = gij / period;
        }
    }
    if (mk_chol(matrix, count) || mk_chol_solve(matrix, count, q)) goto cleanup;
    *cap = 0.0; *edge = 0.0;
    for (int i = 0; i < count; i++) {
        const double node_q = i == 0 ? q[i] : pair * q[i];
        const double share = fmin(1.0, fmax(0.0, (x[i] + 0.5*dx - 0.5) / dx));
        *cap += node_q;
        *edge += share * node_q;
    }
    status = 0;
cleanup:
    mk_fft_free(&plan);
    free(green); free(matrix); free(q);
    return status;
}

/* Fixed strip half-width one, fixed grounded planes, normalized lateral pitch chosen so the physical edge
   splits a cell at fraction. The Green function enforces lateral periodicity; doubling the already distant
   image spacing checks wraparound. Reject any mesh inconsistent with the uniform spacing assumed by the Fourier
   elimination. */
static struct strip microstrip(int m, double fraction, double height, double er, int padding)
{
    struct strip result = {nan(""), nan("")};
    const double geometric = fraction == MK_RGRID_AUTO_EDGE ? mk_rgrid_edge_fraction() : fraction;
    const double nominal = 1.0 / (m + geometric);
    int period = 1;
    while (period < padding * (m + 1)) period *= 2;
    const int count = period/2 + 1;
    double *x = malloc((size_t)count * sizeof *x);
    const mk_rgrid_edge feature = {1.0, -1};
    if (!x) return result;
    const int n = mk_rgrid_axis(0.0, (period/2)*nominal, &feature, 1, nominal*16, 16.0,
                                nominal, 1.5, fraction, x, NULL, count);
    if (n == count) {
        const double dx = x[m+1] - x[m];
        double err = 0.0, c0, c, qe, discard;
        for (int i = 0; i < n; i++) err = fmax(err, fabs(x[i] - i*nominal));
        if (err < 128.0 * DBL_EPSILON * x[n-1] && x[m] <= 1.0 && x[m+1] > 1.0 &&
            !strip_charge(m, period, x, dx, height, 1.0, &c0, &discard) &&
            !strip_charge(m, period, x, dx, height, er, &c, &qe)) {
            const double vacuum_eps = 8.8541878128e-12, lightspeed = 299792458.0;
            result.z = 1.0 / (lightspeed * vacuum_eps * sqrt(c0 * c));
            result.q = 1e12 * vacuum_eps * qe;
        }
    }
    free(x);
    return result;
}

static void axis_rows(void)
{
    const mk_rgrid_edge feature[] = {{-1.2, 1}, {-0.1, 0}, {0.7, -1}};
    double x[768]; unsigned char why[768];
    const double ratio = 1.32, wave = 1.5, ppw = 8.0;
    int n = mk_rgrid_axis(-4.0, 3.0, feature, 3, wave, ppw, 0.07, ratio, 1.0/3.0, x, why, 768);
    double jump = HUGE_VAL, wide = HUGE_VAL, ferr = HUGE_VAL;
    int known = 0, caps = 0, growth = 0, metal = 0, fixed = 0, ends = 0;
    if (n > 1) {
        jump = 1.0; wide = 0.0; ferr = 0.0;
        for (int i = 0; i < n; i++) {
            known += why[i] <= MK_RGRID_RATIO;
            caps += why[i] == MK_RGRID_WAVELENGTH;
            growth += why[i] == MK_RGRID_RATIO;
            metal += why[i] == MK_RGRID_METAL;
            fixed += why[i] == MK_RGRID_FIXED && x[i] == feature[1].x;
            ends += why[i] == MK_RGRID_BOUNDARY && (x[i] == -4.0 || x[i] == 3.0);
            if (i > 0) wide = fmax(wide, x[i]-x[i-1]);
            if (i > 1) {
                const double a = x[i]-x[i-1], b = x[i-1]-x[i-2];
                jump = fmax(jump, fmax(a/b, b/a));
            }
        }
        for (int j = 0; j < 3; j += 2) {
            int k = 0;
            while (k + 1 < n && x[k+1] < feature[j].x) k++;
            if (k + 1 == n) { ferr = HUGE_VAL; break; }
            const double h = x[k+1]-x[k];
            const double inside = feature[j].inside < 0 ? feature[j].x-x[k] : x[k+1]-feature[j].x;
            ferr = fmax(ferr, fabs(inside/h - 1.0/3.0));
        }
    }
    CHECK(jump <= ratio, "maximum adjacent cell ratio %.12g <= %.12g", jump, ratio);
    CHECK(wide <= wave/ppw + 32*DBL_EPSILON, "maximum cell width %.12g <= %.12g", wide, wave/ppw + 32*DBL_EPSILON);
    CHECK(ferr < 1e-13, "metal-edge fraction error over both orientations %.4g < 1e-13", ferr);
    const int labels = known == n && n > 0 && caps > 0 && growth > 0 && metal == 4 && fixed == 1 && ends == 2;
    CHECK(labels, "line reasons accounted for %d/%d, wavelength %d >= 1, ratio %d >= 1, metal %d = 4, fixed %d = 1, domain %d = 2", known,n,caps,growth,metal,fixed,ends);
    const int counted = mk_rgrid_axis(-4.0,3.0,feature,3,wave,ppw,0.07,ratio,1.0/3.0,NULL,NULL,768);
    const int enough = n > 0 ? mk_rgrid_axis(-4.0,3.0,feature,3,wave,ppw,0.07,ratio,1.0/3.0,x,NULL,n) : -1;
    const int shortbuf = n > 0 ? mk_rgrid_axis(-4.0,3.0,feature,3,wave,ppw,0.07,ratio,1.0/3.0,x,NULL,n-1) : 0;
    CHECK(n > 0 && n == counted && n == enough && shortbuf == -1,"written %d = queried %d = exact-capacity %d, short buffer %d = -1",n,counted,enough,shortbuf);
    const mk_rgrid_edge close_edges[] = {{0.499, -1},{0.501, 1}};
    n = mk_rgrid_axis(0.0,1.0,close_edges,2,1.0,8.0,0.08,1.35,1.0/3.0,x,why,768);
    CHECK(n >= 6, "lines through two close metal edges %d >= 6", n);
    const int uniform = mk_rgrid_axis(0.0,3.0,NULL,0,1.0,1.0,1.1,1.0,MK_RGRID_AUTO_EDGE,x,NULL,4);
    const double uerr = uniform == 4 ? fabs(x[1]-1.0) + fabs(x[2]-2.0) : HUGE_VAL;
    CHECK(uerr == 0.0,"unit ratio, three equal cells: coordinate error %.4g = 0",uerr);
    const int unrepresentable = mk_rgrid_axis(0x1p50,0x1p50+4.0,NULL,0,0.4,1.0,0.4,1.15,0.5,x,NULL,768);
    CHECK(unrepresentable == -1,"rounded cells exceeding the ratio status %d = -1",unrepresentable);
    const mk_rgrid_edge strip_edge = {1.0,-1};
    const int automatic = mk_rgrid_axis(0.0,2.0,&strip_edge,1,0.4,2.0,0.1,1.5,MK_RGRID_AUTO_EDGE,x,NULL,768);
    double applied = HUGE_VAL;
    for (int i = 1; i < automatic; i++) if (x[i-1] <= 1.0 && x[i] > 1.0)
        applied = (1.0-x[i-1])/(x[i]-x[i-1]);
    const double default_error = fabs(applied - mk_rgrid_edge_fraction());
    CHECK(default_error < 1e-13,"automatic metal-edge fraction %.12g, error from selected %.4g < 1e-13",applied,default_error);
    /* Last gap is a single growth-limited cell and uses the last output slot. */
    const int two = mk_rgrid_axis(0.0,1.0,NULL,0,8.0,1.0,1.0,1.5,0.0,x,NULL,2);
    CHECK(two == 2,"one cell in a two-vertex buffer %d = 2",two);
    const mk_rgrid_edge bad = {0.5,2};
    const int reject = mk_rgrid_axis(0.0,1.0,&bad,1,1.0,8.0,0.1,1.3,0.5,x,NULL,768);
    CHECK(reject == -1,"invalid metal direction status %d = -1",reject);
}

static double unit_random(void)
{
    return 0.5 * (t_rand() + 1.0);
}

static void varied_axes(void)
{
    double x[4096], worst = 0.0, largest = 0.0;
    int complete = 0, neighbours = 0;
    for (int trial = 0; trial < 64; trial++) {
        mk_rgrid_edge e[3];
        for (int j = 0; j < 3; j++) {
            e[j].x = 0.1 + 0.3*j + 0.14*unit_random();
            e[j].inside = (j+trial)%3-1;
        }
        const double wave = 0.5 + unit_random(), ppw = 10.0 + 14.0*unit_random();
        const double ratio = 1.05 + 0.7*unit_random(), pitch = 0.008 + 0.04*unit_random();
        const int n = mk_rgrid_axis(0.0,1.0,e,3,wave,ppw,pitch,ratio,unit_random(),x,NULL,4096);
        if (n < 2) continue;
        complete++;
        for (int i = 1; i < n; i++) {
            const double dx = x[i]-x[i-1];
            largest = fmax(largest, dx / (wave/ppw));
            if (i == 1) continue;
            const double adj = x[i-1]-x[i-2];
            worst = fmax(worst, fmax(dx/adj,adj/dx) / ratio);
            neighbours++;
        }
    }
    CHECK(complete == 64 && neighbours > 0 && worst <= 1.0 && largest < 1.0 + 32*DBL_EPSILON,
          "varied axes %d = 64, adjacent pairs %d > 0, largest ratio/limit %.12g <= 1, width/limit %.12g <= %.14g",
          complete,neighbours,worst,largest,1.0 + 32*DBL_EPSILON);
}

static void strip_rows(void)
{
    /* Independent edge-on-node discretization extrapolated from two refinements. */
    const struct strip a = microstrip(128,0.0,1.0,4.0,64), b = microstrip(256,0.0,1.0,4.0,64);
    const double rz = 2*b.z - a.z, rq = 2*b.q - a.q;
    const double f = MK_RGRID_AUTO_EDGE;
    const struct strip coarse = microstrip(8,f,1.0,4.0,64), fine = microstrip(32,f,1.0,4.0,64);
    const struct strip naive = microstrip(32,0.0,1.0,4.0,64);
    const double ez = fabs(fine.z-rz), eq = fabs(fine.q-rq);
    const double pz = log(fabs(coarse.z-rz)/ez)/log(4.0), pq = log(fabs(coarse.q-rq)/eq)/log(4.0);
    CHECK(ez < fabs(naive.z-rz) && pz > 1.5,"microstrip Z0 at 32 cells per half-width %.10g ohm, error %.4g < edge-on-node %.4g ohm, order %.4f > 1.5",fine.z,ez,fabs(naive.z-rz),pz);
    CHECK(eq < fabs(naive.q-rq) && pq > 1.5,"microstrip edge charge at one volt %.10g pC/m, error %.4g < edge-on-node %.4g pC/m, order %.4f > 1.5",fine.q,eq,fabs(naive.q-rq),pq);
}

int main(void)
{
    axis_rows();
    varied_axes();
    strip_rows();
    return wrong;
}
