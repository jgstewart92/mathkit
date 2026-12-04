/* mathkit: 3-D prismatic frames and trusses. Nodal supports, springs, loads and results use each
   node's axes. Member loads, releases, end actions and stations use member axes. All lengths,
   forces and material properties use consistent units (Hz assumes seconds). The linear and
   small-displacement P-delta statics, natural modes and positive buckling factors return 0 on
   success, -1 on invalid input, unresolved mechanisms, insufficient modes or failed convergence.
   Initialize owning outputs to {0}; free before their next successful use. A refusal leaves them
   unchanged. Arrays passed as inputs are read only. */
#ifndef MK_FRAME_H
#define MK_FRAME_H
#include "mk_sparse.h"
#include "mk_band.h"
#include "mk_symeig.h"

typedef enum { MK_FRAME_EB, MK_FRAME_TIMO, MK_FRAME_TRUSS } mk_frame_kind;
typedef struct { double A, Iy, Iz, J, Ay, Az; } mk_frame_section;
typedef struct { double E, G, rho, yield; } mk_frame_material;
typedef struct {
    double xyz[3], axes[9]; /* rows are right-handed nodal axes in world coordinates; all zero = world */
    unsigned fixed; /* bit d fixes the corresponding nodal DOF to prescribed[d] */
    double prescribed[6], spring[6], load[6]; /* in nodal axes, translation then rotation */
} mk_frame_node;
typedef struct {
    int a, b; mk_frame_kind kind; mk_frame_material mat; mk_frame_section sec;
    double ref[3]; /* world direction projected normal to a->b gives local y; truss ignores it */
    unsigned release[2]; /* bit 0,1,2 gives independent local x,y,z end rotation */
    double joint[2][3]; /* stiffness connecting each released rotation to its joint, zero = pin */
    double offset[2][3]; /* rigid offsets in world axes, from each node to the corresponding beam end */
    double bend_flexibility; /* optional bending flexibility multiplier, 0 means 1 */
} mk_frame_member;
typedef enum { MK_FRAME_POINT, MK_FRAME_LINE, MK_FRAME_THERMAL } mk_frame_load_kind;
typedef struct {
    int member; mk_frame_load_kind kind;
    double x; /* point position as a fraction of length */
    double p[3], q[3]; /* POINT force p; LINE force per length p at start to q at end; all local */
    double strain; /* THERMAL free axial strain, alpha times temperature change */
} mk_frame_load;
typedef struct {
    int nn, nm, nl; const mk_frame_node *node; const mk_frame_member *member; const mk_frame_load *load;
} mk_frame_model;
typedef struct {
    int nn, nm; double *u, *reaction, *end, *local; /* nodal u and net reactions 6*nn in nodal axes; end actions and local motions 12*nm in member axes */
    double *axial; /* P-delta mean axial force used in the geometric stiffness, positive in tension; NULL for linear statics */
} mk_frame_result;
typedef struct {
    int count, nn, nm; double *value, *shape, *local; /* mode-major: Hz or positive load factors; nodal 6*nn, member local 12*nm including releases */
} mk_frame_modes;
typedef struct { double y,z, ty[3],tz[3]; } mk_frame_fiber; /* ty/tz multiply [Vy,Vz,T] for the section-specific shear stresses at y,z */
typedef struct { double force[3],moment[3],normal,tau_y,tau_z,mises,utilization; } mk_frame_cut;

#include "mk_quad.h"
#include "mk_vec.h"
#include <float.h>
#include <stddef.h>
#include <string.h>

static inline int mk_frame_finite_(const double *v, size_t n)
{
    for (size_t i = 0; i < n; i++) if (!isfinite(v[i])) return 0;
    return 1;
}

static inline int mk_frame_section_ok_(mk_frame_section s, mk_frame_kind kind)
{
    const double v[] = {s.A, s.Iy, s.Iz, s.J, s.Ay, s.Az};
    if (!mk_frame_finite_(v, 6) || !(s.A > 0)) return 0;
    for (int i = 1; i < 6; i++) if (v[i] < 0) return 0;
    if (kind != MK_FRAME_TRUSS && !(s.Iy > 0 && s.Iz > 0 && s.J > 0)) return 0;
    return kind != MK_FRAME_TIMO || (s.Ay > 0 && s.Az > 0);
}

/* Annulus with uniform wall. A wall equal to the outer radius gives a solid circle.
   Cowper's circular-tube shear factor includes Poisson's ratio and the bore. */
static inline int mk_frame_round(double diameter, double wall, double poisson, mk_frame_section *out)
{
    if (!out || !(diameter > 0 && isfinite(diameter) && wall > 0 && wall <= diameter / 2 &&
                  poisson > -1 && poisson <= 0.5)) return -1;
    double r = diameter / 2, inner = r - wall;
    double A = MK_QUAD_PI * wall * (r + inner);
    double I = A * (r * r + inner * inner) / 4;
#if defined(MK_MUTATE) && MK_MUTATE == 3650
    double J = I;
#else
    double J = 2 * I;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3651
    double ratio2 = 0;
#else
    double ratio2 = (inner / r) * (inner / r);
#endif
    double p = (1 + ratio2) * (1 + ratio2);
    double As = A * (6 * (1 + poisson) * p / ((7 + 6 * poisson) * p + (20 + 12 * poisson) * ratio2));
    mk_frame_section section = {A, I, I, J, As, As};
    if (!mk_frame_section_ok_(section, MK_FRAME_TIMO)) return -1;
    *out = section;
    return 0;
}

/* Equalize V^2/(G As) with the perimeter integral of q(s)^2/(G t) for a unit transverse load.
   The force acts along d, with two walls a distance b apart. Both spans follow the wall midlines. */
static inline double mk_frame_box_shear_(double d, double b, double wall)
{
    double scale = fmax(d, b), h = d / scale, w = b / scale, f = 3 * w + h;
    double den = 5 * w * w * w + 15 * w * w * h + 10 * w * h * h + 2 * h * h * h;
    return wall * d * ((10.0 / 3.0) * h * f * f / den);
}

/* Sharp-cornered rectangular tube of uniform wall thickness. The area and second moments
   use the full walls. J (Bredt) and both shear areas use single-cell thin-wall theory. */
static inline int mk_frame_box(double width, double height, double wall, mk_frame_section *out)
{
    if (!out || !isfinite(width) || !isfinite(height) || !(wall > 0 && wall < fmin(width, height) / 2)) return -1;
    double b = width - wall, h = height - wall, bi = b - wall, hi = h - wall;
    double A = 2 * wall * (b + h);
    double Iy = (wall / 6) * (width * (height * height + height * hi + hi * hi) + hi * hi * hi);
    double Iz = (wall / 6) * (height * (width * width + width * bi + bi * bi) + bi * bi * bi);
#if defined(MK_MUTATE) && MK_MUTATE == 3652
    double J = Iy + Iz;
#else
    double J = (2 * wall) * (b * h) * ((b / (b + h)) * h);
#endif
    mk_frame_section section = {A, Iy, Iz, J, mk_frame_box_shear_(b, h, wall), mk_frame_box_shear_(h, b, wall)};
#if defined(MK_MUTATE) && MK_MUTATE == 3653
    double tmp = section.Ay; section.Ay = section.Az; section.Az = tmp;
#endif
    if (!mk_frame_section_ok_(section, MK_FRAME_TIMO)) return -1;
    *out = section;
    return 0;
}

static inline mk_v3 mk_frame_vec_(const double a[3]) { return mk_v3_make(a[0], a[1], a[2]); }

/* The reference specifies +y. A truss has no preferred transverse direction. */
static inline int mk_frame_geom_(const mk_frame_model *m, int e, double *length, double R[9])
{
    if (!m || !m->node || !m->member || !length || !R || e < 0 || e >= m->nm) return -1;
    const mk_frame_member *el = &m->member[e];
    if (el->a < 0 || el->a >= m->nn || el->b < 0 || el->b >= m->nn ||
        (el->kind != MK_FRAME_EB && el->kind != MK_FRAME_TIMO && el->kind != MK_FRAME_TRUSS) ||
        !mk_frame_section_ok_(el->sec, el->kind) || !(el->bend_flexibility >= 0 && isfinite(el->bend_flexibility))) return -1;
    const mk_frame_material mat = el->mat;
    if (!(mat.E > 0 && isfinite(mat.E) && mat.G >= 0 && isfinite(mat.G) && mat.rho >= 0 &&
          isfinite(mat.rho) && mat.yield >= 0 && isfinite(mat.yield)) || (el->kind != MK_FRAME_TRUSS && mat.G == 0)) return -1;
    for (int i = 0; i < 2; i++) {
        if (!mk_frame_finite_(el->offset[i],3)) return -1;
        if ((el->release[i] & ~7u) || (el->kind == MK_FRAME_TRUSS && el->release[i])) return -1;
        for (int j = 0; j < 3; j++)
            if (!isfinite(el->joint[i][j]) || el->joint[i][j] < 0 ||
                (el->joint[i][j] != 0 && !(el->release[i] & (1u << j)))) return -1;
    }
    mk_v3 span = mk_v3_sub(mk_frame_vec_(m->node[el->b].xyz), mk_frame_vec_(m->node[el->a].xyz));
    mk_v3 arms = mk_v3_sub(mk_frame_vec_(el->offset[1]), mk_frame_vec_(el->offset[0]));
    mk_v3 dx = mk_v3_add(span,arms);
    double L = mk_v3_len(dx);
    if (!(L > 0 && isfinite(L))) return -1;
    mk_v3 x = mk_v3_norm(dx), v;
    if (el->kind == MK_FRAME_TRUSS) {
        /* Use the least aligned cardinal direction to avoid roundoff in the cross product. */
        double a = fabs(x.x), b = fabs(x.y), c = fabs(x.z);
        v = a <= b && a <= c ? mk_v3_make(1,0,0) : (b <= c ? mk_v3_make(0,1,0) : mk_v3_make(0,0,1));
    } else {
        if (!mk_frame_finite_(el->ref, 3)) return -1;
        v = mk_v3_norm(mk_frame_vec_(el->ref));
    }
    mk_v3 z = mk_v3_cross(x, v);
    if (!(mk_v3_len(z) > 32 * DBL_EPSILON)) return -1;
    z = mk_v3_norm(z);
    mk_v3 y = mk_v3_cross(z, x);
#if defined(MK_MUTATE) && MK_MUTATE == 3654
    z = mk_v3_scale(z, -1);
#endif
    const double axes[] = {x.x,x.y,x.z, y.x,y.y,y.z, z.x,z.y,z.z};
    memcpy(R, axes, sizeof axes);
    *length = L;
    return 0;
}

/* The optional bend flexibility changes the elastic rigidity only; the physical area moments
   still set distributed rotary mass and the section modulus used to recover fibre stress. */
static inline long double mk_frame_ei_(const mk_frame_member *el, int plane)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3656
    (void)plane;
    double I = el->sec.Iy;
#else
    double I = plane ? el->sec.Iy : el->sec.Iz;
#endif
    double flex = el->bend_flexibility == 0 ? 1 : el->bend_flexibility;
    return (long double)el->mat.E * (long double)I / (long double)flex;
}

/* c=1/(1+12EI/(GA_s L^2)). Form the ratio before rounding the two stiffnesses to double. */
static inline double mk_frame_bend_c_(const mk_frame_member *el, double L, int plane)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3655
    (void)el; (void)L; (void)plane; return 1;
#else
    if (el->kind == MK_FRAME_EB) return 1;
    long double k = (long double)el->mat.G * (long double)(plane ? el->sec.Az : el->sec.Ay) * (long double)L * (long double)L;
    long double b = 12.0L * mk_frame_ei_(el,plane);
    return (double)(k / (k + b));
#endif
}

/* Transverse displacement, section rotation and displacement gradient for the exact unloaded
   prismatic beam. The four coefficients multiply [v0, beta0, v1, beta1], with beta measured
   toward the displacement gradient (beta = theta_z in y bending and -theta_y in z bending). */
static inline void mk_frame_shape_(double t, double L, double c, double v[4], double beta[4], double grad[4])
{
    double u = 1 - t, bubble = t * u, s = 6 * c * bubble, d = 1 - c;
    v[0] = u + c * bubble * (1 - 2 * t);
    v[2] = t - c * bubble * (1 - 2 * t);
    v[1] =  L * bubble * (c * u + 0.5 * d);
    v[3] = -L * bubble * (c * t + 0.5 * d);
    beta[0] = -s / L; beta[2] = -beta[0];
    beta[1] = u - 0.5 * s; beta[3] = t - 0.5 * s;
    grad[0] = beta[0] - d / L; grad[2] = -grad[0];
    grad[1] = beta[1] - 0.5 * d; grad[3] = beta[3] - 0.5 * d;
}

static inline void mk_frame_pair_(double a[144], int i, double diag, double off)
{
    int j = i + 6;
    a[12*i+i] = a[12*j+j] = diag;
    a[12*i+j] = a[12*j+i] = off;
}

/* Material stiffness, consistent inertia and initial-stress stiffness per unit tensile force.
   The bending-plane stiffness follows by integrating curvature and constant shear strain.
   Four Gauss points integrate the mass (degree six) and slope product (degree four) exactly. */
static inline int mk_frame_element_(const mk_frame_member *el, double L, double K[144], double M[144], double H[144])
{
    const mk_frame_section s = el->sec;
    const mk_frame_material a = el->mat;
    double ax = a.E * s.A / L, mass = a.rho * s.A * L;
    memset(K, 0, 144 * sizeof *K); memset(M, 0, 144 * sizeof *M); memset(H, 0, 144 * sizeof *H);
    mk_frame_pair_(K, 0, ax, -ax);
#if defined(MK_MUTATE) && MK_MUTATE == 3658
    mk_frame_pair_(M, 0, mass / 3, 0);
#else
    mk_frame_pair_(M, 0, mass / 3, mass / 6);
#endif
    if (el->kind == MK_FRAME_TRUSS) {
        for (int i = 1; i <= 2; i++) {
            mk_frame_pair_(M, i, mass / 3, mass / 6);
            mk_frame_pair_(H, i, 1 / L, -1 / L);
        }
    } else {
#if defined(MK_MUTATE) && MK_MUTATE == 3657
        double torsion = a.G * s.Iy / L;
#else
        double torsion = a.G * s.J / L;
#endif
        double twist_mass = a.rho * (s.Iy + s.Iz) * L;
        mk_frame_pair_(K, 3, torsion, -torsion);
        mk_frame_pair_(M, 3, twist_mass / 3, twist_mass / 6);
        double gx[4], gw[4];
        if (mk_gauss_legendre(4, gx, gw)) return -1;
        for (int p = 0; p < 2; p++) {
            int id[4] = {1+p,5-p,7+p,11-p};
            double sg = p ? -1 : 1, sign[4] = {1,sg,1,sg};
            double chord[4] = {-1/L,-0.5,1/L,-0.5}, turn[4] = {0,-1,0,1};
            double c = mk_frame_bend_c_(el,L,p);
            double I = p ? s.Iy : s.Iz;
            double bend = (double)(mk_frame_ei_(el,p) / (long double)L);
            for (int i = 0; i < 4; i++) for (int j = 0; j <= i; j++) {
                double k = bend * (turn[i] * turn[j] + 12 * c * chord[i] * chord[j]) * sign[i] * sign[j];
                K[12*id[i]+id[j]] = K[12*id[j]+id[i]] = k;
            }
            for (int g = 0; g < 4; g++) {
                double t = (1 + gx[g]) / 2, weight = (L / 2) * gw[g];
                double v[4], beta[4], grad[4];
                mk_frame_shape_(t,L,c,v,beta,grad);
                for (int i = 0; i < 4; i++) for (int j = 0; j <= i; j++) {
                    int ij = 12*id[i]+id[j], ji = 12*id[j]+id[i];
                    double w = weight * sign[i] * sign[j], inertia = s.A * v[i] * v[j];
                    if (el->kind == MK_FRAME_TIMO) inertia += I * beta[i] * beta[j];
                    M[ij] += w * a.rho * inertia;
#if defined(MK_MUTATE) && MK_MUTATE == 3659
                    H[ij] += 0.5 * w * grad[i] * grad[j];
#else
                    H[ij] += w * grad[i] * grad[j];
#endif
                    M[ji] = M[ij]; H[ji] = H[ij];
                }
            }
        }
    }
    return mk_frame_finite_(K,144) && mk_frame_finite_(M,144) && mk_frame_finite_(H,144) ? 0 : -1;
}

static inline int mk_frame_valid_load_(const mk_frame_member *el, const mk_frame_load *load)
{
    if (load->kind == MK_FRAME_THERMAL) return isfinite(load->strain);
    if (load->kind != MK_FRAME_POINT && load->kind != MK_FRAME_LINE) return 0;
    if (!mk_frame_finite_(load->p,3) || (el->kind == MK_FRAME_TRUSS && (load->p[1] || load->p[2]))) return 0;
    if (load->kind == MK_FRAME_POINT) return load->x >= 0 && load->x <= 1;
    return mk_frame_finite_(load->q,3) && (el->kind != MK_FRAME_TRUSS || (load->q[1] == 0 && load->q[2] == 0));
}

/* Add the work of one load. The same displacement shapes give the mass and both member-load vectors. */
static inline int mk_frame_load_(const mk_frame_member *el, double L, const mk_frame_load *load, double f[12])
{
    if (!mk_frame_valid_load_(el,load)) return -1;
    if (load->kind == MK_FRAME_THERMAL) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 3662)
        double n = el->mat.E * el->sec.A * load->strain;
        f[0] -= n; f[6] += n;
#endif
    } else {
        double gx[3], gw[3];
        int line = load->kind == MK_FRAME_LINE;
        if (line && mk_gauss_legendre(3,gx,gw)) return -1;
        for (int g = 0; g < (line ? 3 : 1); g++) {
            double t = line ? (1 + gx[g]) / 2 : load->x, scale = line ? (L / 2) * gw[g] : 1;
#if defined(MK_MUTATE) && MK_MUTATE == 3660
            if (!line) t = 0.5;
#endif
            double force[3];
            for (int i = 0; i < 3; i++) {
#if defined(MK_MUTATE) && MK_MUTATE == 3661
                force[i] = scale * load->p[i];
#else
                force[i] = scale * (line ? mk_lerp(load->p[i],load->q[i],t) : load->p[i]);
#endif
            }
            f[0] += force[0] * (1 - t); f[6] += force[0] * t;
            if (el->kind == MK_FRAME_TRUSS) continue;
            for (int p = 0; p < 2; p++) {
                double v[4], beta[4], grad[4], sign = p ? -1 : 1, value = force[1+p];
                mk_frame_shape_(t,L,mk_frame_bend_c_(el,L,p),v,beta,grad);
                f[1+p] += value * v[0]; f[5-p] += value * v[1] * sign;
                f[7+p] += value * v[2]; f[11-p] += value * v[3] * sign;
            }
        }
    }
    return mk_frame_finite_(f,12) ? 0 : -1;
}

/* Equilibrium of the piece to the left of x, including point loads exactly at the cut. The
   reported force and moment act on its +x face. The fibre shear factors convert [Vy,Vz,T]
   into local shear stress; with NULL the report gives the centroidal axial stress only. */
static inline int mk_frame_station(const mk_frame_model *m, const mk_frame_result *s, int e, double x,
                                   const mk_frame_fiber *fiber, mk_frame_cut *out)
{
    if (!m || !s || !out || e < 0 || e >= m->nm || m->nm != s->nm || m->nn != s->nn || !s->end ||
        !(x >= 0 && x <= 1) || m->nl < 0 || (m->nl && !m->load)) return -1;
    double L, R[9];
    if (mk_frame_geom_(m,e,&L,R)) return -1;
    const mk_frame_member *el = &m->member[e];
    const double *end = s->end + (size_t)12 * e;
    mk_frame_cut a = {0};
    double station = L * x;
    for (int i = 0; i < 3; i++) { a.force[i] = -end[i]; a.moment[i] = -end[i+3]; }
    a.moment[1] -= station * end[2]; a.moment[2] += station * end[1];
    for (int l = 0; l < m->nl; l++) {
        const mk_frame_load *load = &m->load[l];
        if (load->member != e) continue;
        if (!mk_frame_valid_load_(el,load)) return -1;
        if (load->kind == MK_FRAME_THERMAL || (load->kind == MK_FRAME_POINT && x < load->x)) continue;
        double first[3];
        for (int j = 0; j < 3; j++) {
            if (load->kind == MK_FRAME_POINT) {
                a.force[j] -= load->p[j]; first[j] = (L * (x - load->x)) * load->p[j];
            } else {
                /* Integral of q and of (station-s)*q for a linear q on [0,station]. */
                double qx = mk_lerp(load->p[j],load->q[j],x);
                a.force[j] -= station * (0.5 * load->p[j] + 0.5 * qx);
                first[j] = (station * station / 6) * (2 * load->p[j] + qx);
            }
        }
        a.moment[1] -= first[2]; a.moment[2] += first[1];
    }
    if (s->axial) {
        /* The initial-stress term does work N integral(v' delta-v' + w' delta-w') dx.
           A rigid rotation of the left piece therefore contributes N times its transverse offset. */
        if (!s->local || !isfinite(s->axial[e])) return -1;
        const double *u = s->local + (size_t)12 * e;
        double offset[2];
        for (int p = 0; p < 2; p++) {
            double delta = u[7+p] - u[1+p];
            if (el->kind == MK_FRAME_TRUSS) offset[p] = x * delta;
            else {
                double v[4], beta[4], grad[4], sign = p ? -1 : 1;
                mk_frame_shape_(x,L,mk_frame_bend_c_(el,L,p),v,beta,grad);
                offset[p] = v[2] * delta + sign * (v[1] * u[5-p] + v[3] * u[11-p]);
            }
        }
        a.moment[1] -= s->axial[e] * offset[1]; a.moment[2] += s->axial[e] * offset[0];
    }
    a.normal = a.force[0] / el->sec.A;
    if (fiber) {
        if (!isfinite(fiber->y) || !isfinite(fiber->z) ||
            !mk_frame_finite_(fiber->ty,3) || !mk_frame_finite_(fiber->tz,3)) return -1;
        if (el->kind != MK_FRAME_TRUSS) {
            a.normal += a.moment[1] * fiber->z / el->sec.Iy;
#if defined(MK_MUTATE) && MK_MUTATE == 3663
            a.normal += a.moment[2] * fiber->y / el->sec.Iz;
#else
            a.normal -= a.moment[2] * fiber->y / el->sec.Iz;
#endif
        }
        mk_v3 shear = mk_v3_make(a.force[1], a.force[2], a.moment[0]);
        a.tau_y = mk_v3_dot(shear,mk_frame_vec_(fiber->ty));
        a.tau_z = mk_v3_dot(shear,mk_frame_vec_(fiber->tz));
    }
    a.mises = hypot(a.normal,sqrt(3.0) * hypot(a.tau_y,a.tau_z));
#if defined(MK_MUTATE) && MK_MUTATE == 3688
    a.utilization = el->mat.yield > 0 ? a.mises / el->mat.E : -1;
#else
    a.utilization = el->mat.yield > 0 ? a.mises / el->mat.yield : -1;
#endif
    if (!mk_frame_finite_(a.force,3) || !mk_frame_finite_(a.moment,3) ||
        !isfinite(a.mises) || !isfinite(a.utilization)) return -1;
    *out = a;
    return 0;
}

typedef struct {
    double L, R[9], K[144], M[144], H[144], f[12], strain;
    /* Local motions = T times the two nodes' motions and the independent end angles. */
    int n, id[18];
    double T[12][18], rel[2][3][4];
    int hinge[2][3];
} mk_frame_el_;

typedef struct { double q[3][3]; unsigned used; } mk_frame_rot_;

typedef struct {
    const mk_frame_model *model;
    mk_frame_rot_ *rot;
    int n, nf;
    mk_frame_el_ *el;
    int *free_id;
    double *u0, *force;
} mk_frame_sys_;

static inline void mk_frame_result_free(mk_frame_result *r)
{
    if (r) {
        free(r->u); free(r->reaction); free(r->end); free(r->local); free(r->axial);
        *r = (mk_frame_result){0};
    }
}

static inline void mk_frame_modes_free(mk_frame_modes *s)
{
    if (s) {
        free(s->value); free(s->shape); free(s->local);
        *s = (mk_frame_modes){0};
    }
}

static inline void mk_frame_drop_(mk_frame_sys_ *s)
{
    free(s->el); free(s->rot); free(s->free_id); free(s->u0); free(s->force);
}

static inline int mk_frame_axes_(const double *a)
{
    int any = 0;
    for (int i = 0; i < 9; i++) any |= a[i] != 0;
    if (!any) return 0;
    if (!mk_frame_finite_(a, 9)) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3676)
    for (int i = 0; i < 3; i++)
        for (int j = 0; j <= i; j++) {
            double p = 0;
            for (int k = 0; k < 3; k++) p += a[3*i+k]*a[3*j+k];
            if (!(fabs(p - (i == j)) <= 1e-12)) return -1;
        }
    if (!(a[0]*(a[4]*a[8]-a[5]*a[7]) + a[1]*(a[5]*a[6]-a[3]*a[8]) +
          a[2]*(a[3]*a[7]-a[4]*a[6]) > 0)) return -1;
#endif
    return 1;
}

static inline double mk_frame_node_spring_(const mk_frame_node *v, int d)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3664
    (void)v; (void)d;
    return 0;
#else
    return v->spring[d];
#endif
}

static inline double mk_frame_joint_(const mk_frame_member *m, int end, int axis)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3666
    (void)m; (void)end; (void)axis;
    return 0;
#else
    return m->joint[end][axis];
#endif
}

/* An unrestrained joint need not follow an end's released spin. Keep the span of the
   rotations which move material or stretch springs. The omitted null component is zero
   in the minimum-length joint rotation, including for a hinge oblique to the nodal axes. */
static inline void mk_frame_observe_rotation_(mk_frame_rot_ *r, const double v[3])
{
    if (r->used == 7u) return;
    mk_v3 direction = mk_frame_vec_(v);
    if (direction.x == 0 && direction.y == 0 && direction.z == 0) return;
    direction = mk_v3_norm(direction);
    for (int pass = 0; pass < 2; pass++)
        for (int i = 0; i < 3; i++)
            if (r->used & (1u << i)) {
                mk_v3 q = mk_frame_vec_(r->q[i]);
                direction = mk_v3_sub(direction,mk_v3_scale(q,mk_v3_dot(q,direction)));
            }
    if (mk_v3_len(direction) <= 64*DBL_EPSILON) return;
    direction = mk_v3_norm(direction);
    int slot = 0;
    while (r->used & (1u << slot)) slot++;
    r->q[slot][0] = direction.x; r->q[slot][1] = direction.y; r->q[slot][2] = direction.z;
    r->used |= 1u << slot;
}

static inline void mk_frame_project3_(const mk_frame_rot_ *r, double v[3])
{
    if (r->used == 7u) return; /* complete spans keep the original axes */
    const mk_v3 src = mk_frame_vec_(v);
    for (int j = 0; j < 3; j++) v[j] = mk_v3_dot(mk_frame_vec_(r->q[j]),src);
}

static inline void mk_frame_expand3_(const mk_frame_rot_ *r, double v[3])
{
    if (r->used == 7u) return;
    double x[3] = {0};
    for (int j = 0; j < 3; j++)
        for (int k = 0; k < 3; k++) x[k] += r->q[j][k]*v[j];
    memcpy(v,x,sizeof x);
}

static inline int mk_frame_rotations_(mk_frame_sys_ *s)
{
    const mk_frame_model *m = s->model;
    for (int i = 0; i < m->nn; i++)
        for (int k = 0; k < 3; k++)
            if ((m->node[i].fixed & (1u << (3+k))) || m->node[i].spring[3+k] > 0) {
                s->rot[i].used |= 1u << k;
                s->rot[i].q[k][k] = 1;
            }
    for (int e = 0; e < m->nm; e++) {
        const mk_frame_member *v = &m->member[e];
        const mk_frame_el_ *b = &s->el[e];
        for (int end = 0; end < 2; end++) {
            mk_frame_rot_ *r = &s->rot[end ? v->b : v->a];
            const int base = 6*end;
            int count = v->kind == MK_FRAME_TRUSS ? 3 : 6;
            for (int k = 0; k < count; k++)
                mk_frame_observe_rotation_(r,b->T[base+k]+base+3);
            for (int k = 0; k < 3; k++)
                if (mk_frame_joint_(v,end,k) > 0) mk_frame_observe_rotation_(r,b->rel[end][k]);
        }
    }
    for (int i = 0; i < m->nn; i++) {
        mk_frame_rot_ *r = &s->rot[i];
        if (r->used == 7u) {
            for (int k = 0; k < 3; k++) s->free_id[6*i+3+k] = 1;
            continue;
        }
        double *load = s->force+6*i+3, applied[3], check[3];
        memcpy(applied,load,sizeof applied);
        mk_frame_project3_(r,load);
        memcpy(check,load,sizeof check); mk_frame_expand3_(r,check);
        double scale = fmax(fabs(applied[0]),fmax(fabs(applied[1]),fabs(applied[2])));
        for (int k = 0; k < 3; k++) {
            if (fabs(check[k]-applied[k]) > 256*DBL_EPSILON*scale) return -1;
            s->free_id[6*i+3+k] = (int)((r->used >> k) & 1u);
        }
    }
    for (int e = 0; e < m->nm; e++) {
        const mk_frame_member *v = &m->member[e];
        mk_frame_el_ *b = &s->el[e];
        for (int end = 0; end < 2; end++) {
            const mk_frame_rot_ *r = &s->rot[end ? v->b : v->a];
            if (r->used == 7u) continue;
            int base = 6*end;
            for (int k = 0; k < 6; k++) mk_frame_project3_(r,b->T[base+k]+base+3);
            for (int k = 0; k < 3; k++) mk_frame_project3_(r,b->rel[end][k]);
        }
    }
    return 0;
}

/* free_id is initially an activity flag, then the reduced equation number or -1.
   Translation mechanisms are retained. An unconnected joint rotation carries no equation. */
static inline int mk_frame_setup_(mk_frame_sys_ *s, const mk_frame_model *m, int dynamic)
{
    if (!m || m->nn < 1 || m->nm < 1 || m->nl < 0 || !m->node || !m->member ||
        (m->nl && !m->load) || m->nn > INT_MAX/6 || m->nm > (INT_MAX-6*m->nn)/6 ||
        (size_t)m->nm > SIZE_MAX / sizeof *s->el) return -1;
    s->model = m;
    int n = 6*m->nn;
    for (int e = 0; e < m->nm; e++)
        for (int end = 0; end < 2; end++) {
            const unsigned mask = m->member[e].release[end];
            if (mask > 7u || (mask && m->member[e].kind == MK_FRAME_TRUSS)) return -1;
            for (int k = 0; k < 3; k++) n += (int)((mask >> k) & 1u);
        }
    s->n = n;
    s->el = calloc((size_t)m->nm, sizeof *s->el);
    s->rot = calloc((size_t)m->nn,sizeof *s->rot);
    s->free_id = calloc((size_t)n, sizeof *s->free_id);
    s->u0 = calloc((size_t)n, sizeof *s->u0);
    s->force = calloc((size_t)n, sizeof *s->force);
    if (!s->el || !s->rot || !s->free_id || !s->u0 || !s->force) return -1;
    for (int i = 0; i < m->nn; i++) {
        const mk_frame_node *v = &m->node[i];
        if (v->fixed > 63u || mk_frame_axes_(v->axes) < 0 || !mk_frame_finite_(v->xyz,3)) return -1;
        for (int d = 0; d < 6; d++) {
            const int j = 6*i+d;
            if (!isfinite(v->prescribed[d]) || !isfinite(v->spring[d]) || v->spring[d] < 0) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 3677
            s->force[j] = isfinite(v->load[d]) ? v->load[d] : 0;
#else
            if (!isfinite(v->load[d])) return -1;
            s->force[j] = v->load[d];
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3667
            if (d >= 3) s->force[j] = 0;
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 3665)
            if (v->fixed & (1u << d)) s->u0[j] = v->prescribed[d];
#endif
            s->free_id[j] = d < 3 || v->spring[d] > 0;
        }
    }
    int next = 6*m->nn;
    for (int e = 0; e < m->nm; e++) {
        mk_frame_el_ *b = &s->el[e];
        const mk_frame_member *v = &m->member[e];
        if (v->a < 0 || v->a >= m->nn || v->b < 0 || v->b >= m->nn ||
            mk_frame_geom_(m,e,&b->L,b->R) || mk_frame_element_(v,b->L,b->K,b->M,b->H)) return -1;
        b->n = 12;
        for (int end = 0; end < 2; end++) {
            const int node = end ? v->b : v->a;
            const double *axes = m->node[node].axes;
            const int oriented = mk_frame_axes_(axes);
            for (int k = 0; k < 6; k++) b->id[6*end+k] = 6*node+k;
            for (int i = 0; i < 3; i++) {
                const int t = 6*end+i, r = t+3;
                const int released = (v->release[end] >> i) & 1u;
                double joint = mk_frame_joint_(v,end,i);
                if (!isfinite(joint) || joint < 0 || (!released && joint != 0)) return -1;
                for (int j = 0; j < 3; j++) {
                    double p = b->R[3*i+j];
                    if (oriented) {
                        p = 0;
                        for (int k = 0; k < 3; k++) p += b->R[3*i+k]*axes[3*j+k];
#if defined(MK_MUTATE) && MK_MUTATE == 3674
                        p = b->R[3*i+j];
#endif
                        /* Remove rounding noise only when the dot is within its own roundoff bound. */
                        double bound = 0;
                        for (int k = 0; k < 3; k++) bound += fabs(b->R[3*i+k]*axes[3*j+k]);
                        if (fabs(p) <= 4*DBL_EPSILON*bound) p = 0;
                    }
                    b->T[t][6*end+j] = p;
                    /* A physical end offset from its joint translates by theta cross offset. */
                    mk_v3 axis = mk_v3_make(j == 0, j == 1, j == 2);
                    if (oriented) axis = mk_frame_vec_(axes+3*j);
                    const mk_v3 arm = mk_frame_vec_(v->offset[end]);
                    double lever = mk_v3_dot(mk_frame_vec_(b->R+3*i),mk_v3_cross(axis,arm));
#if defined(MK_MUTATE) && MK_MUTATE == 3674
                    lever = 0;
#endif
                    b->T[t][6*end+3+j] = lever;
                    b->rel[end][i][j] = -p;
                    if (!released) b->T[r][6*end+3+j] = p;
                }
                b->hinge[end][i] = -1;
                if (released) {
                    const int j = b->n++;
                    b->id[j] = next++;
                    b->hinge[end][i] = j;
                    b->T[r][j] = 1;
                    b->rel[end][i][3] = 1;
                    /* With two torque-free ends the absolute spin is arbitrary in statics. */
                    s->free_id[b->id[j]] = dynamic || end != 0 || i != 0 ||
                        !(v->release[1]&1u) || joint > 0 || v->joint[1][0] > 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3687
                    s->free_id[b->id[j]] = 1;
#endif
                }
            }
        }
    }
    if (mk_frame_rotations_(s)) return -1;
    for (int i = 0; i < m->nl; i++) {
        const mk_frame_load *v = &m->load[i];
        if (v->member < 0 || v->member >= m->nm) return -1;
        mk_frame_el_ *b = &s->el[v->member];
        if (mk_frame_load_(&m->member[v->member], b->L, v, b->f)) return -1;
        if (v->kind == MK_FRAME_THERMAL) b->strain += v->strain;
    }
    for (int e = 0; e < m->nm; e++) {
        const mk_frame_el_ *b = &s->el[e];
        for (int j = 0; j < b->n; j++)
            for (int k = 0; k < 12; k++) s->force[b->id[j]] += b->T[k][j]*b->f[k];
        if (!isfinite(b->strain)) return -1;
    }
    if (!mk_frame_finite_(s->force,(size_t)n)) return -1;
    for (int j = 0; j < n; j++) {
        int fixed = j < 6*m->nn && (m->node[j/6].fixed & (1u << (j%6)));
        if (!fixed && !s->free_id[j] && s->force[j] != 0) return -1;
        s->free_id[j] = !fixed && s->free_id[j] ? s->nf++ : -1;
    }
    return 0;
}

/* 0 = elastic (plus initial stress if axial is supplied), 1 = consistent mass,
   2 = negative initial-stress matrix for the reference load in buckling. */
static inline int mk_frame_matrix_(const mk_frame_sys_ *s, int which, const double *axial, mk_csr *out)
{
    const mk_frame_model *m = s->model;
    long cap = 6L*m->nn;
    for (int e = 0; e < m->nm; e++) cap += s->el[e].n*s->el[e].n;
    if (cap > INT_MAX) return -1; /* mk_csr stores offsets in int. */
    int *ri = malloc((size_t)cap*sizeof *ri), *ci = malloc((size_t)cap*sizeof *ci);
    double *val = malloc((size_t)cap*sizeof *val);
    long used = 0;
    int rc = -1;
    if (!ri || !ci || !val) goto finish;
    if (which == 0) {
        for (int i = 0; i < 6*m->nn; i++) {
            double v = mk_frame_node_spring_(&m->node[i/6], i%6);
            if (v != 0) { ri[used] = ci[used] = i; val[used++] = v; }
        }
    }
    for (int e = 0; e < m->nm; e++) {
        const mk_frame_el_ *b = &s->el[e];
        const mk_frame_member *member = &m->member[e];
        double at[12][18] = {{0}}, block[18][18] = {{0}};
        for (int i = 0; i < 12; i++)
            for (int k = 0; k < 12; k++) {
                double v = which == 1 ? b->M[12*i+k] : b->K[12*i+k];
                if (which == 2) {
#if defined(MK_MUTATE) && MK_MUTATE == 3689
                    v = fabs(axial[e])*b->H[12*i+k];
#else
                    v = -axial[e]*b->H[12*i+k];
#endif
                }
                else if (which == 0 && axial) v += axial[e]*b->H[12*i+k];
                if (v != 0)
                    for (int j = 0; j < b->n; j++) at[i][j] += v*b->T[k][j];
            }
        for (int i = 0; i < b->n; i++)
            for (int j = i; j < b->n; j++)
                for (int k = 0; k < 12; k++) block[i][j] += b->T[k][i]*at[k][j];
        if (which == 0)
            for (int end = 0; end < 2; end++)
                for (int k = 0; k < 3; k++) {
                    const int h = b->hinge[end][k];
                    if (h < 0) continue;
                    const int pos[4] = {6*end+3,6*end+4,6*end+5,h};
                    double spring = mk_frame_joint_(member,end,k);
                    for (int i = 0; i < 4; i++)
                        for (int j = i; j < 4; j++)
                            block[pos[i]][pos[j]] += spring*b->rel[end][k][i]*b->rel[end][k][j];
                }
        for (int i = 0; i < b->n; i++)
            for (int j = i; j < b->n; j++) {
                const double v = block[i][j];
                if (!isfinite(v)) goto finish;
                if (v == 0) continue;
                ri[used] = b->id[i]; ci[used] = b->id[j]; val[used++] = v;
                if (i != j) { ri[used] = b->id[j]; ci[used] = b->id[i]; val[used++] = v; }
            }
    }
    rc = mk_csr_from_triplets(out,s->n,used,ri,ci,val);
    if (!rc && !mk_frame_finite_(out->val,(size_t)out->rowptr[out->n])) { mk_csr_free(out); rc = -1; }
finish:
    free(ri); free(ci); free(val);
    return rc;
}

typedef struct { int n, bw; double *band, *scale; } mk_frame_factor_;

static inline void mk_frame_unfactor_(mk_frame_factor_ *f)
{
    free(f->band); free(f->scale);
    *f = (mk_frame_factor_){0};
}

/* Equilibrate translational and rotational coordinates before testing pivots. */
static inline int mk_frame_chol_(const mk_frame_sys_ *s, const mk_csr *a, mk_frame_factor_ *f)
{
    const int n = s->nf;
    int bw = 0;
    f->n = n;
    if (!n) return 0;
    f->scale = calloc((size_t)n,sizeof *f->scale);
    if (!f->scale) return -1;
    for (int i = 0; i < s->n; i++) {
        const int r = s->free_id[i];
        if (r < 0) continue;
        for (int k = a->rowptr[i]; k < a->rowptr[i+1]; k++) {
            const int c = s->free_id[a->col[k]];
            if (c < 0) continue;
            if (r == c && a->val[k] > 0) f->scale[r] = 1/sqrt(a->val[k]);
            if (r-c > bw && a->val[k] != 0) bw = r-c;
        }
        if (!(f->scale[r] > 0 && isfinite(f->scale[r]))) return -1;
    }
    const size_t stride = (size_t)bw+1;
    if ((size_t)n > SIZE_MAX / sizeof(double) / stride) return -1;
    f->bw = bw;
    f->band = calloc((size_t)n*stride,sizeof *f->band);
    if (!f->band) return -1;
    for (int i = 0; i < s->n; i++) {
        const int r = s->free_id[i];
        if (r < 0) continue;
        for (int k = a->rowptr[i]; k < a->rowptr[i+1]; k++) {
            const int c = s->free_id[a->col[k]];
            if (c >= 0 && c <= r && a->val[k] != 0)
                f->band[(size_t)c*stride+(r-c)] = (a->val[k]*f->scale[r])*f->scale[c];
        }
    }
    if (mk_band_chol(f->band,n,bw,n)) return -1;
    for (int r = 0; r < n; r++)
        if (!(f->band[(size_t)r*stride] > sqrt(64*DBL_EPSILON))) return -1;
    return 0;
}

static inline int mk_frame_equilibrium_(const mk_frame_sys_ *s, const mk_csr *a, double *x)
{
    mk_frame_factor_ f = {0};
    int rc = -1;
    double *b = NULL;
    if (mk_frame_chol_(s,a,&f)) goto finish;
    b = calloc((size_t)(s->nf ? s->nf : 1), sizeof *b);
    if (!b) goto finish;
    for (int i = 0; i < s->n; i++) {
        const int r = s->free_id[i];
        if (r < 0) { x[i] = s->u0[i]; continue; }
        double rhs = s->force[i];
        for (int k = a->rowptr[i]; k < a->rowptr[i+1]; k++) rhs -= a->val[k]*s->u0[a->col[k]];
        b[r] = rhs*f.scale[r];
    }
    mk_band_solve(f.band,f.n,f.bw,b);
    for (int i = 0; i < s->n; i++)
        if (s->free_id[i] >= 0) x[i] = b[s->free_id[i]]*f.scale[s->free_id[i]];
    rc = mk_frame_finite_(x,(size_t)s->n) ? 0 : -1;
finish:
    mk_frame_unfactor_(&f); free(b);
    return rc;
}

static inline void mk_frame_local_(const mk_frame_el_ *b, const double *x, double *v)
{
    for (int i = 0; i < 12; i++) {
        double d = 0;
        for (int j = 0; j < b->n; j++) d += b->T[i][j]*x[b->id[j]];
        v[i] = d;
    }
}

/* The integral of the axial constitutive equation gives the length-mean axial force,
   including constrained thermal expansion. Member subdivision resolves a varying force. */
static inline int mk_frame_axial_(const mk_frame_sys_ *s, const double *x, double *axial)
{
    for (int e = 0; e < s->model->nm; e++) {
        const mk_frame_member *m = &s->model->member[e];
        const mk_frame_el_ *b = &s->el[e];
        double u[12];
        mk_frame_local_(b,x,u);
        axial[e] = m->mat.E*m->sec.A*((u[6]-u[0])/b->L-b->strain);
        if (!isfinite(axial[e])) return -1;
    }
    return 0;
}

static inline int mk_frame_recover_(const mk_frame_sys_ *s, const mk_csr *a, const double *x,
                                   const double *axial, mk_frame_result *out)
{
    mk_frame_result r = {0};
    const size_t dn = 6*(size_t)s->model->nn, de = 12*(size_t)s->model->nm;
    r.nn = s->model->nn; r.nm = s->model->nm;
    r.u = malloc(dn*sizeof *r.u); r.reaction = malloc(dn*sizeof *r.reaction);
    r.end = malloc(de*sizeof *r.end); r.local = malloc(de*sizeof *r.local);
    if (axial) r.axial = malloc((size_t)r.nm*sizeof *r.axial);
    if (!r.u || !r.reaction || !r.end || !r.local || (axial && !r.axial)) goto fail;
    if (axial) memcpy(r.axial,axial,(size_t)r.nm*sizeof *axial);
    memcpy(r.u,x,dn*sizeof *x);
    for (size_t i = 0; i < dn; i++) {
        double v = -s->force[i];
        for (int k = a->rowptr[i]; k < a->rowptr[i+1]; k++) v += a->val[k]*x[a->col[k]];
#if defined(MK_MUTATE) && MK_MUTATE == 3669
        v = -v;
#endif
        r.reaction[i] = v;
    }
    for (int i = 0; i < r.nn; i++) {
        mk_frame_expand3_(&s->rot[i],r.u+6*i+3);
        mk_frame_expand3_(&s->rot[i],r.reaction+6*i+3);
    }
    for (int e = 0; e < r.nm; e++) {
        const mk_frame_el_ *b = &s->el[e];
        double *u = r.local+12*(size_t)e;
        mk_frame_local_(b,x,u);
        for (int i = 0; i < 12; i++) {
            double v = -b->f[i];
#if defined(MK_MUTATE) && MK_MUTATE == 3668
            v = 0;
#endif
            for (int j = 0; j < 12; j++)
                v += (b->K[12*i+j]+(axial ? axial[e]*b->H[12*i+j] : 0))*u[j];
            r.end[12*(size_t)e+i] = v;
        }
    }
    if (!mk_frame_finite_(r.reaction,dn) || !mk_frame_finite_(r.end,de) ||
        !mk_frame_finite_(r.local,de)) goto fail;
    *out = r;
    return 0;
fail:
    mk_frame_result_free(&r);
    return -1;
}

/* Each class measures convergence in its own units (translations or rotations). */
static inline int mk_frame_converged_(const mk_frame_sys_ *s, const double *a, const double *b, double tol)
{
    double d[2] = {0}, ref[2] = {0};
    for (int i = 0; i < s->n; i++) {
        if (s->free_id[i] < 0) continue;
        int k = i >= 6*s->model->nn || i%6 >= 3;
        d[k] = fmax(d[k],fabs(a[i]-b[i]));
        ref[k] = fmax(ref[k],fmax(fabs(a[i]),fabs(b[i])));
    }
    return d[0] <= tol*ref[0] && d[1] <= tol*ref[1];
}

static inline int mk_frame_statics_(const mk_frame_model *m, double tol, int maxit, mk_frame_result *out)
{
    if (!out) return -1;
    mk_frame_sys_ s = {0};
    mk_csr a = {0};
    double *x = NULL, *next = NULL, *axial = NULL;
    int rc = -1;
    if (mk_frame_setup_(&s,m,0) || mk_frame_matrix_(&s,0,NULL,&a)) goto finish;
    x = malloc((size_t)s.n*sizeof *x);
    if (!x || mk_frame_equilibrium_(&s,&a,x)) goto finish;
    if (!maxit) { rc = mk_frame_recover_(&s,&a,x,NULL,out); goto finish; }
    next = malloc((size_t)s.n*sizeof *next); axial = malloc((size_t)m->nm*sizeof *axial);
    if (!next || !axial) goto finish;
    for (int it = 0; it < maxit; it++) {
        mk_csr_free(&a);
        if (mk_frame_axial_(&s,x,axial)) goto finish;
#if defined(MK_MUTATE) && MK_MUTATE == 3670
        for (int e = 0; e < m->nm; e++) axial[e] = -axial[e];
#endif
        if (mk_frame_matrix_(&s,0,axial,&a) || mk_frame_equilibrium_(&s,&a,next)) goto finish;
        int converged = mk_frame_converged_(&s,x,next,tol);
#if defined(MK_MUTATE) && MK_MUTATE == 3675
        converged = 1;
#endif
        if (converged) { rc = mk_frame_recover_(&s,&a,next,axial,out); break; }
        double *swap = x; x = next; next = swap;
    }
finish:
    free(x); free(next); free(axial);
    mk_csr_free(&a); mk_frame_drop_(&s);
    return rc;
}

static inline int mk_frame_static(const mk_frame_model *m, mk_frame_result *out)
{
    return mk_frame_statics_(m,0,0,out);
}

static inline int mk_frame_pdelta(const mk_frame_model *m, double reltol, int maxiter, mk_frame_result *out)
{
    if (!(reltol > 0 && reltol < 1) || maxiter < 1) return -1;
    return mk_frame_statics_(m,reltol,maxiter,out);
}

/* B = L^-1 D W D L^-T, for the reduced pencil and a factor of D A D = L L^T.
   Inverting the stiffness side keeps a singular or mixed-sign stress matrix admissible. */
static inline void mk_frame_congruence_(const mk_frame_sys_ *s, const mk_frame_factor_ *f,
                                       const mk_csr *w, double *b, double *column)
{
    const int n = f->n;
    for (int i = 0; i < s->n; i++) {
        int r = s->free_id[i];
        if (r < 0) continue;
        for (int k = w->rowptr[i]; k < w->rowptr[i+1]; k++) {
            int c = s->free_id[w->col[k]];
            if (c >= 0) b[(size_t)r*n+c] = (f->scale[r]*w->val[k])*f->scale[c];
        }
    }
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) column[i] = b[(size_t)i*n+j];
        mk_band_fwd(f->band,n,f->bw,n,column);
        for (int i = 0; i < n; i++) b[(size_t)i*n+j] = column[i];
    }
    for (int i = 0; i < n; i++) mk_band_fwd(f->band,n,f->bw,n,b+(size_t)i*n);
}

static inline int mk_frame_mode_(const mk_frame_sys_ *s, const mk_frame_factor_ *f, const double *vec,
                                int col, double *work, double *x, double *node, double *local)
{
    for (int i = 0; i < f->n; i++) work[i] = vec[(size_t)i*f->n+col];
    mk_band_back(f->band,f->n,f->bw,f->n,work);
    double pivot = 0;
    for (int i = 0; i < s->n; i++) {
        const int j = s->free_id[i];
        x[i] = j < 0 ? 0 : f->scale[j]*work[j];
        if (!isfinite(x[i])) return -1;
        if (fabs(x[i]) > fabs(pivot)) pivot = x[i];
    }
    if (pivot == 0) return -1;
    for (int i = 0; i < s->n; i++) x[i] /= pivot;
    memcpy(node,x,6*(size_t)s->model->nn*sizeof *x);
    for (int i = 0; i < s->model->nn; i++) mk_frame_expand3_(&s->rot[i],node+6*i+3);
    for (int e = 0; e < s->model->nm; e++) mk_frame_local_(&s->el[e],x,local+12*(size_t)e);
#if defined(MK_MUTATE) && MK_MUTATE == 3673
    memset(local,0,12*(size_t)s->model->nm*sizeof *local);
#endif
    return mk_frame_finite_(local,12*(size_t)s->model->nm) ? 0 : -1;
}

static inline int mk_frame_spectrum_(const mk_frame_model *m, int requested, int buck, mk_frame_modes *out)
{
    if (!out || requested < 1) return -1;
    mk_frame_sys_ s = {0};
    mk_frame_factor_ f = {0};
    mk_frame_modes modes = {0};
    mk_csr k = {0}, w = {0};
    double *x = NULL, *axial = NULL, *b = NULL, *v = NULL, *eval = NULL, *tmp = NULL;
    int rc = -1, inverse = 1;
    if (mk_frame_setup_(&s,m,!buck)) goto finish;
    const int n = s.nf;
    if (n < requested || n > 46340 || mk_frame_matrix_(&s,0,NULL,&k)) goto finish;
    x = malloc((size_t)s.n*sizeof *x);
    if (!x) goto finish;
    if (buck) {
        axial = malloc((size_t)m->nm*sizeof *axial);
        if (!axial || mk_frame_equilibrium_(&s,&k,x) || mk_frame_axial_(&s,x,axial)) goto finish;
    }
    if (mk_frame_matrix_(&s,buck ? 2 : 1,axial,&w)) goto finish;
    if (mk_frame_chol_(&s,&k,&f)) {
        if (buck) goto finish;
#if defined(MK_MUTATE) && MK_MUTATE == 3686
        goto finish;
#endif
        /* A free structure has rigid modes. Use its mass as the positive metric. */
        mk_frame_unfactor_(&f);
        if (mk_frame_chol_(&s,&w,&f)) goto finish;
        inverse = 0;
    }
    b = calloc((size_t)n*n,sizeof *b); v = malloc((size_t)n*n*sizeof *v);
    eval = malloc((size_t)n*sizeof *eval); tmp = malloc((size_t)n*sizeof *tmp);
    if (!b || !v || !eval || !tmp) goto finish;
    mk_frame_congruence_(&s,&f,inverse ? &w : &k,b,tmp);
    if (mk_sym_eig(b,n,v,eval) < 0) goto finish;
    const double radius = fmax(fabs(eval[0]),fabs(eval[n-1]));
    const double noise = (32*DBL_EPSILON*n)*radius;
    if (!inverse && eval[0] < -noise) goto finish;
    size_t dn = 6*(size_t)m->nn, de = 12*(size_t)m->nm;
    if ((size_t)requested > SIZE_MAX/sizeof(double)/dn || (size_t)requested > SIZE_MAX/sizeof(double)/de) goto finish;
    modes.nn = m->nn; modes.nm = m->nm; modes.count = requested;
    modes.value = malloc((size_t)requested*sizeof *modes.value);
    modes.shape = malloc((size_t)requested*dn*sizeof *modes.shape);
    modes.local = malloc((size_t)requested*de*sizeof *modes.local);
    if (!modes.value || !modes.shape || !modes.local) goto finish;
    for (int j = 0; j < requested; j++) {
        int col = inverse ? n-1-j : j;
        double val = eval[col];
        if (inverse) {
            if (!(val > noise)) goto finish;
            val = 1/val;
        } else if (val <= noise) val = 0;
        modes.value[j] = buck ? val : sqrt(val)/(2*MK_QUAD_PI);
#if defined(MK_MUTATE) && MK_MUTATE == 3671
        if (!buck) modes.value[j] *= 2*MK_QUAD_PI;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3672
        if (buck) modes.value[j] *= 0.5;
#endif
        if (!isfinite(modes.value[j]) || mk_frame_mode_(&s,&f,v,col,tmp,x,
                modes.shape+(size_t)j*dn,modes.local+(size_t)j*de)) goto finish;
    }
    *out = modes;
    modes = (mk_frame_modes){0};
    rc = 0;
finish:
    free(x); free(axial); free(b); free(v); free(eval); free(tmp);
    mk_frame_modes_free(&modes); mk_frame_unfactor_(&f);
    mk_csr_free(&k); mk_csr_free(&w); mk_frame_drop_(&s);
    return rc;
}

static inline int mk_frame_frequency(const mk_frame_model *m, int requested, mk_frame_modes *out)
{
    return mk_frame_spectrum_(m,requested,0,out);
}

static inline int mk_frame_buckling(const mk_frame_model *m, int requested, mk_frame_modes *out)
{
    return mk_frame_spectrum_(m,requested,1,out);
}

#endif
