/* MADE UP welded chassis fixtures. All coordinates, tube dimensions, joint idealizations,
   material properties and test loads are invented. Each path is one physical tube; its
   entries are bends, welded intersections or fixture points. Subdivide between entries.
   --table prints the SIMULATED responses in SI units. */
#include "../include/mk_frame.h"
#include "t.h"
#include <stdlib.h>
#include <string.h>

typedef struct { int section, n, node[7]; } tube;
typedef struct {
    const char *name;
    const double (*xyz)[3];
    int nn;
    const tube *tubes;
    int nt, rear[2], front[2], seat[2];
    double force, seat_load;
} fixture;

/* x points forward, y left, z up. Coordinates in m. */
static const double kart_xyz[][3] = {
    {0,.29,.04},{.17,.32,.04},{.34,.35,.02},{.54,.35,0},{.75,.31,.01},{.96,.23,.03},{1.16,.20,.05},
    {0,-.29,.04},{.17,-.32,.04},{.34,-.35,.02},{.54,-.35,0},{.75,-.31,.01},{.96,-.23,.03},{1.16,-.20,.05},
    {1.16,.48,.05},{1.16,-.48,.05},{0,.38,.04},{0,-.38,.04},
    {.37,.22,.12},{.52,.21,.14},{.68,.20,.12},{.37,-.22,.12},{.52,-.21,.14},{.68,-.20,.12},
    {.17,0,.04},{.54,0,0},{.96,0,.03},{0,0,.04}
};
static const tube kart_tubes[] = {
    {0,7,{0,1,2,3,4,5,6}}, {0,7,{7,8,9,10,11,12,13}},
    {0,4,{14,6,13,15}}, {0,5,{16,0,27,7,17}}, {0,3,{1,24,8}},
    {0,3,{3,25,10}}, {0,3,{5,26,12}},
    {1,5,{2,18,19,20,4}}, {1,5,{9,21,22,23,11}}, {1,2,{19,22}},
    {1,2,{24,19}}, {1,2,{24,22}}, {1,2,{25,20}}, {1,2,{25,23}},
    {1,2,{18,27}}, {1,2,{21,27}}, {1,2,{4,26}}, {1,2,{11,26}}, {1,2,{2,22}}
};
static const double truck_xyz[][3] = {
    {0,.54,0},{0,-.54,0},{1.05,.53,.02},{1.05,-.53,.02},
    {1.80,.52,.04},{1.80,-.52,.04},{2.65,.52,.06},{2.65,-.52,.06},
    {3.45,.60,.07},{3.45,-.60,.07},{2.45,.55,1.12},{2.45,-.55,1.12},
    {1.20,.56,1.18},{1.20,-.56,1.18},{1.72,.31,.22},{1.72,-.31,.22}
};
static const tube truck_tubes[] = {
    {2,5,{0,2,4,6,8}}, {2,5,{1,3,5,7,9}}, {2,2,{0,1}}, {2,2,{8,9}},
    {3,4,{2,12,13,3}}, {3,4,{6,10,11,7}},
    {3,2,{12,10}}, {3,2,{13,11}}, {3,2,{12,11}}, {3,2,{0,12}}, {3,2,{1,13}},
    {3,2,{10,8}}, {3,2,{11,9}}, {3,4,{4,14,15,5}}, {3,2,{14,12}}, {3,2,{15,13}},
    {3,2,{2,10}}, {3,2,{3,11}}, {3,2,{3,6}}
};
#define COUNT(a) ((int)(sizeof(a)/sizeof((a)[0])))
static const fixture sample[] = {
    {"kart",kart_xyz,COUNT(kart_xyz),kart_tubes,COUNT(kart_tubes),
     {16,17},{14,15},{19,22},25,150},
    {"truck",truck_xyz,COUNT(truck_xyz),truck_tubes,COUNT(truck_tubes),
     {0,1},{8,9},{14,15},150,600}
};

/* Right-handed rotated coordinate axes, in world coordinates, as rows. */
static const double axes[9] = {2./3,-2./3,1./3, 1./3,2./3,2./3, -2./3,-1./3,2./3};

static void rotate(const double a[3], double b[3], int turned)
{
    if (turned) {
        for (int j=0;j<3;j++) b[j]=a[0]*axes[j]+a[1]*axes[3+j]+a[2]*axes[6+j];
    } else memcpy(b,a,3*sizeof *b);
}

typedef struct {
    mk_frame_model model;
    mk_frame_node *v;
    mk_frame_member *e;
} mesh;

static int build(const fixture *f, int split, int turned, mesh *b)
{
    const double E=205e9, nu=.29;
    const mk_frame_material material={E,E/(2*(1+nu)),7800,300e6};
    mk_frame_section sec[4];
    if (mk_frame_round(.030,.0018,nu,&sec[0]) || mk_frame_round(.022,.0014,nu,&sec[1]) ||
        mk_frame_box(.065,.120,.0035,&sec[2]) || mk_frame_round(.048,.0024,nu,&sec[3])) return -1;
    int spans=0;
    for (int i=0;i<f->nt;i++) spans+=f->tubes[i].n-1;
    const int nn=f->nn+(split-1)*spans, ne=split*spans;
    b->v=calloc((size_t)nn,sizeof *b->v);
    b->e=calloc((size_t)ne,sizeof *b->e);
    if (!b->v || !b->e) return -1;
    b->model=(mk_frame_model){nn,ne,0,b->v,b->e,NULL};
    for (int i=0;i<f->nn;i++) rotate(f->xyz[i],b->v[i].xyz,turned);
    if (turned)
        for (int i=0;i<nn;i++) memcpy(b->v[i].axes,axes,sizeof axes);
    int next=f->nn, e=0;
    for (int i=0;i<f->nt;i++) {
        const tube *t=&f->tubes[i];
        for (int s=1;s<t->n;s++) {
            int a=t->node[s-1], z=t->node[s], prev=a;
            /* A horizontal local y makes the rectangular rails' deeper axis vertical. */
            double ref[3]={f->xyz[a][1]-f->xyz[z][1],f->xyz[z][0]-f->xyz[a][0],0}, axis[3];
            if (ref[0]==0 && ref[1]==0) ref[0]=1;
            rotate(ref,axis,turned);
            for (int k=1;k<=split;k++) {
                const int v=k==split ? z : next++;
                if (k!=split) for (int j=0;j<3;j++)
                    b->v[v].xyz[j]=b->v[a].xyz[j]+(b->v[z].xyz[j]-b->v[a].xyz[j])*k/split;
                b->e[e]=(mk_frame_member){.a=prev,.b=v,.kind=MK_FRAME_TIMO,.mat=material,.sec=sec[t->section]};
                memcpy(b->e[e].ref,axis,sizeof axis);
                prev=v;
                e++;
            }
        }
    }
    b->v[f->rear[0]].fixed=b->v[f->rear[1]].fixed=63;
    return 0;
}

enum { ORIG_DOF=6*COUNT(kart_xyz) };
typedef struct {
    int nn, ne;
    double torsion, bending, angle, drop, freq[3];
    double disp[2][ORIG_DOF], shape[3][ORIG_DOF];
    double twist_balance, bend_balance, work_error[2];
} response;

/* Double strain energy from the member ends vs. work of the applied nodal forces.
   Fixed supports and perfect joints do zero work on these two models. */
static double work_error(const mk_frame_result *r, double applied)
{
    double internal=0;
    for (int e=0;e<r->nm;e++)
        for (int d=0;d<12;d++) internal+=r->local[12*e+d]*r->end[12*e+d];
    return fabs(internal-applied)/(fabs(applied)+1e-200);
}

static int run(const fixture *f, int split, int turned, response *out)
{
    mesh b={0};
    mk_frame_result r={0};
    mk_frame_modes modes={0};
    int status=-1;
    if (build(f,split,turned,&b)) goto done;
    out->nn=b.model.nn;
    out->ne=b.model.nm;
    const int left=f->front[0], right=f->front[1];
    const double track=f->xyz[left][1]-f->xyz[right][1];
    b.v[left].load[2]=f->force;
    b.v[right].load[2]=-f->force;
    if (mk_frame_static(&b.model,&r)) goto done;
    const double travel=r.u[6*left+2]-r.u[6*right+2];
    out->angle=travel/track;
    out->torsion=f->force*track/out->angle;
    out->work_error[0]=work_error(&r,f->force*travel);
    double moment=0;
    for (int j=0;j<2;j++) {
        int n=f->rear[j];
        moment+=r.reaction[6*n+3]+f->xyz[n][1]*r.reaction[6*n+2]-f->xyz[n][2]*r.reaction[6*n+1];
    }
    out->twist_balance=moment/(-f->force*track);
    memcpy(out->disp[0],r.u,6*(size_t)f->nn*sizeof *r.u);
    mk_frame_result_free(&r);
    b.v[left].load[2]=b.v[right].load[2]=0;
    if (mk_frame_frequency(&b.model,3,&modes)) goto done;
    for (int i=0;i<3;i++) {
        out->freq[i]=modes.value[i];
        memcpy(out->shape[i],modes.shape+(size_t)i*6*b.model.nn,6*(size_t)f->nn*sizeof *r.u);
    }
    /* Bending fixture: rear clamps, front mounts on vertical rollers, seat load split equally. */
    b.v[left].fixed=b.v[right].fixed=4;
    b.v[f->seat[0]].load[2]=b.v[f->seat[1]].load[2]=-f->seat_load/2;
    if (mk_frame_static(&b.model,&r)) goto done;
    out->drop=-(r.u[6*f->seat[0]+2]+r.u[6*f->seat[1]+2])/2;
    out->bending=f->seat_load/out->drop;
    out->work_error[1]=work_error(&r,f->seat_load*out->drop);
    double reaction=0;
    for (int j=0;j<2;j++) reaction+=r.reaction[6*f->rear[j]+2]+r.reaction[6*f->front[j]+2];
    out->bend_balance=reaction/f->seat_load;
    memcpy(out->disp[1],r.u,6*(size_t)f->nn*sizeof *r.u);
    status=0;
done:
    mk_frame_modes_free(&modes);
    mk_frame_result_free(&r);
    free(b.v); free(b.e);
    return status;
}

static int near(double a, double b, double tol)
{
    return isfinite(a) && isfinite(b) && fabs(a-b)<=tol*fmax(fabs(a),fabs(b));
}

/* Nodal components are expressed in the rotated fixture's own axes. Mode size and sign are free. */
static int vectors(const double *a, const double *b, int n, int mode)
{
    double norm=0, error=0, dot=0, b2=0;
    for (int i=0;i<n;i++) { dot+=a[i]*b[i]; b2+=b[i]*b[i]; }
    if (!(b2>0)) return 0;
    const double scale=mode ? dot/b2 : 1;
    for (int i=0;i<n;i++) {
        norm=fmax(norm,fabs(a[i]));
        error=fmax(error,fabs(a[i]-scale*b[i]));
    }
    return norm>0 && error<=norm*1e-7;
}

static void print_row(const fixture *f, int split, const response *r)
{
    const double lbf=4.4482216152605, foot=.3048, inch=.0254;
    printf("SIMULATED\t%s\t%d\t%d\t%d\t%d\t%d\t%.9g\t%.9g\t%.9g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.9g\t%.9g\t%.9g\t%.9g\n",
           f->name,split,f->nt,f->nn,r->nn,r->ne,f->force,
           f->force*(f->xyz[f->front[0]][1]-f->xyz[f->front[1]][1]),f->seat_load,
           r->angle,r->drop,r->torsion,r->bending,r->freq[0],r->freq[1],r->freq[2],
           r->torsion*(T_PI/180)/(lbf*foot),r->bending*inch/lbf,
           100*lbf*foot/r->torsion*(180/T_PI),1000*lbf/r->bending/inch);
}

static void examine(const fixture *f, int which, int table)
{
    response mesh_rows[3]={0}, rotation={0};
    int ok=1;
    for (int i=0;i<3;i++) {
        if (run(f,i+1,0,&mesh_rows[i])) { ok=0; break; }
        if (table) print_row(f,i+1,&mesh_rows[i]);
    }
    if (table) { if (!ok) wrong++; return; }
    if (ok) ok=run(f,1,1,&rotation)==0;
    int torsion=ok, bending=ok, modes=ok;
    double torque_reference=1, force_reference=1, frequency_units=1;
#if defined(MK_MUTATE) && (MK_MUTATE == 3678 || MK_MUTATE == 3681)
    if (which==(MK_MUTATE==3681)) torque_reference=.5; /* wrong reference: half the spindle separation */
#elif defined(MK_MUTATE) && (MK_MUTATE == 3679 || MK_MUTATE == 3682)
    if (which==(MK_MUTATE==3682)) force_reference=.5; /* wrong reference: load at just one seat mount */
#elif defined(MK_MUTATE) && (MK_MUTATE == 3680 || MK_MUTATE == 3683)
    if (which==(MK_MUTATE==3683)) frequency_units=2*T_PI; /* wrong reference: rad/s against Hz */
#endif
    (void)which;
    const int n=6*f->nn;
    for (int i=0;i<3;i++) {
        const response *r=&mesh_rows[i];
        torsion &= r->torsion>0 && r->work_error[0]<1e-7 && near(r->twist_balance,torque_reference,1e-7)
                   && near(r->torsion,mesh_rows[0].torsion,1e-7);
        bending &= r->bending>0 && r->work_error[1]<1e-7 && near(r->bend_balance,force_reference,1e-7)
                   && near(r->bending,mesh_rows[0].bending,1e-7);
        modes &= r->freq[0]>0 && r->freq[1]>r->freq[0] && r->freq[2]>r->freq[1];
    }
    torsion &= near(rotation.torsion,mesh_rows[0].torsion,1e-7) && vectors(mesh_rows[0].disp[0],rotation.disp[0],n,0);
    bending &= near(rotation.bending,mesh_rows[0].bending,1e-7) && vectors(mesh_rows[0].disp[1],rotation.disp[1],n,0);
    for (int j=0;j<3;j++) {
        double a=mesh_rows[0].freq[j], b=mesh_rows[1].freq[j], c=mesh_rows[2].freq[j];
        modes &= b<=a*(1+1e-8) && c<=b*(1+1e-8) && fabs(c-b)<=.01*c &&
                 fabs(c-b)<=.6*fabs(b-a)+1e-8*c && near(rotation.freq[j],a*frequency_units,1e-7)
                 && vectors(mesh_rows[0].shape[j],rotation.shape[j],n,1);
    }
    CHECK(torsion,"%s spindle torsion equals the rear reaction couple, gives consistent work and survives rotation and subdivision",f->name);
    CHECK(bending,"%s seat bending balances the vertical supports, gives consistent work and survives rotation and subdivision",f->name);
    CHECK(modes,"%s first three rear-clamped modes rotate with the frame and converge under span subdivision",f->name);
}

int main(int argc, char **argv)
{
    int table=argc==2 && strcmp(argv[1],"--table")==0;
    if (argc!=1 && !table) return 2;
    if (table) puts("state\tframe\tsegments_per_span\tphysical_tubes\tfixture_nodes\tmesh_nodes\tbeam_elements\tspindle_force_N\tapplied_couple_Nm\tseat_load_N\tspindle_twist_rad\tseat_drop_m\ttorsion_Nm_per_rad\tbending_N_per_m\tf1_Hz\tf2_Hz\tf3_Hz\ttorsion_lbf_ft_per_deg\tbending_lbf_per_in\ttwist_deg_per_100_lbf_ft\tseat_in_per_1000_lbf");
    for (int i=0;i<COUNT(sample);i++) examine(&sample[i],i,table);
    return wrong;
}
