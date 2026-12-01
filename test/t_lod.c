/* LOD checks use synthetic geometry only. */
#include "../include/mk_lod.h"
#include "t.h"

static unsigned char *contents(FILE *f, size_t *n)
{
    long count = ftell(f);
    if (count < 0 || fseek(f,0,SEEK_SET)) return NULL;
    unsigned char *p = malloc((size_t)count);
    if (!p || fread(p,1,(size_t)count,f) != (size_t)count) { free(p); return NULL; }
    *n = (size_t)count;
    return p;
}

static void pack_checks(const mk_lod_mesh *a, const mk_lod_mesh *b)
{
    const mk_lod_mesh *meshes[2] = {a,b};
    FILE *f = tmpfile(), *g = tmpfile();
    unsigned char *bytes = NULL, *rebuilt = NULL;
    mk_lod_writer writer = {0};
    mk_lod_pack p = {0};
    CHECK(f && g,"two temporary layer files opened");
    if (!f || !g) goto done;
    const char *e = mk_lod_writer_begin(&writer,f);
    for (int i = 0; !e && i < 2; ++i) {
        const mk_lod_mesh *m = meshes[i];
        e = mk_lod_writer_part(&writer,13+i,m->lo,m->hi);
        for (unsigned j = 0; !e && j < m->nl; ++j) e = mk_lod_writer_level(&writer,m->levels+j);
    }
    if (!e) e = mk_lod_writer_finish(&writer);
    mk_lod_writer_free(&writer);
    size_t n = 0, m = 0;
    if (!e) bytes = contents(f,&n);
    CHECK(!e && bytes,"encode layer with two distinct parts");
    if (!bytes) goto done;
    e = mk_lod_pack_open(&p,bytes,n);
    CHECK(!e && p.npart == 2 && p.parts[0].id == 13 && p.parts[1].id == 14 &&
          p.parts[0].nlevel == a->nl && p.parts[1].nlevel == b->nl,"open complete part and level tables");
    if (e || p.npart != 2) goto done;
    e = mk_lod_writer_begin(&writer,g);
    for (size_t i = 0; !e && i < p.npart; ++i) {
        const mk_lod_disk_part *part = p.parts+i;
        e = mk_lod_writer_part(&writer,part->id,part->lo,part->hi);
        for (size_t j = 0; !e && j < part->nlevel; ++j)
            e = mk_lod_writer_view(&writer,mk_lod_packed_level(&p,i,j));
    }
    if (!e) e = mk_lod_writer_finish(&writer);
    if (!e) rebuilt = contents(g,&m);
    CHECK(rebuilt && m == n && !memcmp(bytes,rebuilt,n),"mapped payload re-encoded byte for byte");
    uint64_t offset = p.parts[0].levels_off;
    mk_lod_level_view v = mk_lod_packed_level(&p,0,a->nl-1);
    size_t at = (size_t)v.level->clusters_off;
    bytes[at] ^= 1;
    e = mk_lod_pack_open(&p,bytes,n);
    CHECK(e && strstr(e,"SHA") && !p.data,"flipped cluster bit rejected");
    bytes[at] ^= 1;
    e = mk_lod_pack_open(&p,bytes,n-1);
    CHECK(e && !p.data,"truncated pack rejected");
    bytes[n-1] ^= 1;
    e = mk_lod_pack_open(&p,bytes,n);
    CHECK(e && strstr(e,"SHA") && !p.data,"wrong checksum rejected");
    bytes[n-1] ^= 1;
    size_t field = offset+(a->nl-1)*sizeof(mk_lod_disk_level)+offsetof(mk_lod_disk_level,bound);
    double half = a->levels[a->nl-1].bound*0.5;
    memcpy(bytes+field,&half,sizeof half);
    mk_lod_digest_(bytes,n-32,bytes+n-32);
    e = mk_lod_pack_open(&p,bytes,n);
    CHECK(half > 0 && e && strstr(e,"bound") && !p.data,"halved bound rejected with valid replacement SHA-256");
done:
    mk_lod_writer_free(&writer);
    free(bytes); free(rebuilt);
    if (f) fclose(f);
    if (g) fclose(g);
}

static void geometry_checks(const mk_lod_mesh *m)
{
    int valid = 1;
    for (unsigned j = 0; j < m->nl; ++j) {
        const mk_lod_level *l = m->levels+j;
        for (unsigned i = 0; i < l->nc; ++i) {
            const mk_lod_cluster *c = l->clusters+i;
            if (!c->nt || c->nt > 128) valid = 0;
            for (unsigned t = 0; t < c->nt; ++t) {
                double p[3][3];
                for (unsigned k = 0; k < 3; ++k) {
                    unsigned ix = l->indices[3*(c->first_triangle+t)+k];
                    if (ix >= c->nv) { valid = 0; break; }
                    const mk_lod_vertex *v = l->vertices+c->first_vertex+ix;
                    mk_lod_position(m,v,p[k]);
                    double normal[3];
                    mk_lod_normal(v,normal);
                    if (fabs(hypot(hypot(normal[0],normal[1]),normal[2])-1) > 1e-12 ||
                        hypot(hypot(p[k][0]-c->center[0],p[k][1]-c->center[1]),p[k][2]-c->center[2]) >
                        c->radius) valid = 0;
                }
                if (!valid) break;
                long double e[3], f[3], n[3];
                for (int k = 0; k < 3; ++k) { e[k] = (long double)p[1][k]-p[0][k]; f[k] = (long double)p[2][k]-p[0][k]; }
                for (int k = 0; k < 3; ++k) n[k] = e[(k+1)%3]*f[(k+2)%3]-e[(k+2)%3]*f[(k+1)%3];
                long double len = sqrtl(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
                if (len && (n[0]*c->axis[0]+n[1]*c->axis[1]+n[2]*c->axis[2])/len < c->min_dot) valid = 0;
            }
        }
    }
    CHECK(valid,"cluster sizes, local indices, spheres and cones cover all decoded triangles");
}

static void direction_check(void)
{
    double planes[] = {0,0,0, 1,0,0, 0,1,0, 0,0,0.25, 1,0,0.25, 0,1,0.25};
    int faces[] = {0,1,2,3,4,5};
    mk_bvh a = {0}, b = {0};
    double f = -1, r = -1, fb = -1, rb = -1;
    int err = mk_bvh_build(&a,planes,faces,2) || mk_bvh_build(&b,planes,faces,1) ||
        mk_lod_direction_(&a,&b,1,-1,&f,&fb) || mk_lod_direction_(&b,&a,1,-1,&r,&rb);
    CHECK(!err && fabs(f-0.25) < 1e-14 && r < 1e-14 && fb >= 0.25 && rb < 1e-12,
          "asymmetric analytic distance, two parallel faces to one and back");
    mk_bvh_free(&a); mk_bvh_free(&b);
}

int main(void)
{
    enum { N = 14, NV = N*N, NT = 2*(N-1)*(N-1) };
    double V[3*NV];
    int T[3*NT], off = 0;
    for (int y = 0; y < N; ++y) for (int x = 0; x < N; ++x) {
        int i = y*N+x;
        V[3*i] = x; V[3*i+1] = y;
        V[3*i+2] = sin(0.37*x)*cos(0.41*y);
        if (x+1 < N && y+1 < N) {
            int pair[] = {i,i+1,i+N, i+1,i+N+1,i+N};
            memcpy(T+off,pair,sizeof pair); off += 6;
        }
    }
    mk_lod_mesh a = {0}, b = {0};
    double triangle[] = {0,0,4, 2,0,4, 1,2,4};
    int corners[] = {0,1,2};
    CHECK(!mk_lod_build(V,NV,T,NT,8,&a) && a.nl > 1 && a.levels[0].nt == NT,"curved grid simplifies");
    CHECK(!mk_lod_build(triangle,3,corners,1,4,&b) && b.nl == 1,"single triangle and zero-width quantization axis");
    if (a.nl && b.nl) {
        CHECK(!mk_lod_verify(V,NV,T,NT,&a) && !mk_lod_verify(triangle,3,corners,1,&b),
              "independent surface samples pass in both directions on every level");
        pack_checks(&a,&b);
        geometry_checks(&a);
        mk_lod_level *l = a.levels+a.nl-1;
        double saved[3] = {l->bound,l->forward_bound,l->reverse_bound};
        double oldf = l->forward, oldr = l->reverse;
        l->bound = l->forward_bound = l->reverse_bound = l->forward = l->reverse = 0;
        CHECK(mk_lod_verify(V,NV,T,NT,&a) != 0,"original-geometry check detects mutually consistent false zero error fields");
        l->bound = saved[0]; l->forward_bound = saved[1]; l->reverse_bound = saved[2];
        l->forward = oldf; l->reverse = oldr;
    }
    mk_lod_mesh_free(&a); mk_lod_mesh_free(&b);
    direction_check();
    return wrong;
}
