/* Synthetic indexed meshes exercise both wire revisions and all three direct level-zero encodings. */
#include "../include/mk_lod.h"
#include "t.h"

typedef struct { unsigned char *data; size_t size; } bytes;

static const double lo[3] = {0,0,0}, unit[3] = {1,1,1};
static const float square[] = {-0.0f,0,0, 1,0,0, 0,1,0, 0x1p-149f,0.25f,0.5f};
static const uint32_t faces[] = {2,0,1, 0,2,1};
static const int faces_i[] = {2,0,1, 0,2,1};
static const double wide[] = {-0.0,0,0, 1,0,0, 0,1,0, 1-0x1p-40,0x1p-1074,0};
static const double narrow_hi[] = {1,0.01,0};
static const double narrow[] = {0,0,0, 1,0.01,0, 1,0,0, 0.625,0.00375,0};
static const double cube_hi[] = {65535,65535,65535};
static const double cube[] = {0,0,0, 65535,0,0, 0,65535,65535, 1.75,2.25,3.25};
static const double budget = 1e-6;

static bytes collect(FILE *f)
{
    long count = ftell(f);
    if (count <= 0 || fseek(f,0,SEEK_SET)) return (bytes){0};
    unsigned char *p = malloc((size_t)count);
    if (!p || fread(p,1,(size_t)count,f) != (size_t)count) { free(p); return (bytes){0}; }
    return (bytes){p,(size_t)count};
}

static bytes single(unsigned mode, const void *positions, uint32_t nv,
                    const uint32_t *indices, uint32_t nt, const double hi[3], double tolerance)
{
    bytes b = {0};
    mk_lod_writer w = {0};
    FILE *f = tmpfile();
    if (f && !mk_lod_writer_begin(&w,f) && !mk_lod_writer_part(&w,5,lo,hi)) {
        const char *e;
        if (mode == MK_LOD_EXACT32) e = mk_lod_writer_exact32(&w,positions,nv,indices,nt);
        else if (mode == MK_LOD_EXACT64) e = mk_lod_writer_exact64(&w,positions,nv,indices,nt);
        else e = mk_lod_writer_quantized(&w,positions,nv,indices,nt,tolerance);
        if (!e && !mk_lod_writer_finish(&w)) b = collect(f);
    }
    mk_lod_writer_free(&w);
    if (f) fclose(f);
    return b;
}

static int mapped(bytes b, mk_lod_pack *p, mk_lod_level_view *v)
{
    *p = (mk_lod_pack){0};
    if (!b.data || mk_lod_pack_try_open(p,b.data,b.size) || p->npart != 1) return 0;
    *v = mk_lod_packed_level(p,0,0);
    return v->level != NULL;
}

/* A legacy clustered part first, then an exact full mesh followed by one clustered face.
   The two coincident original faces have opposite winding. Their common surface also
   supplies a one-face coarser level whose distance can be checked against the input. */
static bytes mixed(void)
{
    bytes b = {0};
    double input[12];
    for (int i=0; i<12; ++i) input[i] = (double)square[i];
    mk_lod_mesh coarse = {0};
    mk_lod_writer w = {0};
    FILE *f = tmpfile();
    if (f && !mk_lod_build(input,4,faces_i,1,1,&coarse) &&
        !mk_lod_writer_begin(&w,f) && !mk_lod_writer_part(&w,71,coarse.lo,coarse.hi) &&
        !mk_lod_writer_level(&w,coarse.levels) && !mk_lod_writer_part(&w,18,coarse.lo,coarse.hi) &&
        !mk_lod_writer_exact32(&w,square,4,faces,2) && !mk_lod_writer_level(&w,coarse.levels) &&
        !mk_lod_writer_part(&w,33,lo,narrow_hi) && !mk_lod_writer_quantized(&w,narrow,4,faces,2,budget) &&
        !mk_lod_writer_part(&w,42,lo,unit) && !mk_lod_writer_exact64(&w,wide,4,faces,2) &&
        !mk_lod_writer_finish(&w)) b = collect(f);
    mk_lod_writer_free(&w);
    mk_lod_mesh_free(&coarse);
    if (f) fclose(f);
    return b;
}

static int roundtrip(const mk_lod_pack *p, bytes source)
{
    FILE *f = tmpfile();
    mk_lod_writer w = {0};
    const char *e = mk_lod_writer_begin(&w,f);
    for (size_t i=0; !e && i<p->npart; ++i) {
        const mk_lod_disk_part *part = p->parts+i;
        e = mk_lod_writer_part(&w,part->id,part->lo,part->hi);
        for (size_t j=0; !e && j<part->nlevel; ++j)
            e = mk_lod_writer_view(&w,mk_lod_packed_level(p,i,j));
    }
    bytes copy = {0};
    if (!e && !mk_lod_writer_finish(&w)) copy = collect(f);
    int same = copy.data && copy.size == source.size && !memcmp(copy.data,source.data,source.size);
    free(copy.data);
    mk_lod_writer_free(&w);
    if (f) fclose(f);
    return same;
}

static void exact_checks(void)
{
    bytes b = single(MK_LOD_EXACT32,square,4,faces,2,unit,0);
    mk_lod_pack p = {0};
    mk_lod_level_view v = {0};
    int ok = mapped(b,&p,&v) && p.version == 2 && v.level->reserved == MK_LOD_EXACT32 &&
             v.level->nc == 0 && v.level->nv == 4 && v.level->nt == 2 && v.precision &&
             (const void *)v.positions == b.data+v.level->vertices_off &&
             (const void *)v.indices32 == b.data+v.level->indices_off &&
             !memcmp(v.positions,square,sizeof square) && !memcmp(v.indices32,faces,sizeof faces);
    for (uint32_t i=0; ok && i<4; ++i) {
        double x[3];
        float f[3];
        ok = !mk_lod_packed_position(v,i,x);
        if (ok) {
            for (int k=0; k<3; ++k) f[k] = (float)x[k];
            ok = !memcmp(f,square+3*i,sizeof f);
        }
    }
    CHECK(ok,"binary32 mapped triples and faces preserve every bit, signed zero and unused vertices");
    free(b.data);

    b = single(MK_LOD_EXACT64,wide,4,faces,2,unit,0);
    ok = mapped(b,&p,&v) && v.level->reserved == MK_LOD_EXACT64 && v.positions && v.indices32 &&
         !memcmp(v.positions,wide,sizeof wide) && !memcmp(v.indices32,faces,sizeof faces);
    for (uint32_t i=0; ok && i<4; ++i) {
        double x[3];
        ok = !mk_lod_packed_position(v,i,x) && !memcmp(x,wide+3*i,sizeof x);
    }
    CHECK(ok,"binary64 mapped values survive the accessor down to the last bit");
    free(b.data);

    const uint32_t nv = 65538, tri[] = {65537,2,65536};
    float *large = calloc(3*(size_t)nv,sizeof *large);
    b = (bytes){0};
    if (large) {
        large[3*65537] = 1;
        large[3*65536+1] = 1;
        b = single(MK_LOD_EXACT32,large,nv,tri,1,unit,0);
    }
    uint32_t out[] = {99,100,101}, saved[] = {99,100,101};
    double sentinel[3] = {91,92,93}, orig[3] = {91,92,93};
    ok = mapped(b,&p,&v) && v.level->nv == nv && !memcmp(v.indices32,tri,sizeof tri) &&
         mk_lod_packed_triangle(v,1,out) != 0 && !memcmp(out,saved,sizeof saved) &&
         mk_lod_packed_position(v,nv,sentinel) != 0 && !memcmp(sentinel,orig,sizeof orig) &&
         !mk_lod_packed_triangle(v,0,out) && !memcmp(out,tri,sizeof tri);
    CHECK(ok,"global uint32 indices above 65535 retain winding and invalid lookups preserve the destination");
    free(b.data); free(large);
}

static void precision_checks(void)
{
    const double origin[] = {0,0,0}, offset[] = {3,4,0};
    const double distance = mk_lod_precision_error_(origin,offset);
    CHECK(distance >= 5 && distance <= 5+8*DBL_EPSILON,
          "the 3-4-5 displacement measures five in model units");
    bytes b = single(MK_LOD_QUANTIZED,narrow,4,faces,2,narrow_hi,budget);
    mk_lod_pack p = {0};
    mk_lod_level_view v = {0};
    int ok = mapped(b,&p,&v) && v.level->reserved == MK_LOD_QUANTIZED && v.precision &&
             v.precision->bits[0] == 19 && v.precision->bits[1] == 16 && v.precision->bits[2] == 16 &&
             v.precision->tolerance == budget;
    CHECK(ok,"separate axis widths on an elongated box give 19, 16 and 16 bits");
    free(b.data);

    /* Endpoints alone have zero observed error, isolating the box-wide width refusal. */
    b = single(MK_LOD_QUANTIZED,narrow,3,faces,2,narrow_hi,1e-15);
    CHECK(!b.data,"a box whose grid would exceed 32 bits refuses its error budget");
    free(b.data);

    const double line_hi[] = {1,0,0}, line[] = {0,0,0, 1,0,0, 0.5,0,0};
    const uint32_t tri[] = {0,1,2};
    const unsigned char expected[] = {255,255,255,255,0,0,0,0};
    b = single(MK_LOD_QUANTIZED,line,3,tri,1,line_hi,0x1p-32);
    double x[3];
    ok = mapped(b,&p,&v) && v.precision && v.precision->bits[0] == 32 &&
         v.precision->bits[1] == 16 && v.precision->bits[2] == 16 &&
         !memcmp((const unsigned char *)v.positions+8,expected,sizeof expected) &&
         !mk_lod_packed_position(v,1,x) && !memcmp(x,line_hi,sizeof x);
    CHECK(ok,"a 32-bit endpoint occupies four ff bytes and decodes to the upper endpoint");
    free(b.data);

    b = single(MK_LOD_QUANTIZED,cube,4,faces,2,cube_hi,1);
    ok = mapped(b,&p,&v) && !mk_lod_packed_position(v,3,x) && x[0] == 2 && x[1] == 2 && x[2] == 3;
    CHECK(ok,"nearest grid point on unit steps sends (1.75,2.25,3.25) to (2,2,3)");
    long double maximum = 0;
    ok = mapped(b,&p,&v) && v.precision && v.level->nv == 4 && v.precision->tolerance == 1;
    for (uint32_t i=0; ok && i<4; ++i) {
        ok = !mk_lod_packed_position(v,i,x);
        if (ok) {
            long double d[3];
            for (int k=0; k<3; ++k) d[k] = (long double)x[k] - cube[3*i+k];
            const long double length = sqrtl(d[0]*d[0]+d[1]*d[1]+d[2]*d[2]);
            maximum = fmaxl(maximum,length);
            ok = length <= (long double)v.precision->tolerance;
        }
    }
    CHECK(ok && maximum > 0.4L && fabsl((long double)v.precision->measured-maximum) < 8*DBL_EPSILON &&
          v.level->bound == v.precision->measured && !mk_lod_verify_packed(cube,4,faces_i,2,&p,0),
          "stored Euclidean maximum agrees with every decoded vertex including the unused last vertex");
    free(b.data);
}

/* At 2^54, adjacent binary64 values are four units apart. A 16-bit encoding
   of x=origin+4 chooses code 1: origin+400000/65535 rounds to origin+8.
   Seventeen bits suffice to reproduce that vertex exactly. */
static void translated_box(void)
{
    const double origin = 0x1p54;
    const double lower[] = {origin,0,0}, upper[] = {origin+400000,0,0};
    const double xyz[] = {origin,0,0, origin+4,0,0, origin+400000,0,0};
    const uint32_t tri[] = {0,1,2};
    mk_lod_writer w = {0};
    FILE *f = tmpfile();
    bytes b = {0};
    if (f && !mk_lod_writer_begin(&w,f) && !mk_lod_writer_part(&w,9,lower,upper) &&
        !mk_lod_writer_quantized(&w,xyz,3,tri,1,3.1) && !mk_lod_writer_finish(&w)) b = collect(f);
    mk_lod_writer_free(&w);
    if (f) fclose(f);
    mk_lod_pack p = {0};
    mk_lod_level_view v = {0};
    double q[3];
    int ok = origin+400000/65535.0 == origin+8 && mapped(b,&p,&v) && v.precision &&
             v.precision->bits[0] > 16 && v.precision->tolerance == 3.1 && v.precision->measured == 0;
    for (uint32_t i=0; ok && i<3; ++i)
        ok = !mk_lod_packed_position(v,i,q) && !memcmp(q,xyz+3*i,sizeof q);
    CHECK(ok,"a translated box gains enough bits to correct its measured decoding error");
    free(b.data);
}

static void mixed_checks(void)
{
    bytes b = mixed();
    mk_lod_pack p = {0};
    int ok = b.data && !memcmp(b.data+b.size-sizeof(mk_lod_footer),"MKLODP02",8) &&
             !mk_lod_pack_try_open(&p,b.data,b.size) && p.version == 2 && p.npart == 4 &&
             p.parts[0].id == 71 && p.parts[1].id == 18 && p.parts[1].nlevel == 2;
    if (ok) {
        const mk_lod_level_view v = mk_lod_packed_level(&p,1,1);
        double input[12], x[3];
        uint32_t t[3];
        for (int i=0; i<12; ++i) input[i] = (double)square[i];
        ok = v.level && v.level->reserved == MK_LOD_CLUSTERED && !mk_lod_packed_triangle(v,0,t) &&
             t[0] < v.level->nv && !mk_lod_packed_position(v,t[0],x) &&
             !mk_lod_verify_packed(input,4,faces_i,1,&p,0) && !mk_lod_verify_packed(input,4,faces_i,2,&p,1) &&
             !mk_lod_verify_packed(narrow,4,faces_i,2,&p,2) && !mk_lod_verify_packed(wide,4,faces_i,2,&p,3) &&
             roundtrip(&p,b);
    }
    CHECK(ok,"mixed-part revision 2 preserves coarser levels, checks both representations and re-emits identical bytes");
    /* A 1.32.0 caller reads vertices, indices and clusters from every level mk_lod_pack_open exposes. */
    mk_lod_pack old = {.npart = 7};
    const char *e = b.data ? mk_lod_pack_open(&old,b.data,b.size) : "no pack";
    CHECK(e && strstr(e,"revision 2") && !old.data && !old.parts && !old.npart,
          "mk_lod_pack_open refuses a revision 2 pack and clears its output");
    free(b.data);
}

static void refusal_checks(void)
{
    for (int next=0; next<2; ++next) {
        FILE *f = tmpfile();
        mk_lod_writer w = {0};
        int ok = f && !mk_lod_writer_begin(&w,f) && !mk_lod_writer_part(&w,1,lo,unit);
        if (ok && next) ok = !mk_lod_writer_exact32(&w,square,4,faces,2);
        if (ok) {
            mk_lod_writer saved;
            memcpy(&saved,&w,sizeof w);
            long pos = ftell(f);
            const uint32_t bad[] = {4,0,1};
            const char *e = mk_lod_writer_exact32(&w,square,4,next ? faces : bad,1);
            ok = e && !memcmp(&w,&saved,sizeof w) && ftell(f) == pos;
            if (ok && !next) ok = !mk_lod_writer_exact32(&w,square,4,faces,2);
            if (ok) ok = !mk_lod_writer_finish(&w);
        }
        CHECK(ok,"%s",next ? "a second direct level is refused without changing the open part" :
                             "an invalid global index leaves the writer reusable at the same stream position");
        mk_lod_writer_free(&w);
        if (f) fclose(f);
    }
}

enum damage { bad_digest, bad_index, bad_mode, bad_tail, bad_budget, bad_number, bad_revision, bad_measure };

static int corrupt(enum damage how)
{
    int use_cube = how == bad_budget || how == bad_measure;
    bytes b;
    if (use_cube) b = single(MK_LOD_QUANTIZED,cube,4,faces,2,cube_hi,1);
    else if (how == bad_tail) b = single(MK_LOD_QUANTIZED,narrow,4,faces,2,narrow_hi,budget);
    else b = single(MK_LOD_EXACT32,square,4,faces,2,unit,0);
    mk_lod_pack p = {0};
    mk_lod_level_view v = {0};
    int ok = 0;
    if (!mapped(b,&p,&v)) goto done;
    mk_lod_disk_level *level = (void *)(b.data+p.parts[0].levels_off);
    mk_lod_precision *precision = (void *)(b.data+level->clusters_off);
    switch (how) {
    case bad_digest: b.data[level->vertices_off+sizeof(float)] ^= 1; break;
    case bad_index: memcpy(b.data+level->indices_off,&level->nv,sizeof level->nv); break;
    case bad_mode: level->reserved = 7; break;
    case bad_tail: {
        unsigned bits = 0;
        for (int k=0; k<3; ++k) bits += precision->bits[k];
        if (!(bits%8)) goto done;
        b.data[level->vertices_off+bits/8] |= 0x80;
        break;
    }
    case bad_budget: case bad_measure:
        precision->measured = how == bad_measure ? 0 : 2*precision->tolerance;
        level->forward_bound = level->reverse_bound = level->bound = precision->measured;
        break;
    case bad_number: {
        const uint32_t nan_bits = UINT32_C(0x7fc00001);
        memcpy(b.data+level->vertices_off,&nan_bits,sizeof nan_bits);
        break;
    }
    case bad_revision: memcpy(b.data+b.size-sizeof(mk_lod_footer),"MKLODP01",8); break;
    }
    if (how != bad_digest) mk_lod_digest_(b.data,b.size-32,b.data+b.size-32);
    if (how == bad_measure) {
        ok = !mk_lod_pack_try_open(&p,b.data,b.size) && mk_lod_verify_packed(cube,4,faces_i,2,&p,0) != 0;
    } else {
        mk_lod_pack prior;
        memcpy(&prior,&p,sizeof p);
        const char *e = mk_lod_pack_try_open(&p,b.data,b.size);
        ok = e && !memcmp(&p,&prior,sizeof p) && (how != bad_digest || strstr(e,"SHA"));
    }
done:
    free(b.data);
    return ok;
}

int main(void)
{
    exact_checks();
    precision_checks();
    translated_box();
    mixed_checks();
    refusal_checks();
    CHECK(corrupt(bad_digest),"a one-bit payload change trips SHA-256 and leaves the previous view untouched");
    CHECK(corrupt(bad_index),"a rehashed index equal to the vertex count is rejected");
    CHECK(corrupt(bad_mode),"a rehashed unknown precision mode is rejected");
    CHECK(corrupt(bad_tail),"a rehashed nonzero unused high bit in a packed vertex is rejected");
    CHECK(corrupt(bad_budget),"a rehashed measured displacement above the writer's tolerance is rejected");
    CHECK(corrupt(bad_number),"a rehashed nonfinite exact coordinate is rejected");
    CHECK(corrupt(bad_revision),"a precision level carrying a rehashed revision 1 footer is rejected");
    CHECK(corrupt(bad_measure),"an internally consistent false zero measurement fails against the original coordinates");
    return wrong;
}
