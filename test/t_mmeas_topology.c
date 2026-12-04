/* Surface defects through the public mass call. The coordinates are MADE UP test inputs.
   Each refusal leaves a previous answer byte-for-byte intact. */
#include "../include/mk_mmeas.h"
#include "t.h"

static int refused(const double *v, int nv, const int *f, int nt, mk_mmeas_status expected)
{
    mk_mmeas_mesh mesh = {nv, nt, v, f};
    mk_mmeas_properties out;
    unsigned char saved[sizeof out];
    memset(&out, 0x5a, sizeof out);
    memcpy(saved, &out, sizeof out);
    return mk_mmeas_mass(&mesh, 1, &out) == expected && !memcmp(saved, &out, sizeof out);
}

int main(void)
{
    const int face[3] = {0,1,2};
    const double line[] = {0,0,0, 1,2,3, 2,4,6};
    const double thin[] = {0,0,0, 1,1+0x1p-40,0, 1-0x1p-40,1,0};
    CHECK(refused(line, 3, face, 1, MK_MMEAS_DEGENERATE) &&
          refused(thin, 3, face, 1, MK_MMEAS_OPEN),
          "collinear corners and a nonzero thin triangle have distinct refusals");

    const double v[] = {0,0,0, 1,0,0, 0,1,0, 0,0,1, -1,0,0, 0,-1,0, 0,0,-1};
    const int pinch[] = {0,2,1, 0,1,3, 0,3,2, 1,2,3, 0,4,5, 0,6,4, 0,5,6, 4,6,5};
    const int triple[] = {0,1,2, 1,0,3, 0,1,5};
    CHECK(refused(v, 7, pinch, 8, MK_MMEAS_NONMANIFOLD) &&
          refused(v, 7, triple, 3, MK_MMEAS_NONMANIFOLD),
          "two solids meeting at one vertex and three faces at one edge are non-manifold");

    const int consistent[] = {0,1,2, 1,0,3};
    const int flipped[] = {0,1,2, 0,1,3};
    CHECK(refused(v, 7, consistent, 2, MK_MMEAS_OPEN) &&
          refused(v, 7, flipped, 2, MK_MMEAS_ORIENTATION) &&
          strcmp(mk_mmeas_reason(MK_MMEAS_OPEN), mk_mmeas_reason(MK_MMEAS_ORIENTATION)) != 0,
          "a boundary and inconsistent winding beside a boundary have distinct reasons");
    return wrong;
}
