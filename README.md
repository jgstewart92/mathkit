# mathkit

mathkit is a header-only C23 kit of numerical and geometric methods: dense linear algebra (small systems, the symmetric
eigenproblem, the SVD), complex dense linear algebra (LU, Cholesky and least squares, the real Schur form and
eigenvectors of a nonsymmetric matrix, Hermitian eigenpairs, complex singular values), banded Cholesky, reproducible
double-precision matrix products from exact 8-bit integer products (Ozaki scheme II), sparse Krylov solvers,
incomplete LU and multigrid, FFTs, cosine and sine transforms and spectral analysis, digital filters (biquads and their
designs, A-weighting, FIR design, fractional delay, allpass), speech onset detection, Poisson's equation on grids,
quadrature (with symmetric rules on the hexahedron), sparse spatial modes, reaction–diffusion stability, mesh diffusion
and split time steps, ODE steppers and a variable-step, variable-order BDF integrator with error control for stiff
problems, optimizers (inside a box of bounds too) and finite-difference Jacobians, one-dimensional roots (with brackets
by doubling or by scanning a grid) and minima, distribution functions (log Gamma, the incomplete gamma, normal,
chi-square and Student's t), statistics (quantiles, the median absolute deviation, correlation, regression,
histograms, stratified permutation tests), interpolation, random numbers and variates (exponential, gamma, beta,
Dirichlet, Poisson, binomial), quasi-random points (Sobol's sequence, scrambled or not, and Halton's radical inverse),
rate laws in temperature, standard gravity and the WGS 84 normal gravity field, distance transforms of grids, smoothing
of sampled signals (Savitzky-Golay filters and their derivatives, a running median, a Gaussian), double-double
arithmetic and sums, the reduction tree and single-precision rules GPU forms are checked against, triangle-mesh
geometry (BVH queries, a fast winding number for inside tests on open, broken or overlapping meshes, signed distance
grids, surface nets and marching tetrahedra at exact or snapped crossings, a triangle order for the vertex cache, plane
cuts into closed pieces, with holes and islands in a section,
levels of detail as triangle clusters with a two-sided error bound, in a checked file format), shortest paths and
geodesic distances over meshes (Dijkstra, fast marching), shortest paths for a walker on an occupancy grid (A*, a
clearance margin, waypoints by line of sight), rigid and similarity registration of point sets (Horn's quaternion fit,
ICP), the convex hull of points in the plane on an exact orientation test, exact operations on integer polygons in
the plane (Booleans with rational crossings, offsets, constrained Delaunay triangulation with holes), and
electromagnetic fields and circuits: graded grids, FDTD on a Yee grid (absorbing layers, line ports, dispersive media,
surface impedance; the grid built from a scene of shapes and refined until the scattering matrix settles),
near-to-far-field transforms, the method of moments on conductors in free space and in a shielded layered box, the Mie
series of a conducting sphere, the near magnetic fields and inductances of thin wires (beside conducting meshes, a
plane or layered ground), multiport network matrices and Touchstone files, transmission-line formulas, the capacitance
and inductance of lines of any cross-section between two bounds, and rational fitting of frequency responses (vector
fitting) with passivity checks.

It needs only libc and libm. Built with `-fopenmp`, its hot loops run on OpenMP threads; without it they run serially
and give the same results. This is version 1.35.0 (`MK_VERSION` in `include/mk_version.h`).

## Using it

Put `include/` on the include path. The headers contain the implementations. There is nothing to build; link with
`-lm`. Each header includes the others it needs.

```sh
cc -std=c23 -ffp-contract=off -O2 -I mathkit/include prog.c -lm            # serial
cc -std=c23 -ffp-contract=off -O2 -fopenmp -I mathkit/include prog.c -lm   # OpenMP threads
```

```c
#include "mk_sparse.h"

mk_csr A;
if (mk_csr_from_triplets(&A, n, nnz, row, col, val)) return -1; /* repeated (row, col) entries are summed */
int iters;
double relres;
int r = mk_cg(&A, b, x, MK_PC_IC0, 1e-10, 1000, &iters, &relres); /* x: first guess in, answer out */
mk_csr_free(&A);                                                   /* r: 0 converged, 1 not within maxit, -1 failed */
```

```c
#include "mk_amg.h"

mk_amg G; /* an elastic body: 3 unknowns a node, its 6 rigid-body modes as B (n rows of 6) */
if (mk_amg_build(&G, &K, NULL, nnode, dp, 6, B, NULL)) return -1; /* K must outlive G */
int r = mk_cg_pc(&K, b, x, mk_amg_pc, &G, 1e-8, 500, &iters, &relres);
mk_gmres_report rep; /* or matrix-free: op(ctx, v, Kv) is the caller's product */
r = mk_gmres_op(n, op, ctx, mk_amg_pc, &G, b, x, NULL, NULL, &rep);
mk_amg_free(&G);
```

```c
#include "mk_ilu.h"
#include "mk_krylov.h"

static int csr_op(void *A, const double *x, double *y) { mk_csr_matvec(A, x, y); return 0; }

mk_ilu F; /* a nonsymmetric A (convection-diffusion, a reservoir): ILU(k) or ILUT; reverse Cuthill-McKee for a mesh */
mk_ilu_opts o = mk_ilu_defaults(); /* ILU(0) in A's order */
o.level = 1, o.order = MK_ILU_RCM;
if (mk_ilu_build(&F, &A, &o)) return -1; /* the factor copies what it needs: A may change or go */
int r = mk_bicgstab_pc(&A, b, x, mk_ilu_pc, &F, 1e-10, 1000, &iters, &relres);
mk_gmres_report rep;
r = mk_gmres_op(A.n, csr_op, &A, mk_ilu_pc, &F, b, x, NULL, NULL, &rep);
mk_ilu_free(&F);
```

```c
#include "mk_path.h"

/* walls: nx x ny cells of h metres, x fastest (cell (i, j) at j nx + i), nonzero where a wall or furniture stands */
mk_path_opts o;
mk_path_defaults(&o);
o.radius = 0.35 / h;                                            /* the walker's radius, in cells */
mk_path_map map;
if (mk_path_map_init(&map, walls, NULL, nx, ny, &o)) return -1; /* once per floor plan; threads may share it */
mk_path p;
int r = mk_path_find(&map, si, sj, gi, gj, &p); /* 0, MK_PATH_NONE, MK_PATH_START, MK_PATH_GOAL, or -1 */
for (int k = 0; r == 0 && k < p.nw; k++) {     /* waypoints, the start first: cell (i, j) covers x0 + [i, i + 1) h */
    double x = x0 + (p.w[2 * k] + 0.5) * h, y = y0 + (p.w[2 * k + 1] + 0.5) * h;
    double room = mk_path_clearance(&map, (int)p.w[2 * k], (int)p.w[2 * k + 1]) * h; /* to the nearest wall cell */
}
mk_path_free(&p);
mk_path_map_free(&map);
```

```c
#include "mk_grav.h"

/* MK_G0 is standard gravity, 9.80665 m/s^2 exactly, for units defined by it (kgf, lbf); a place's gravity: */
double g = mk_grav_normal(45.0, 100.0); /* geodetic latitude in degrees, height above the WGS 84 ellipsoid in m */
                                        /* m/s^2 along the downward normal: 9.805889 (9.806198 at 0 m), or NaN */
double dg = mk_grav_gradient(45.0);     /* its change per metre upward at the surface: -3.0856e-6 s^-2 */
double gs = mk_grav_surface_fast(lat);  /* at height 0, a quadratic in sin^2 lat: within 6.02e-8 m/s^2 of the field */
double err;
double gc = mk_grav_site(45.0, 100.0, 0.0, 200.0, &err); /* one constant for heights 0 to 200 m, and err its */
                                                           /* largest error at 257 heights: 3.09e-4 m/s^2 here */
```

- `-std=c23`: the headers are C23; they also compile as C11 and C17 (the tests check C11).
- `-ffp-contract=off` is required. It stops the compiler from fusing `a * b + c` into one FMA, which changes rounding
  with the target and the optimization level. The kit's results are meant to be reproducible (the same at any thread
  count, with or without OpenMP), and the tests compare many of them bit for bit. Where the kit wants an FMA it calls
  `fma()`. Give the flag explicitly: compilers differ in their default. Results can still differ between C libraries
  where they go through libm functions such as `sin`, `cos` and `exp`.
- `mk_dsp.h` keeps a fixed order of operations, and a design checks its coefficients after their arithmetic (the
  equal-pole designs first choose their order), so a program that computed the same expressions itself keeps its bits
  when it moves onto the calls. With `-ffp-contract=off` and
  without `-ffast-math` that holds in any program. Under `-ffast-math` or FMA contraction a compiler may rewrite an
  inlined expression differently in different places, so there it holds only as far as the caller's own build shows.
- Don't build with `-ffast-math`: it lets the compiler drop the NaN and infinity checks and reorder the compensated
  sums.
- LP64 only (64-bit `long` and pointers). The size checks rely on it: mk_linalg.h, mk_sparse.h, mk_geom.h, mk_sdf.h
  and mk_hhd.h, and the headers that include them, stop the build elsewhere with a `static_assert`.
- Each header compiles alone without warnings at `-Wall -Wextra -Wpedantic -Werror`, with and without `-fopenmp`, and
  under GCC's `-Wdouble-promotion` (clang's warns at every widening, in assignments and returns too, and still warns
  here).

## Testing

```sh
make check          # one row per check, then "wrong: N, skipped: M"; exits with N (at most 100)
make check OMP=1    # the same, with every test and planted fault also built with -fopenmp
make bench          # CG on a 64^3 Laplacian (OMP=1: threaded); BVH query rates against brute force
```

`make check` runs `test/check.sh`. It needs a POSIX shell, `timeout`, and a compiler that takes GCC's flags, including
`-fopenmp`: the thread tests are always built with it. Set `CC` to choose the compiler. Some tests use POSIX calls
(`fork`, `setitimer`, `mmap`). The tests draw their random cases from a generator of their own (`t_rand` in
`test/t.h`), never two draws inside one expression, whose order a compiler picks, so GCC and Clang build the same cases
and print the same rows (timings aside; compared with Clang by hand, not by `check.sh`). It checks that:

- each header compiles alone, as C23 and C11 and with `-fopenmp`, with `-Wdouble-promotion` as well;
- each test `test/t_*.c` passes on the real headers: it exits 0 with at least one PASS row and no FAIL row, within
  `LIMIT` seconds (default 120). A SKIP row, one that cannot run on this machine, is printed and counted in
  `skipped`, never as a pass;
- every planted fault but two is caught. The headers hold 2406 test-only faults, each under `MK_MUTATE == N`.
  check.sh builds the fault's test with `-DMK_MUTATE=N`, and the test must print a FAIL row; a timeout, a crash or a
  bare nonzero exit is not a catch (the rules are in `test/judge.sh`). Never define `MK_MUTATE` outside the tests;
- The two flattening headers hold 30 of these faults, covering the map, its measurements and disk topology.
- The frame header contains 32 planted faults.
- `t_par`, built with `-fopenmp`, gives the same bytes at 1, 2 and 12 threads, and its result hashes (BITS lines) equal
  those of a build without OpenMP;
- the checks discriminate: `test/negctl.sh` shows each thread row that no planted fault reaches failing on a known-bad
  input (those of `t_poisson` and `t_dct`, against copies whose runs of lines follow the thread count, among them),
  and `test/drvctl.sh` shows each of judge.sh's verdicts on a known-bad program.

The mesh rows in check.sh use an external closed-mesh checker, `meshcheck`, which is not part of this repository.
check.sh runs `$MESHCHECK` when it is set (`make check MESHCHECK=path`), else `meshcheck` on `PATH`. With neither, each
of the 70 mesh rows prints SKIP, so an otherwise clean run ends with `wrong: 0, skipped: 70` (or more); a `MESHCHECK`
that is not an executable is WRONG. check.sh runs `$MESHCHECK -t FILE.obj` on the OBJ files that t_snet, t_sepvol,
t_dec, t_graft, t_refit, t_cut and t_mrepair write, and reads the second line as tab-separated fields: the Euler characteristic
in field 8, the genus in field 9, the signed volume in field 19 (positive for an outward mesh), and `clean` or `FAULT`
in the last field.

Two more rows skip when what they need is missing: t_rng's bit-for-bit comparison with an independent xoshiro256**
header (`make check RIBBON_RNG_H=path/ribbon_rng.h`, a header that defines `RbRng`, `rb_seed` and `rb_next`), and
t_interp's search of a 2^30-node table, whose 8 GiB `MAP_NORESERVE` mapping is refused under strict overcommit or an
address-space limit.

## Threads and determinism

With `-fopenmp` these run on threads: `mk_csr_matvec`, `mk_cg` and `mk_bicgstab` (all but IC(0)'s triangular solves),
`mk_sdf_mesh`, `mk_sdf_mesh_box` and `mk_sdf_vox_box` (its near nodes' distances serially), the batch queries
`mk_bvh_nearest_many`, `mk_bvh_inside_many` and `mk_winding_number_many`, `mk_hhd_split`, `mk_dct_grid`,
`mk_poisson_periodic` and `mk_poisson_dirichlet` (each transform's lines in 16 runs fixed by their count, and the
symbol's planes), `mk_edt3_f32`, `mk_edt3_label_f32` and `mk_edt3_signed_f32` (their lines), the `mk_red` calls (their
groups), `mk_refit` (its tiles, and with a target edge its distance check, through `mk_bvh_nearest_many`) and
`mk_refit_check`, `mk_gmres` and `mk_gmres_op` (the dots, the fused Gram-Schmidt
passes and the vector updates; the caller's callbacks run on the calling thread), the Chebyshev smoother
(`mk_cheb_init`'s power iterations, `mk_cheb_smooth`), `mk_amg_build` (strength, the tentative prolongator by blocks of
aggregates, every sparse product and smoothing by blocks of rows; the aggregation passes, the transpose and the dense
coarse factor are serial), `mk_amg_pc`, `mk_icp` (its closest-point queries, through `mk_bvh_nearest_many`; the fits
are serial), the batch queries `mk_wind_many`, `mk_wind_inside_many` and `mk_bvh_first_hit_many`, and
`mk_path_map_init` (its distance transform, through `mk_edt3_f32`; the searches are serial). `mk_ilu_build` and
`mk_ilu_pc` are serial (as IC(0)'s triangular solves are). `mk_ozaki_gemm_ref` threads its output tiles,
`mk_ozaki_decode` its rows, and `mk_ozaki_dgemm` its sums of residues and its output rounding. Without `-fopenmp` the
pragmas compile out.

Results do not depend on the thread count. Work is cut into blocks whose length depends only on the item count (4096
items, or longer so there are at most 256 blocks; `mk_par.h`). Each block runs serially, and a sum adds the blocks'
partials in block order, never through OpenMP's `reduction`. So a sum over more than 4096 items is a sum of block
partials, not one running sum, at any thread count and without OpenMP. The lines of the transforms (cosine, sine and
distance) are independent, so no sum crosses lines, and a line is computed whole by one thread. The `mk_red` calls
compute each of their groups serially and merge the groups in one fixed tree. None of these uses the block scheme.
Called inside the caller's own parallel region, the kit's loops run on the calling thread (OpenMP's default of one
active level).

On a machine busy with other work, set `OMP_WAIT_POLICY=passive` and `OMP_NUM_THREADS` to the free cores. With
libgomp's default spin-waiting, threads waiting at a barrier compete with the other work: on a loaded x86-64 desktop,
CG on a 64^3 grid ran about 30 times slower on 12 threads than on one. Threads pay most in `mk_sdf_mesh` and the batch
queries; CG and BiCGSTAB are memory-bound and gain little.

Each call opens its own parallel regions, and `mk_sdf_mesh`'s sweeps wait at a barrier after every diagonal of tiles,
so many small grids pay far more in waiting than in work: 164 small `mk_sdf_mesh_box` calls, each threaded, took 105 s
on a 12-thread desktop at a load of 17 to 24, and 1.6 s run one call a thread, each serial inside. For many small
grids, make the calls from inside your own parallel region, one a thread (OpenMP's default of one active level then
runs a call's regions on the calling thread alone), or build the calling file without `-fopenmp`.

## Stability

Every part is frozen: from version 1.7.0 on, each call's arguments stay the same, and so do its results, except where a
fault is corrected (each such change is in Changes). A better method comes later as a new function beside the old one
(`mk_decimate2`, say), never as a changed result under the same name. Names ending in an underscore (`mk_dop_`,
`MK_PAR_FOR_`, `mk_bvh_count_wind_`) are internal, even where a test calls them. A struct the kit fills can gain
fields: 1.20.1 adds `tc` to `mk_bdf_state` (after `t`; 1.20.2 `rs` and `cs` after `ds`) and `scale` at the end of
`mk_ilu` and of `mk_wind`, and `MK_REFIT_FAR` (4) as a value of `mk_refit_report`'s `edge_fail`; 1.20.4 adds `wn2` at
the end of `mk_wwelford` and `used` at the end of `mk_refit_obj`; 1.24.0 adds `snap` at the end of `mk_refit_opts`, and
1.32.0 `legacy_shell` after it. So the files of a program that share these structs are rebuilt together.

What the mesh parts, the any-length FFTs, the motion split, the random variates, the double-double arithmetic and the
smoothing filters guarantee:

- `mk_fftm`: any length from 1 to 2^29 with no padding; against the exact transform, max error at most
  2 eps (log2 n + 4) max |X| in either direction; on one thread of an x86-64 desktop, no slower than the radix-2 plan at
  powers of 2, within 1.5 times it at lengths 2^a 3^b 5^c 7^d and within 4 times at any length to 2^20.
- `mk_fftv`: the transform of `mk_fftm` (forward e^{-i}, neither direction normalized) at any length from 1 to 2^29
  with no padding, and its call: `mk_fftv_c(p, a, work, inverse)` with work[n], as `mk_fftm_c`; against the exact
  transform, max error at most 2 eps (log2 n + 4) max |X| and rms error at most eps (log2 n + 4) rms |X| in either
  direction. Built with `-ffp-contract=off` (GCC's default in its ISO `-std` modes), a length gives the same bits in
  every form (plain C, and one, two or four values a vector), so on every x86-64 target, NaN payloads excepted; the plan
  does not depend on the form, so a plan may pass between translation units built for different targets. Its bits are
  not `mk_fftm`'s (they agree within 1e-15 of max |X|).
- `mk_dct_pair`: against the definition, max error at most eps (log2 n + 6) max |X| at any supported length, where for types I
  to III a pair's max |X| is the larger line's (pass b NULL for a line's own); `mk_dct_grid` meets each line's own,
  scaling the smaller line of a pair by a power of 2 first. A round trip within 2 eps (log2 n + 6) max |x|.
- `mk_hhd_split`: its sine transform is `mk_dct`'s DST-I; the three parts add up to the field within 4 ulps of the
  largest term at each pixel, any two of them have |cos| at most 1e-10, and the bytes are the same at any thread count, at sizes from 2 x 2 to 3840 x 2160; on
  one thread of an x86-64 desktop 1920 x 1080 takes under 0.2 s, and any height under 3 times its time a pixel.
- `mk_decimate`: from a closed input with no crossing pair, the result is closed with the same components and genus
  and no crossing pair; with `dist` over 0 and no relaxed clean-up collapse, every removed vertex lies within `dist` of
  the result and every sample point of the result within `dist` of the input (`dist` 0 turns the check off); under the
  ordinary collapse rules the total length of edges folded over 90 degrees never grows, and an input with no triangle
  under `minalt` high gives none; the sphere test checks that the volume moves by at most `dist` times the area. The
  clean-up is on by default, and its second try at a needle can waive the distance, fold and height checks; the report
  counts those collapses in `relaxed`. `mk_decimate_map` names each result face's input face.
- `mk_sepvol`: vertices only move (the same vertices in the same order, the same faces) and the moved mesh gains no
  crossing pair with itself; inside vertices plus crossing pairs never end above the input's, and bit 128
  (`MK_SEPVOL_PAIRS_ROSE`) says when the crossing pairs alone did; in held mode no fold over 90 degrees is made; the
  volume before and after is reported. `mk_sepvol_multi` takes several held meshes in one call, each kept separate;
  `mk_sepvol_restore` gives volume back without crossing, entering or sweeping over a held mesh.
- `mk_overlap_volume`: the shared volume on a lattice, within the lattice's error of the exact one; with `MK_OVL_ALL`,
  `vol_a` and `vol_b` are each mesh's whole volume, for two unit spheres at h 0.02 within 0.015 % of its signed volume
  (the accuracy depends on the shape and the spacing).
- `mk_graft_stitch`: 0 only for one kept closed piece wound as S is, with no pinched vertex, no new triangle of
  zero area and no more crossing pairs than S had; dropped pieces over 1 % of S's absolute volume in all set the
  split flag, and a kept piece wound against S, or inverted pieces over 1 % of the kept piece's absolute volume
  in all, the inversion flag; these, an open result, a zero-area triangle or new crossings each give a code over
  0 with the result, and -1 gives a reason.
- `mk_mtet`: closed and manifold inside the box, wound outward, no triangle with |2A| under 0.01 h^2; a part with no
  solid or gap thinner than 2 h keeps its components and Euler characteristic, and a ball's volume is low by about
  (h/R)^2 / 2.
- `mk_mtet_snap(F, n, lo, h, snap, out)`: from finite samples, with `snap` 0 the crossings are exact linear ones (an
  affine field stays planar to the rounding of its samples and arithmetic); with `snap` over 0 and under 0.5 a crossing
  near a grid node can move onto that shared node, each moved node within sqrt(3) snap h of at least one original
  crossing, and in exact arithmetic each triangle kept has twice its area at least snap^2 h^2 / sqrt(3). A branched
  vertex fan, an interior rim or a face that rounds flat gives `MK_MTET_SINGULAR` with empty output.
- `mk_refit`: a result with status `MK_REFIT_OK` is closed, has no crossing pair, a positive volume, and passes
  `mk_refit_check` against every obstacle given: no crossing pair with it, no vertex inside it (when it is closed) or of
  it inside the result, and a least gap, face to face, of at least `gap_ok`. With a target volume the part grows only while it stays
  under the target, so it ends over it only when the build without growth already is. Its bytes are the same at any
  thread count. With a target edge (`edge` not 0) the same holds for the result: it is the surface decimated toward the
  edge (`edge_status` `MK_REFIT_EDGE_MET`) only when that one passes every check above and every vertex of the build is
  measured within `edge_bound` of it (each vertex's nearest face through a tree, in double, with mk_geom's rounding
  slack of 2^-49 of the largest coordinate counted against the bound), else the build it came from
  (`MK_REFIT_EDGE_FINER`, `edge_fail` the decimated one's status, or `MK_REFIT_FAR` for a clear one past its bound).
  With `edge` 0 (`mk_refit_defaults`) the result is the same bytes as without the field, whatever the other target
  fields hold; a target that already allows the build's vertex count gives the build, `MK_REFIT_EDGE_COARSE`. With
  `snap` 0 in `mk_refit_opts` the surface keeps the held crossings; `MK_REFIT_SNAP_EXACT` gives exact crossings, and a
  fraction over 0 and under 0.5 snaps near grid nodes. Either accepts `gap_h` 0, a clearance that does not depend on
  the spacing: delivery and `mk_refit_check` then require at least max(`gap`, `gap_ok`) face to face and reach far
  enough to see it. Only `MK_REFIT_OK` certifies the mesh delivered. A closed piece thinner than `thin` (2 V / A) is
  thickened only where the solid the room leaves of it is under about two cells, by balls of 1.25 h placed there; an
  edge of something thicker stays an edge. When nothing in the source needs a ball and it is already what a refit
  delivers (closed, outward but for kept cavities, uncrossed, its pieces apart and over `vmin`, one of them under `thin` +
  2 h, clear by max(`gap`, `gap_ok`), no target edge or volume left to reach), the result is the source's own vertices and
  faces, with `tiles` and `nodes` 0. A delivered surface is checked the same way first, so a second call with the same
  options and room gives the same bytes for a result that meets those conditions at the same spacing (with `h` 0, give
  the report's `h`); one whose pieces are all thicker is built again at every call.
- `mk_cut_loops` and `mk_cut_clip`: on 0, every region with its caps (`mk_cut_piece`) is closed and wound as the input,
  each cap's vertices and triangles are those of both regions it closes (wound opposite), the regions' volumes sum to the
  split surface's, every new vertex is `V[a] + t (V[b] - V[a])` of its source edge bit for bit, and no input vertex moves
  farther than `snap`, nor any but those a loop passes through.
- `mk_cut_clip_holes` and `mk_cut_loops_holes`: the first caps every filled region of a plane section, nested islands
  included; the second takes the innermost filled region round each point, with its holes next to it (a point in a bore
  takes the material round it). Both keep the input's vertices where they are and cut at the true fractions of the
  edges; each cap triangle names its outer loop in `capk`, and the pieces on either side share its indices wound
  opposite, pass the crossing check, and sum to the input's signed volume to rounding.
- `mk_vcache_order`: the result is a permutation of the input's triangles, each with its three indices in their order;
  the scores are integers, so the same input gives the same bytes on every machine and compiler; on a shuffled
  160 x 160 grid and a shuffled 120 x 96 sphere, ACMR at most 0.75, 0.72 and 0.70 at caches 16, 32 and 64.
- `mk_wind_at`: with `err` not NULL, |w - the exact sum| <= `*err` for any mesh in exact arithmetic (rounding, about
  1e-16 a term, is not in the bound); `beta` INFINITY gives `mk_winding_number`'s bits (on the scaled mesh and point for
  a mesh under 2^-200 across, which `mk_wind_build` takes times a power of 2: Conventions). On the tests (closed,
  inward, overlapping, open and random-soup meshes of 600 to 750,000 faces) beta 2 is within 6e-3 of the exact sum and
  beta 4 within 3e-4. `mk_wind_inside` answers |w| > 1/2 as the exact sum does, except where that sum is within rounding
  of a half. `mk_wind_many`, `mk_wind_inside_many` and `mk_bvh_first_hit_many` give each point or ray the single call's
  answer bit for bit, at any thread count.
- `mk_winding_number` and `mk_wind`'s exact terms: a triangle of zero area (its corners on one line, two or three of
  them at one place included) adds 0, decided exactly by `mk_orient2` on the three coordinate planes wherever every
  coordinate is 0 or of magnitude 2^-480 to 2^500; every other triangle adds its formula's value bit for bit, so a mesh
  with no zero-area triangle gives the bits it gave before.
- `mk_rvar_*`: each draw takes its words from the stream in a stated order, through `mk_rng_u01`, `mk_rng_u53` and
  `mk_rng_gauss` only, so the same stream gives the same bytes; the header's top comment states the order and the words
  a draw takes (a valid `mk_rvar_exp`, the Poisson under mean 10 and the binomial under n min(p, 1 - p) 10: exactly
  one; the binomial at n 0, p 0 or p 1: none). A CPU or GPU kit gives the same draws by consuming the same words in the
  same order, where its stream words, arithmetic and math library's rounding match. `mk_rvar_exp(g, r)` is
  `-log(mk_rng_u01(g)) / r` bit for bit.
- `mk_dd_*`: each operation is the published algorithm step for step (Joldes, Muller and Popescu 2017; the square root
  Lefèvre et al. 2023), so its result is within the proved bound: relative error at most 3 u^2 / (1 - 4 u) for
  `mk_dd_add` and `mk_dd_sub`, 2 u^2 for `mk_dd_add_d` and `mk_dd_mul_d`, (4 u^2 + u^3 / 2) / (1 + u)^2 for
  `mk_dd_mul`, 15 u^2 + 56 u^3 for `mk_dd_div`, 3 u^2 for `mk_dd_div_d`, 25/8 u^2 for `mk_dd_sqrt` on inputs at least 2^-968 (u = 2^-53),
  without underflow or overflow; every result normalized; a zero, infinite or NaN result the plain operation's.
- `mk_sg_*`, `mk_median_filter`, `mk_gauss_*`: each output is the same sums in the same order at any stride and in
  place, so the same bytes on every machine (the Gaussian's weights through libm's `exp` aside); the Savitzky-Golay
  weights are the exact rational ones rounded to nearest where they are at least 2^-20 of the largest, the others
  within 2^-70 of it; the running median is the same bytes as sorting each window by value and position.

## Headers

| header | what | main calls |
|---|---|---|
| mk_version.h | the version | MK_VERSION, MK_VERSION_MAJOR, MK_VERSION_MINOR, MK_VERSION_PATCH |
| mk_pack.h | lossless compression in independently readable LZ4 and Zstandard frames | mk_pack_bound, mk_pack, mk_unpack_size, mk_unpack, mk_unpack_frame, mk_pack_locate, mk_pack_stream, mk_unpack_stream |
| mk_zlib.h | zlib, raw DEFLATE and gzip streams decoded and encoded; Adler-32 and CRC-32 | mk_zlib_inflate, mk_zlib_inflate_raw, mk_zlib_gunzip, mk_zlib_compress, mk_zlib_deflate, mk_zlib_gzip, mk_zlib_store, mk_zlib_bound, mk_zlib_adler32, mk_zlib_crc32 |
| mk_sha.h | SHA-256 and SHA-1, streaming, on the processor's SHA instructions when it has them | mk_sha256_init, mk_sha256_update, mk_sha256_final, mk_sha256, mk_sha1_init, mk_sha1_update, mk_sha1_final, mk_sha1, mk_sha_ni |
| mk_text.h | UTF-8 decoded and encoded with every ill-formed sequence refused; base64 | mk_utf8_get, mk_utf8_put, mk_base64_encode, mk_base64_decode, mk_base64_char, mk_base64_digit |
| mk_par.h | the block scheme behind the threads | mk_par_blk, mk_par_nblk, mk_par_range |
| mk_vec.h | 3-vectors, unit quaternions (w, x, y, z), rigid transforms | `mk_v3_*`, `mk_q_*`, `mk_xf_*`, mk_lerp |
| mk_minmax.h | fmax, fmin, fmaxf and fminf inline, the results of glibc 2.44 bit for bit, -0 below +0 | mk_fmax, mk_fmin, mk_fmaxf, mk_fminf; MK_MINMAX_LIBM |
| mk_rng.h | `xoshiro256**` streams, splitmix64, Neumaier sum | mk_rng_seed, mk_rng_seed2, mk_rng_u01, mk_rng_gauss, mk_sum_add |
| mk_stats.h | selection, median, the median absolute deviation, type-7 quantiles, Welford; a seeded two-group permutation test with labels shuffled within strata, on a caller's statistic, and the absolute deviations from each group's centre for a test of spread, Allan, overlapping Allan and modified Allan deviations and noise types | mk_select, mk_median, mk_mad, mk_quantile, `mk_welford_*`, mk_perm_test, mk_perm_absdev, mk_perm_mean_diff, mk_allan_dev, mk_allan_noise |
| mk_corr.h | covariance, Pearson and Spearman correlation, ranks, least-squares lines and regression with standard errors, Theil-Sen with Sen's interval, and its slope alone on the caller's work in double or float over every pair or a fixed subset, weighted Welford, histograms | mk_cov, mk_pearson, mk_spearman, mk_rank, mk_ols_line, mk_ols, mk_theil_sen, mk_theil_slope, mk_theil_slope_f32, mk_theil_work, `mk_wwelford_*`, mk_hist, mk_hist_edges, mk_hist_bin |
| mk_rvar.h | random variates on `mk_rng` streams: exponential, gamma, beta, Dirichlet, Poisson, binomial | mk_rvar_exp, mk_rvar_gamma, mk_rvar_gamma_log, mk_rvar_beta, mk_rvar_dirichlet, mk_rvar_poisson, mk_rvar_binomial |
| mk_sobol.h | quasi-random points: Sobol's sequence in up to 1111 dimensions (direction numbers of the kit's own search; more from a caller's rows), stepped in Gray-code order or taken by index, the same bits on every machine; a random linear scramble with a digital shift; Halton's radical inverse | mk_sobol_init, mk_sobol_scramble, mk_sobol_next, mk_sobol_seek, mk_sobol_point, mk_sobol_free, mk_radinv, MK_SOBOL_DIMS |
| mk_interp.h | 1-D PCHIP, natural cubic spline, linear | mk_pchip_eval, mk_spline_slopes, mk_hermite_eval |
| mk_linalg.h | small dense matrices; a tridiagonal solve, also factored once for several right-hand sides | mk_lu, mk_chol, mk_lstsq, mk_sym_jacobi, mk_tridiag, mk_tridiag_lu, mk_tridiag_lu_solve, mk_solve3 |
| mk_frame.h | three-dimensional beams and trusses, statics, second-order deflection, buckling and vibration | mk_frame_static, mk_frame_pdelta, mk_frame_buckling, mk_frame_frequency, mk_frame_station |
| mk_speig.h | smallest modes of a symmetric sparse pencil with positive definite mass, using blocked LOBPCG | mk_speig, mk_speig_start |
| mk_turing.h | linear reaction–diffusion growth against continuous wavenumber or a supplied set of spatial modes | mk_turing_rate, mk_turing_scan, mk_turing_spectrum |
| mk_symeig.h | the dense symmetric eigenproblem past about 30 unknowns: Householder tridiagonal reduction, implicit QL | mk_sym_eig |
| mk_svd.h | the thin singular value decomposition of a dense matrix of any shape (Golub-Kahan) | mk_svd |
| mk_band.h | banded symmetric positive definite systems by Cholesky, whole or partial (the trailing block left as its Schur complement) | mk_band_chol, mk_band_fwd, mk_band_back, mk_band_solve |
| mk_zlin.h | complex dense matrices, row-major: pivoted LU with solves of the matrix and of its adjoint for several right-hand sides, the determinant, the inverse and a 1-norm condition estimate; Hermitian Cholesky; least squares by column-pivoted QR, rank-deficient too | mk_zlu, mk_zlu_solve, mk_zlu_solveh, mk_zlu_det, mk_zlu_inv, mk_zcond1, mk_zchol, mk_zchol_solve, mk_zlstsq |
| mk_eig.h | the nonsymmetric real eigenproblem (balancing, Hessenberg reduction, Francis's double-shift QR): the real Schur form and right eigenvectors; Hermitian eigenpairs (tridiagonal reduction); complex singular values by one-sided Jacobi | mk_real_schur, mk_real_eig, mk_herm_eig, mk_zsvd_values |
| mk_ozaki.h | double-precision matrix products from exact 8-bit integer products and the Chinese remainder theorem (Ozaki scheme II): each row and column truncated to 53 bits below its largest entry, exact sums over slabs, one rounding at the end; the same bits at any thread count and slab split, and through any exact INT8 product the caller gives | mk_ozaki_make_plan, mk_ozaki_scales, mk_ozaki_encode, mk_ozaki_gemm_ref, mk_ozaki_decode, mk_ozaki_work_size, mk_ozaki_dgemm |
| mk_fft.h | radix-2 FFT in 1-D to 3-D, real input; any length from 1 to 2^29 | mk_fft_plan, mk_fft_c, mk_fft3_c, mk_rfft, mk_fftm_c |
| mk_fftv.h | complex FFT of any length from 1 to 2^29 on vector registers: mk_fftm's transform (radices 8, 4, 2, 3, 5, 7, primes to 61 by pairs, Bluestein), faster | mk_fftv_plan, mk_fftv_c, mk_fftv_free |
| mk_dct.h | discrete cosine and sine transforms, types I to IV, any length to 2^28 - 1 (from 2 for the cosine transform of type I), on strided lines or along a grid's axes | mk_dct_plan, mk_dct_pair, mk_dct_grid, mk_dct_work |
| mk_poisson.h | Poisson's equation on a periodic or a zero-boundary box in 1 to 3 dimensions, by transforms | mk_poisson_periodic, mk_poisson_dirichlet |
| mk_spec.h | windows, STFT, Welch spectra, coherence, H1 and H2 responses, analytic signal, envelope and frequency | mk_spec_init, mk_stft_frame, mk_welch, mk_csd, mk_coherence, mk_transfer, mk_transfer_h2, mk_analytic_fft, mk_analytic_envelope, mk_analytic_frequency |
| mk_dsp.h | digital filters: the biquad section (transposed direct form II) and the Audio EQ Cookbook's designs, sections of one or two real poles by the bilinear transform, IEC 61672's A-weighting, the one-pole coefficient and the two-pole rms, a Kaiser-windowed sinc lowpass FIR, a delay line read between samples (four-point Lagrange), the comb allpass; every rate an argument, rational resampling, FIR quadrature, zero-phase filtering and order tracking | mk_bq_run, mk_bq_set, mk_bq_lowpass, mk_bq_highpass, mk_bq_bandpass, mk_bq_peak, mk_bq_lowshelf, mk_bq_poles_lp, mk_bq_poles_hp, mk_aweight_init, mk_aweight_run, mk_onepole_a, mk_twopole_rms, mk_fir_lowpass, `mk_delay_*`, `mk_allpass_*`, mk_resample_plan, mk_resample_apply, mk_analytic_fir, mk_filtfilt, mk_order_speed, mk_order_tach |
| mk_smooth.h | smoothing of a strided line: Savitzky-Golay filters and derivatives, a running median, a Gaussian; four edge rules | mk_sg_coeffs, mk_sg_plan, mk_sg_apply, mk_median_filter, mk_gauss_plan, mk_gauss_apply, MK_SM_NEAREST, MK_SM_REFLECT, MK_SM_WRAP, MK_SM_INSIDE |
| mk_onset.h | speech onsets in a stream of frames: a Schmitt trigger on a speech score with minimum speech and silence durations, each onset at the first frame of its speech; a score from frame energy over a tracked noise floor | mk_onset_defaults, mk_onset_init, mk_onset_push, mk_onset_run, mk_onset_floor_defaults, mk_onset_floor_init, mk_onset_floor_score, mk_onset_dbfs |
| mk_quad.h | quadrature: 1-D, triangle, tetrahedron | mk_gauss_legendre, mk_quad_adapt, mk_tri_rule, mk_tet_rule |
| mk_hexq.h | quadrature on the hexahedron with fewer points than Gauss products: fully symmetric rules of odd degree 1 to 21, weights positive and points inside (1, 8, 14, 34, 58, 90, 148, 199, 282, 369, 495 points); a rule carried onto a trilinear hexahedron | mk_hex_rule, mk_hex_map, MK_HEXQ_MAXDEG, MK_HEXQ_MAXPTS |
| mk_jac.h | a vector function's Jacobian by forward or central differences | mk_jac_fwd, mk_jac_cen, mk_jac_defaults |
| mk_fem.h | triangle and tetrahedral stiffness and mass in CSR, including anisotropic diffusion on a surface | mk_fem_init, mk_fem_assemble, mk_fem_free |
| mk_sbdf.h | fixed-step semi-implicit BDF of order one or two, with a user-supplied shifted solve | mk_sbdf_work, mk_sbdf_init, mk_sbdf_step |
| mk_etdrk4.h | fourth-order exponential Runge–Kutta for periodic fields with a Fourier-diagonal linear part | mk_etdrk4_plan, mk_etdrk4_step, mk_etdrk4_free |
| mk_ode.h | RK4, Dormand-Prince, Verlet, ode23s, BDF | mk_rk4_step, mk_dopri, mk_verlet_step, mk_ode23s, mk_bdf_step |
| mk_bdf.h | stiff problems: variable-step, variable-order BDF (orders 1 to 5; the NDFs as an option) with error control per component, the Jacobian kept from step to step, runs in pieces that carry on, y between steps from the formula's polynomial | mk_bdf, mk_bdf_defaults, mk_bdf_init, mk_bdf_run, mk_bdf_dense, mk_bdf_reset, mk_bdf_free |
| mk_opt.h | Nelder-Mead, Levenberg-Marquardt, golden, L-BFGS, CMA-ES | mk_nm, mk_lm, mk_golden, mk_lbfgs, mk_cmaes |
| mk_bopt.h | Nelder-Mead, CMA-ES and L-BFGS-B inside a box of per-variable bounds | mk_nm_box, mk_cmaes_box, mk_lbfgsb |
| mk_root.h | one-dimensional zeros and minima without derivatives (Brent); a bracket found by doubling, or by scanning a fixed grid past non-finite values | mk_root_brent, mk_min_brent, mk_root_expand, mk_root_scan, mk_root_defaults |
| mk_dist.h | log Gamma; the regularized incomplete gamma; normal, chi-square and Student's t distributions and their quantiles | mk_lgamma, mk_gamma_p, mk_gamma_q, `mk_gamma_*_inv`, mk_norm_cdf, mk_norm_quantile, `mk_chi2_*`, mk_t_cdf, mk_t_quantile |
| mk_sparse.h | CSR matrices, CG, BiCGSTAB, each also with a caller's preconditioner | mk_csr_from_triplets, mk_csr_from_bsr3_lower, mk_cg, mk_bicgstab, mk_cg_pc, mk_bicgstab_pc |
| mk_krylov.h | restarted GMRES, matrix-free or on mk_csr; the Chebyshev smoother | mk_gmres_op, mk_gmres, mk_gmres_defaults, mk_cheb_init, mk_cheb_smooth, mk_cheb_pc |
| mk_amg.h | smoothed-aggregation algebraic multigrid, a V-cycle preconditioner | mk_amg_build, mk_amg_pc, mk_amg_free, mk_amg_defaults |
| mk_ilu.h | incomplete LU factorizations, a preconditioner for BiCGSTAB and GMRES: ILU(k) by levels of fill (ILU(0) to the complete LU), ILUT by a dual threshold in each row's own scale; A's order or reverse Cuthill-McKee's; a pivot rule that is IC(0)'s on a symmetric positive-definite matrix whose rows' largest entries are their diagonal entries | mk_ilu_build, mk_ilu_pc, mk_ilu_free, mk_ilu_defaults; MK_ILU_K, MK_ILU_T, MK_ILU_NATURAL, MK_ILU_RCM |
| mk_geom.h | triangle queries, BVH, winding number | mk_closest_pt_tri, mk_ray_tri, mk_bvh_build, `mk_bvh_*` |
| mk_geom.h | nearest points on two 3-D segments, their parameters and squared distance | mk_closest_seg_seg |
| mk_geom.h | refit the triangle tree's bounding boxes after moving its vertices | mk_bvh_refit |
| mk_mmeas.h | mass, center of mass, inertia and surface-to-surface distances on triangle meshes | mk_mmeas_mass, mk_mmeas_vertices, mk_mmeas_directed, mk_mmeas_symmetric |
| mk_wind.h | the generalized winding number of a triangle mesh through mk_geom's tree: second-order expansions of the nodes far from the point, exact solid angles near it, a bound on the error; an inside test that is the exact sum's decision on open, broken or overlapping meshes; batches; a batch of first hits | mk_wind_build, mk_wind_at, mk_wind_inside, mk_wind_many, mk_wind_inside_many, mk_wind_free, mk_bvh_first_hit_many |
| mk_sdf.h | triangle mesh to a signed distance grid, or a box's inside alone; trilinear samples of one field or several on a grid's nodes | mk_sdf_mesh, mk_sdf_mesh_box, mk_sdf_vox_box, mk_sdf_sample, mk_sdf_sample_fields, mk_sdf_free, mk_sdf_vox_free |
| mk_trace.h | streamlines and particles in a velocity given at the nodes of a regular grid, with a mask of the nodes out of the flow: arc-length steps with the reason a line ends, a point carried for a time | mk_trace_line, mk_trace_carry, mk_trace_where |
| mk_snet.h | surface nets on labels or a field | mk_snet_build, mk_snet_build_iso, mk_snet_faces, mk_snet_split |
| mk_vpflow.h | volume-preserving flow of a vector potential | mk_vp_ok, mk_vp_vel, mk_vp_advect, mk_vp_jacdet |
| mk_hhd.h | Helmholtz-Hodge split of 2-D motion | mk_hhd_init, mk_hhd_split, mk_hhd_readout |
| mk_ovl.h | shared volume of two closed meshes | mk_overlap_volume, mk_ovl_bvh |
| mk_sepvol.h | interpenetrating closed meshes moved apart | mk_sepvol, mk_sepvol_multi, mk_sepvol_restore |
| mk_dec.h | decimation without folds or crossings | mk_decimate, mk_decimate_map, mk_dec_defaults |
| mk_tet.h | tetrahedral volumes from a signed field or grid, material interfaces and mesh quality | mk_tet_stuff, mk_tet_stuff_grid, mk_tet_stuff_graded, mk_tet_stuff_bounded, mk_tet_cleave, mk_tet_materials, mk_tet_measure, mk_tet_measure_field |
| mk_vrd.h | reaction-diffusion in a closed tetrahedral volume with exchange across its membranes: steady state, slowest decay rates, time runs | mk_vrd_init, mk_vrd_steady, mk_vrd_modes, mk_vrd_run, mk_vrd_tau_run, mk_vrd_mean, mk_vrd_flux, mk_vrd_pair_flux, mk_vrd_source, mk_vrd_free |
| mk_remesh.h | redistribute triangle sizes on a surface while preserving creases and open boundaries | mk_remesh |
| mk_graft.h | marching tetrahedra, at exact or snapped crossings too; a mesh region replaced | mk_mtet, mk_mtet_snap, mk_graft_patch, mk_graft_stitch |
| mk_mrepair.h | repair triangle soups and indexed surfaces, with counts and distances for each repair | mk_mrepair, mk_mrepair_soup, mk_mrepair_weld, mk_mrepair_clean, mk_mrepair_split, mk_mrepair_orient, mk_mrepair_fill, mk_mrepair_crossings |
| mk_refit.h | a part rebuilt closed and clear of the meshes round it, at the part's own edge on request; the contact test between two meshes | mk_refit, mk_refit_check, mk_refit_obj_init, mk_refit_open_edges, mk_refit_defaults |
| mk_vcache.h | a triangle order for the post-transform vertex cache (Forsyth); its cache misses | mk_vcache_order, mk_vcache_acmr |
| mk_lod.h | levels of detail for a triangle mesh, two-sided surface bounds and source-aware verification of an in-memory mesh or mapped part | mk_lod_build, mk_lod_verify, mk_lod_verify_packed |
| mk_lod_mesh.h | the levels' triangles coarsened, grouped into clusters and quantized; positions and normals decoded | mk_lod_mesh_build, mk_lod_mesh_free, mk_lod_position, mk_lod_normal |
| mk_lod_pack.h | stream clustered levels and original-order indexed meshes to a pack, read positions and triangles from a checked mapping | mk_lod_writer_begin, mk_lod_writer_part, mk_lod_writer_exact32, mk_lod_writer_exact64, mk_lod_writer_quantized, mk_lod_writer_level, mk_lod_writer_view, mk_lod_writer_finish, mk_lod_writer_free, mk_lod_pack_open, mk_lod_pack_try_open, mk_lod_packed_level, mk_lod_packed_position, mk_lod_packed_triangle |
| mk_lod_precision.h | grid widths and measured three-dimensional displacement for an indexed level | included by mk_lod_pack.h |
| mk_lod_sha256.h | streaming SHA-256 for packed data, on mk_sha.h | included by mk_lod_pack.h and mk_fpack.h |
| mk_fpack.h | strided scalar fields, lossless or with an absolute or pointwise relative error bound, in independently readable blocks | mk_fpack_encode, mk_fpack_info, mk_fpack_tile, mk_fpack_block, mk_fpack_decode |
| mk_cut.h | a closed mesh cut along planes into closed pieces that join exactly, each new vertex's source; sections with holes and islands capped; a plane's loops probed | mk_cut_loops, mk_cut_clip, mk_cut_loops_holes, mk_cut_clip_holes, mk_cut_piece, mk_cut_defaults, `mk_cut_probe_*` |
| mk_reg.h | rigid and similarity registration: the best rotation, translation and scale between paired points (Horn's quaternion; Kabsch, Umeyama, weights), and ICP onto a mesh or a point cloud, point to point or point to plane, with trimming | mk_reg_horn, mk_icp, mk_icp_defaults, `mk_sim_*` |
| mk_hull2.h | the convex hull of points in the plane (Andrew's monotone chain on an exact orientation test), its perimeter, a point's signed distance from it | mk_orient2, mk_hull2, mk_hull2_perimeter, mk_hull2_dist |
| mk_locate.h | planar locations consistent with at least k-f closed distance ranges, all least-size reading exclusions, exact point membership | mk_locate2, mk_locate2_count, mk_locate2_quorums, mk_locate2_free |
| mk_poly2.h | exact operations on polygons with signed 64-bit integer coordinates: the four parts below | mk_poly2_boolean, mk_poly2_simplify, mk_poly2_area2, mk_poly2_result_area2, mk_poly2_orientation, mk_poly2_contains, mk_poly2_coord, mk_poly2_snap, mk_poly2_offset, mk_poly2_triangulate, mk_poly2_triangulate_q, mk_poly2_result_free, mk_poly2_mesh_free |
| mk_poly2_exact.h | integer predicates (orientation, a point's winding), exact rational coordinates and areas | mk_poly2_area2, mk_poly2_orientation, mk_poly2_contains, mk_poly2_result_area2, mk_poly2_coord, mk_poly2_snap |
| mk_poly2_bool.h | union, intersection, difference and exclusive or of filled sets (even-odd or nonzero fill), the crossings kept as exact rationals (Martínez, Rueda and Feito); crossing contours simplified | mk_poly2_boolean, mk_poly2_simplify |
| mk_poly2_offset.h | signed offsets in grid units with miter, round and square joins | mk_poly2_offset |
| mk_poly2_mesh.h | constrained Delaunay triangles of integer or rational contours, with holes and an optional longest edge | mk_poly2_triangulate, mk_poly2_triangulate_q, mk_poly2_mesh_free |
| mk_raster2.h | paths of lines and quadratic and cubic Bezier curves filled (nonzero or even-odd) or stroked to anti-aliased pixel coverage | mk_r2_move, mk_r2_line, mk_r2_quad, mk_r2_cubic, mk_r2_close, mk_r2_fill, mk_r2_stroke, mk_r2_mask_clip, mk_r2_tight_bounds |
| mk_nfp.h | exact translations for two parts to touch or for a part to fit in a sheet, including sliding and isolated fits | mk_nfp_build, mk_nfp_inner, mk_nfp_locate, mk_nfp_free |
| mk_geod.h | shortest paths over a mesh: the edge graph of triangles, tetrahedra or an edge list; Dijkstra from one or several sources, with predecessors, the nearest source and a distance limit, and many limited searches on one workspace, each costing only what it reaches; fast marching's geodesic distance over a triangle surface | mk_edge_graph, mk_dijkstra, mk_dijkstra_near, mk_dijkstra_ws_init, mk_dijkstra_ws_free, mk_fastmarch |
| mk_fatigue.h | cycles and fatigue damage from a stress record or spectrum, steel endurance factors, weld throat tractions and EN 1993-1-9 detail curves | mk_fatigue_rainflow, mk_fatigue_life, mk_fatigue_miner, mk_fatigue_marin, mk_fatigue_psd_damage, mk_fatigue_weld_throat, mk_fatigue_en1993_life |
| mk_flat.h | flatten a triangle disk with least-squares conformal mapping and optional as-rigid-as-possible refinement, with triangle distortion and the stretch of each seam edge | mk_flatten, mk_flat_defaults, mk_flat_free |
| mk_flat_topo.h | status codes and descriptions for surface flattening | mk_flat_reason |
| mk_rate.h | how a rate, a relaxation time or a viscosity follows temperature | mk_rate_q, mk_rate_arrhenius, mk_rate_wlf_log10, mk_rate_walther |
| mk_earth.h | WGS 84 Earth-centered coordinates, local east/north/up frames, ellipsoidal distance and bearings | mk_earth_ecef, mk_earth_geodetic, mk_earth_frame_init, mk_earth_to_enu, mk_earth_from_enu, mk_earth_geodesic |
| mk_utm.h | WGS 84 Universal Transverse Mercator grid coordinates and zone selection | mk_utm_forward, mk_utm_inverse |
| mk_can.h | integer signals in recorded CAN payloads, DBC message and signal definitions | mk_can_parse, mk_can_find, mk_can_bind, mk_can_decode_frame, mk_can_encode_frame, mk_can_decode, mk_can_encode_raw, mk_can_free |
| mk_grav.h | standard gravity; WGS 84 normal gravity at a geodetic latitude and ellipsoidal height, its surface gradient, a fast surface quadratic and a constant over a band of heights, both made from the field with their measured errors | MK_G0, mk_grav_normal, mk_grav_gradient, mk_grav_surface_fast, mk_grav_site |
| mk_edt.h | squared Euclidean distance transform of a float grid; labels of the nearest source; signed distance of a mask | mk_edt1_f32, mk_edt3_f32, mk_edt3_label_f32, mk_edt3_signed_f32, MK_EDT_FAR |
| mk_path.h | least-cost paths for a walker on a 2-D occupancy grid: 8-connected A* (octile heuristic, exact integer costs, a fixed tie rule), a clearance margin from mk_edt's distance, a soft cost near walls, waypoints by line of sight | mk_path_defaults, mk_path_map_init, mk_path_find, mk_path_clearance, mk_path_free, mk_path_map_free; MK_PATH_NONE, MK_PATH_START, MK_PATH_GOAL |
| mk_rgrid.h | a graded axis for a Cartesian grid: fixed vertices, the edges of thin metal placed by their side, the widest cell set by the shortest wavelength, neighbouring cells within a ratio, each line's reason | mk_rgrid_axis, mk_rgrid_edge_fraction, MK_RGRID_AUTO_EDGE |
| mk_fdtd.h | Maxwell's equations by leapfrog on a graded Yee grid in three dimensions: isotropic media with electric and magnetic loss, PEC and PMC walls, CPML faces, field and resistive line sources, voltage and current probes, Fourier planes | mk_fdtd_init, mk_fdtd_step, mk_fdtd_step_ports, mk_fdtd_step_sources, mk_fdtd_source, mk_fdtd_point, mk_fdtd_voltage, mk_fdtd_current, mk_fdtd_dft, mk_fdtd_dft_plane, mk_fdtd_free |
| mk_fdtd_run.h | many steps of mk_fdtd in one call, several per pass through memory (trapezoid blocks in y, a wavefront in x): the same fields to rounding, the same bytes for any split into calls and any thread count; z-directed ports, recorded field components | mk_fdtd_run |
| mk_fdtd_disp.h | dispersive media for mk_fdtd: Debye, Lorentz and Drude poles, a Djordjević-Sarkar wideband dielectric fitted as a sum of Debye poles, and the skin-effect surface impedance of conducting faces | mk_fdtd_set_poles, mk_fdtd_ds_fit, mk_fdtd_set_sibc |
| mk_fdtd_ade.h | Debye, Lorentz and Drude polarization integrated on the electric edges | mk_fdtd_set_poles |
| mk_fdtd_sibc.h | a rational surface admittance on conducting faces | mk_fdtd_set_sibc |
| mk_fdtd_ring.h | distribute a transverse electromagnetic port over a cable annulus, project voltage and current, move scattering measurements to reference planes | mk_fdtd_auto_ring, mk_fdtd_ring_init, mk_fdtd_ring_step, mk_fdtd_ring_voltage, mk_fdtd_ring_current, mk_fdtd_ring_s, mk_fdtd_ring_free |
| mk_fdtd_ring_scatter.h | all driven and receiving ring ports over a frequency band on a graded mesh | mk_fdtd_auto_ring_scatter |
| mk_fdtd_metal.h | current and loss on exposed conductor faces inside the mesh | mk_fdtd_metal_init, mk_fdtd_auto_metal_init |
| mk_fdtd_shield.h | foil and axial braid transfer through a two-sided thin sheet | mk_fdtd_shield_foil, mk_fdtd_shield_braid, mk_fdtd_set_shield, mk_fdtd_auto_shield, mk_fdtd_shield_field |
| mk_fdtd_load.h | material and wall loading combined in the electric update a line port sees | included by mk_fdtd_ade.h and mk_fdtd_sibc.h |
| mk_fdtd_auto.h | automatic graded Yee grid from a material scene, band and phase tolerance, solid conductors on the grid's edges, resolved sheet edges, wire or fixed-width ports and probes, the grid's size without its cells, field ring-down and multiport scattering under refinement | mk_fdtd_auto_build, mk_fdtd_auto_count, mk_fdtd_auto_init, mk_fdtd_auto_write_axes, mk_fdtd_auto_field_energy, mk_fdtd_auto_ringdown, mk_fdtd_auto_scatter, mk_fdtd_auto_converge, mk_fdtd_auto_free |
| mk_fdtd_auto_geom.h | the scene's shapes on the grid: boxes, extruded polygons with holes, closed triangle meshes and thin conducting sheets by priority, a material at a point, the edges a sheet holds, overlaps and open meshes refused | mk_fdtd_auto_geom_init, mk_fdtd_auto_material_at, mk_fdtd_auto_pec_at, mk_fdtd_auto_geom_free |
| mk_fdtd_auto_grid.h | the axes: cells a wavelength from a phase tolerance, each material's index bound over the band, absorbing layers; the scene's and the plan's structs | mk_fdtd_auto_cells_per_wave |
| mk_fdtd_auto_size.h | the axes of scenes with meshes: each part's thickness and gaps measured by rays, a cell width along each axis from them, the few planes that stay fixed | included by mk_fdtd_auto.h |
| mk_fdtd_auto_time.h | field energy, ring-down, the scattering matrix and the refinement loop | included by mk_fdtd_auto.h |
| mk_nf2ff.h | the far field from tangential Fourier fields on the six faces of a box: the complex spherical field, radiated power, directivity and gain | mk_nf2ff_weights, mk_nf2ff_at, mk_nf2ff_grid, mk_nf2ff_intensity, mk_nf2ff_power, mk_nf2ff_gain |
| mk_mom.h | the method of moments for perfectly conducting surfaces in free space (RWG currents on a triangle mesh; the electric or the combined field equation): delta-gap impedance, plane-wave scattering, the bistatic cross section | mk_mom_build, mk_mom_matrix, mk_mom_plane, mk_mom_gap, mk_mom_solve, mk_mom_current, mk_mom_far, mk_mom_rcs |
| mk_mie.h | the exact series of a perfectly conducting sphere: the two polarized complex amplitudes and cross sections against angle and frequency | mk_mie_pec_amplitude, mk_mie_pec |
| mk_mqs.h | magnetoquasistatics of thin wires: complete elliptic integrals K and E; a ring's field and coaxial rings' mutual inductance (closed forms); the Biot-Savart field of a straight segment and of a point dipole; partial mutual inductance of straight filaments and thin-wire kernels (Neumann, inner integral closed); a network of branches with mesh currents driven by source wires, optionally over one conducting plane; a line current over layered conducting ground with an optional thin sheet (Sommerfeld-Carson) | mk_ellipke, mk_mqs_ring_b, mk_mqs_coax_mutual, mk_mqs_seg_b, mk_mqs_dipole_b, mk_mqs_seg_mutual, mk_mqs_wire_mutual, mk_mqs_par_mutual, mk_mqs_mesh_solve, mk_mqs_net_b, mk_mqs_layer_refl, mk_mqs_line_ground |
| mk_mna.h | lumped circuits in DC, small-signal AC and the time domain, including controlled sources, switches and coupled coils | mk_mna_init, mk_mna_dc, mk_mna_start, mk_mna_ac, mk_mna_step, mk_mna_defaults, mk_mna_reason, mk_mna_free |
| mk_flow.h | liquid and gas pipe networks, restrictions, pumps and fans in steady flow and time | mk_flow_friction, mk_flow_pipe_drop, mk_flow_pipe_rate, mk_flow_curve_rate, mk_flow_orifice_rate, mk_flow_pipe_element, mk_flow_pump_element, mk_flow_orifice_element, mk_flow_volume, mk_flow_line |
| mk_mom_layer.h | currents on planar metal and vertical vias in a shielded box of layers, by frequency: the wall ports' Z and S, double-delay calibration, the cavity's poles | mk_mom_layer_mesh, mk_mom_layer_matrix, mk_mom_layer_ports, mk_mom_layer_currents, mk_mom_layer_calibrate, mk_mom_layer_deembed, mk_mom_layer_pole, mk_mom_layer_complex_pole |
| mk_mom_layer_mode.h | the layers' TE and TM reactions; the box's real or complex resonances | mk_mom_layer_mode_work, mk_mom_layer_mode, mk_mom_layer_residual, mk_mom_layer_pole, mk_mom_layer_complex_pole |
| mk_mom_layer_material.h | dispersive relative permittivity; a good conductor's sheet impedance | mk_mom_layer_epsilon, mk_mom_layer_good_conductor |
| mk_mom_layer_line.h | the quasi-static impedance and effective permittivity of a uniform strip | mk_mom_layer_line |
| mk_mom_layer_port.h | identical shunt launches calibrated; single shunts removed from a network | mk_mom_layer_calibrate, mk_mom_layer_deembed |
| mk_mom_layer_fft.h | the complex FFT of the spectral convolution | included by mk_mom_layer.h |
| mk_net.h | multiport network matrices at one frequency: S, Z, Y, ABCD and wave transfer, each port's own wave reference (power waves or pseudo-waves), paired modes, cascades, fixture removal, two-length propagation, passivity, reciprocity, group delay | mk_net_convert, mk_net_mixed, mk_net_cascade, mk_net_deembed, mk_net_two_line, mk_net_passivity, mk_net_reciprocity, mk_net_group_delay |
| mk_touchstone.h | Touchstone 1.1 and 2.0 network files read and written: per-port references, matrix and angle formats; noise data counted and skipped | mk_touchstone_read, mk_touchstone_write, mk_touchstone_free |
| mk_tline.h | transmission lines: coax and centered stripline impedance, single and coupled microstrip modes, a single strip's dispersion, conductor and dielectric loss | mk_tline_coax, mk_tline_stripline, mk_tline_microstrip, mk_tline_coupled, mk_tline_surface_resistance, mk_tline_conductor_loss, mk_tline_dielectric_loss, mk_tline_dielectric_loss_at, mk_tline_microstrip_wells, mk_tline_microstrip_kj |
| mk_xsec.h | straight lines of any cross-section, conductors and dielectrics as contours: the static capacitance matrix and the inductance of perfect conductors, each between two bounds; from them the impedance, the delay, the effective permittivity, and a pair's differential, common, odd and even ones | mk_xsec_defaults, mk_xsec_solve, mk_xsec_reduce, mk_xsec_line, mk_xsec_pair, mk_xsec_free |
| mk_vfit.h | rational fitting of sampled responses (vector fitting): common stable poles, a real state-space model, the bands where a scattering model is not passive and a repair of its residues, more samples chosen; the four parts below | mk_vfit_seed, mk_vfit_work_init, mk_vfit_fit, mk_vfit_work_free, mk_vfit_eval, mk_vfit_state, mk_vfit_state_eval, mk_vfit_bands, mk_vfit_enforce, mk_vfit_adaptive |
| mk_vfit_fit.h | poles seeded, relocated (classical or relaxed) and fitted, common to every response | mk_vfit_seed, mk_vfit_work_init, mk_vfit_fit, mk_vfit_work_free |
| mk_vfit_model.h | pole-residue and real state-space models checked and evaluated | mk_vfit_valid, mk_vfit_eval, mk_vfit_state, mk_vfit_state_eval |
| mk_vfit_passive.h | the bands where a scattering model is not passive; residues adjusted | mk_vfit_bands, mk_vfit_enforce |
| mk_vfit_adaptive.h | more frequencies chosen from a candidate grid | mk_vfit_adaptive |
| mk_red.h | the fixed reduction tree of GPU kits, on the CPU: sums, dot products, extrema, mean and variance | mk_red_sum, mk_red_dot, mk_red_max, mk_red_welford, mk_red_blocks |
| mk_f32.h | single-precision rules for checking GPU forms: flush-to-zero around a pass, reciprocals made in double | mk_ftz_begin, mk_ftz_end, mk_recip_f32, MK_FTZ_HAVE |
| mk_dd.h | double-double arithmetic: error-free sums and products, add, subtract, multiply, divide and square root with proved bounds, sums and dot products to about 106 bits | mk_two_sum, mk_fast_two_sum, mk_two_prod, mk_dd_add, mk_dd_sub, mk_dd_mul, mk_dd_div, mk_dd_sqrt, `mk_dd_*_d`, mk_dd_sum, mk_dd_dot |
| mk_ubudget.h | measurement uncertainty of a scalar model, ranked contributions, correlated inputs and a seeded Monte Carlo interval | mk_ubudget_gum, mk_ubudget_mc, mk_ubudget_compare |
| mk_sens.h | first and total variance shares by input or group, randomized Sobol designs, bootstrap intervals, output quantiles and Morris elementary effects | mk_sens_make, mk_sens_analyze, mk_sens_bands, mk_sens_free, mk_morris_make, mk_morris_analyze, mk_morris_free |
| mk_conv.h | observed order, Richardson limit and absolute fine-grid error estimate from three spacings with unequal refinement ratios | mk_conv3, mk_conv_out |
| mk_ctrl.h | sampled PID control, continuous and discrete linear systems, stability margins, state estimation and model identification | mk_ctrl_pid_step, mk_ctrl_zoh, mk_ctrl_tustin, mk_ctrl_margins, mk_ctrl_kalman_correct, mk_ctrl_riccati, mk_ctrl_arx, mk_ctrl_fopdt |
| mk_change.h | streaming changes in level, slope and spread relative to a healthy reference, with per-block probability bounds | mk_change_init, mk_change_push, mk_change_scale |
| mk_change_sensor.h | stuck, adjacent-code, clipped, periodically repeated and silent readings, with per-opportunity probability bounds | mk_change_sensor_init, mk_change_sensor_add, mk_change_sensor_tick, mk_change_sensor_scan |
| mk_change_batch.h | exact penalized segmentation of an unevenly timed record by changes in mean, variance or fitted line | mk_change_segment |

Each header's top comment describes its method, layouts and limits; each call's comment gives its arguments and
return values.

## Conventions

- Names: functions and types `mk_*`, macros and constants `MK_*`. Options come in a struct that the header's
  `mk_*_defaults` fills (`mk_jac`, `mk_gmres`, `mk_cheb`, `mk_amg`, `mk_dec`, `mk_refit`, `mk_cut`, `mk_root`,
  `mk_icp`, `mk_path`, `mk_theil`, `mk_bdf`, `mk_ilu`, `mk_xsec`); where a call says so, NULL stands for the defaults. A value
  marked MADE UP in a header was chosen, not measured: `mk_root`'s 200 steps, `mk_icp`'s 100 fits and rtol 1e-6,
  `mk_path`'s soft band (one radius) and soft cost (1), `mk_bdf`'s rtol (1e-6), atol (1e-9), 8 equal steps before
  a stop and Newton rate (0.2) that asks for a new Jacobian, `mk_ilu`'s ILUT droptol (1e-3), fill (10) and pivot
  tolerance (1e-10 of a row's largest entry), `MK_WIND_BETA_MAX` (64, the bound on beta; `mk_wind_inside` tries 3,
  6, 12, 24 and 48 before the exact sum), and `mk_reg_horn`'s tie thresholds among them. `mk_wind` has no options
  struct: the accuracy, `beta`, is `mk_wind_at`'s argument (the method's authors use 2), and `mk_wind_inside` starts at
  `MK_WIND_BETA_FIRST`, 3, measured: there its first walk decided every point of the tests' closed meshes. `mk_theil`'s
  options hold no MADE UP value (its defaults are every pair and `mk_theil_sen`'s median). `mk_smooth`, `mk_dd`,
  `mk_sobol` and `mk_hexq` have no options struct and no MADE UP value but the weights of the search behind `mk_sobol`'s
  table; the Gaussian's truncation is the caller's argument (scipy's default is 4).
- Doubles throughout, except `mk_sdf`'s stored distances, the scalar fields `mk_snet_build_iso`, `mk_mtet` and
  `mk_graft_patch` read, `mk_edt`'s grids, `mk_recip_f32`'s table, `mk_theil_slope_f32`'s arrays and work, the inputs of
  `mk_red_sum_f32` and `mk_red_dot_f32`, and `mk_fmaxf` and `mk_fminf`, which are `float`. An `mk_dd` is
  `{double hi, lo;}`, normalized (hi the value rounded to nearest). The complex calls (mk_zlin.h, mk_eig.h, the field,
  network and fitting headers) take C's `double complex`, in row-major arrays.
- Flat, row-major arrays with 0-based indices: a dense matrix is `a[i * n + j]`; a mesh is `V[3 v + k]` (coordinates)
  and `T[3 t + j]` (vertex indices); a grid is indexed `(k n1 + j) n0 + i`, x fastest.
  `mk_edt.h` takes its grid as `nx x ny x nz` with z fastest, point `(i ny + j) nz + k`, the order of the GPU kit it
  pairs with: a grid of this kit's order is `mk_edt3_f32(D, n2, n1, n0)`.
  `mk_path.h` takes its grid x fastest, cell (x, y) at `y nx + x`, the kit's order (its distances are
  `mk_edt3_f32(D, 1, ny, nx)` on the same memory); a cell's centre is at its integer coordinates, and the waypoints
  are in those units.
  A point set (`mk_reg`) is laid out as a mesh's vertices, `P[3 i + k]`, and a similarity `mk_sim` is p' = s R(r) p + t
  with r a unit quaternion (w, x, y, z), `mk_xf` with a scale. A point set in the plane (`mk_hull2`) is `P[2 i + k]`,
  and a hull is an array of the points' indices, counter-clockwise. `mk_sym_eig` returns its vectors in columns, as
  `mk_sym_jacobi` does. `mk_svd` is thin, k = min(m, n): u is m x k (column j the j-th left vector) and vt is k x n
  (row j the j-th right vector). `mk_band.h` stores a symmetric band by the columns of its lower triangle,
  `B[c (bw + 1) + k]` = A[c + k][c] for k = 0 to bw.
  A line (`mk_smooth`) is `x[i * sx]` for i = 0 .. n - 1 with a `ptrdiff_t` stride (negative or 0 allowed), so a
  grid's rows, columns and pillars are lines; y may share elements with x in any way.
  A Sobol generator (`mk_sobol`) writes a point as `dim` doubles; its own arrays are 66 eight-byte words a dimension. A
  hexahedron (`mk_hex_map`) is its 8 corners in the usual order: (-1,-1,-1) (1,-1,-1) (1,1,-1) (-1,1,-1) of the
  reference cube at -1 in the third coordinate, then the same four at +1; a rule's points are on [-1, 1]^3 and its
  weights sum to 8.
- Sizes are `int` in most calls; `long` or `size_t` where arrays can be larger (statistics arrays, triplet counts,
  point batches). `mk_vcache_order` and `mk_vcache_acmr` take a GPU's index buffer: `uint32_t` indices, a `size_t`
  triangle count.
- Return codes: 0 for success and -1 for a bad argument, no memory or a non-finite result. `mk_cg` and `mk_bicgstab`
  return 1 when they stop short of the tolerance. `mk_edt1_f32`, `mk_ftz_end` and `mk_recip_f32` return nothing; the
  three grid calls of `mk_edt` and `mk_red_welford` return 0 or -1; `mk_ftz_begin` returns -1 where it cannot set the
  mode; the other `mk_red` calls return their value, NaN for a missing array. `mk_graft_stitch` returns 1 to 5 with its result when that result is
  not clean: 2 inverted, 1 open, 3 split, 4 a zero-area triangle, 5 new crossing pairs, the first of them in that
  order, with every fault a bit in `rep->faults`; on -1, `rep->reason` says why. Some calls use -2 for a second
  failure: no memory in `mk_ode23s`, `mk_bdf_step`, `mk_bdf_init` and `mk_bdf`, an unusable held mesh in `mk_sepvol`,
  `mk_sepvol_multi` and `mk_sepvol_restore`. `mk_bdf_init`, `mk_bdf_reset`, `mk_bdf_run`, `mk_bdf_dense` and `mk_bdf`
  return 0 or -1 (and the first and last -2 for no memory); `mk_bdf_run` returns -1 for a refused request (t1 not finite
  or behind the integrator; with past, before its last step), which leaves y untouched, and -1 for a failure (f not
  finite at the start, a first step with no scale, maxsteps run out, the floor of 16 ulps of t), where the integrator
  holds the last step it accepted and y gets its state there. Calls that return a value say how they fail: `mk_lstsq`,
  `mk_lm` and `mk_vcache_acmr` return -1, `mk_nm`, `mk_nm_box` and the `mk_rate` laws NaN (`mk_rate_walther_fit` -1);
  `mk_lbfgs`, `mk_cmaes`, `mk_cmaes_box` and `mk_lbfgsb` set `status` to -1 (and return NaN when they cannot start). The
  `mk_dsp` designs, `mk_bq_set`, `mk_aweight_init`, `mk_fir_lowpass`, `mk_delay_init` and `mk_allpass_init` return 0, or
  -1 with their object untouched (a section left unset is not silence: check the return); `mk_onepole_a`,
  `mk_twopole_rms` and `mk_delay_read` return NaN for a bad argument; `mk_bq_run`, `mk_aweight_run`, `mk_delay_write`
  and `mk_allpass_run` check nothing. The `mk_bopt` calls refuse a box with a NaN bound, lo > hi, lo = +inf or hi =
  -inf, or a start that is not finite, before any call of the function; a start outside the box is clamped onto it.
  `mk_vcache_order` leaves the list untouched when it returns -1. `mk_refit` returns its status, 0 to 3 (clear, in
  contact, not closed or crossing itself, nothing left), with its result, and -1 with none; `mk_refit_check` 1 for a
  contact and 0 for none. `mk_refit` reads the target fields only when `edge` is not 0, and refuses (-1) an `edge` that
  is negative (but `MK_REFIT_EDGE_PART`) or not finite, `MK_REFIT_EDGE_PART` without 0 < `edge_lo` <= `edge_hi`
  (finite), an `edge_dist` or `edge_long` under 0 or infinite at the largest edge asked, and an `edge_margin` outside
  [0, 1]. `mk_cut_loops` and `mk_cut_clip` return 1 to 8 for a refusal (`MK_CUT_*`, the cut in `out->bad`) and -1 for a
  bad argument or no memory, each with `out->reason` and no result.
  `mk_path_find` returns 0 with a path, `MK_PATH_NONE` 1 when no path joins the two cells, `MK_PATH_START` 2 or
  `MK_PATH_GOAL` 3 for one outside the grid or on a wall, each with no path held, and -1 for a bad argument or no
  memory; `mk_path_map_init` 0 or -1, the map left empty.
  `mk_gmres` and `mk_gmres_op` return 1 when they stop short of the target (maxit, or a cycle that did not lower the
  residual), with the report in `mk_gmres_report`. `mk_ilu_build` returns 0, or -1 for a bad argument, a non-finite
  entry, no memory, more than INT_MAX entries in L or U, or a breakdown that no shift of the pivot rule serves (the
  factor then empty); an A whose elimination would leave the doubles' range (S [[1, 1], [-1, 1]] at S 2^1023 has u_22 =
  2^1024) is factored as A times the power of two that puts its largest entry in [1/2, 1), the factor's `scale`, which
  `mk_ilu_pc` multiplies r by (1, and the same bits as before, for every factor whose elimination stays in range);
  `mk_ilu_pc` returns 0, or -1 for a factor not built. `mk_root_brent`, `mk_min_brent` and
  `mk_root_expand` return 1 when `maxit` steps ran out, with the best point and its bracket in `out`, which counts the
  steps and the calls of f, and -1 also for a bracket without a sign change or a NaN value of f. `mk_icp` returns its
  status, `MK_ICP_CONVERGED` 0, `MK_ICP_MAXIT` 1 or `MK_ICP_FEW` 2 (under 3 pairs left), with its result, and -1 with
  the guess untouched.
  `mk_sym_eig` and `mk_svd` return the QL or QR steps they took, or -1; `mk_band_fwd`, `mk_band_back` and
  `mk_band_solve` return nothing. `mk_cov`, `mk_pearson` and `mk_spearman` return NaN for a bad argument, too few
  values or a series without spread, the `mk_dist` calls NaN for a bad argument, and the `mk_rvar` draws NaN for a bad
  parameter (`mk_rvar_dirichlet` -1), taking no word from the stream. Counts from `mk_rvar_poisson` and
  `mk_rvar_binomial` are doubles holding integers.
  `mk_tridiag_lu` and `mk_tridiag_lu_solve` return 0 or -1, as `mk_tridiag` does. `mk_sg_coeffs`, `mk_sg_plan`,
  `mk_sg_apply`, `mk_median_filter`, `mk_gauss_plan` and `mk_gauss_apply` return 0, or -1 for a bad argument (y
  untouched; a refused plan empty) or no memory. `mk_hull2` returns the hull's corner count and `mk_dijkstra`,
  `mk_dijkstra_near` and `mk_fastmarch` the number of vertices reached, or -1; `mk_edge_graph` and
  `mk_dijkstra_ws_init` return 0 or -1; `mk_hull2_perimeter` and `mk_hull2_dist` return NaN for a bad argument. The
  `mk_dd` calls return their pair.
  `mk_wind_build` returns 0 or -1 with the `mk_wind` empty, which the queries read as no mesh (a winding number of 0);
  `mk_wind_at` returns NaN, and NaN in `*err`, for a beta below 1 or NaN; `mk_wind_inside` returns 1 or 0.
  `mk_sobol_init`, `mk_sobol_scramble`, `mk_sobol_seek`, `mk_sobol_next` and `mk_sobol_point` return 0 or -1
  (`mk_sobol_next` -1 once the index is 2^64 - 1); `mk_hex_rule` returns the rule's point count, 0 past degree 21;
  `mk_hex_map` returns -1 when det J at one of the points given is not above 0 or not finite (every point still
  written): it checks those points, not the whole cell (Known limits); `mk_radinv` returns
  NaN for a base below 2.
- Callbacks: `mk_op_fn` (mk_sparse.h), `int f(void *ctx, const double *x, double *y)`, y = Op x, nonzero for a
  failure, which the solver returns as -1. `mk_fn1` (mk_opt.h and mk_root.h, the same type), `double f(double x,
  void *ctx)`, is the function of one variable `mk_golden` and the `mk_root` calls take.
  `mk_odefn` and `mk_odejac` (mk_ode.h), `void f(double t, const double *y, double *dy, void *ctx)` and
  `void jac(double t, const double *y, double *J, void *ctx)` with `J[i * n + j]` = d f_i / d y_j, are what
  `mk_ode23s`, `mk_bdf_step` and `mk_bdf` take; a NULL jac means forward differences.
- Memory: a call that builds an object (`mk_fft_plan`, `mk_spec_init`, `mk_csr_from_triplets`, `mk_ilu_build`,
  `mk_bvh_build`, `mk_wind_build`, `mk_sdf_mesh`, `mk_sdf_vox_box`, `mk_snet_build`, `mk_hhd_init`, `mk_graft_init`,
  `mk_mtet`, `mk_refit_obj_init`, `mk_refit`, `mk_cut_loops`, `mk_cut_clip`, `mk_cut_probe_init`, `mk_dct_plan`,
  `mk_sg_plan`, `mk_gauss_plan`, `mk_edge_graph`, `mk_dijkstra_ws_init`, `mk_bdf_init`, `mk_sobol_init`) allocates it
  with `malloc`. Free it with the matching `*_free` (`mk_gmesh_free` for a mesh, `mk_csr_free` for `mk_edge_graph`'s
  `mk_csr`, `mk_dijkstra_ws_free` for a workspace of 16 bytes a vertex, `mk_wind_free` for 24 doubles a node of the
  tree (about as much as the tree itself), `mk_bdf_free` for an integrator of 2 n^2 + (maxorder + 15) n doubles and n
  ints), which is also safe after a failed build. An `mk_ilu` factor holds L, U and, in reverse Cuthill-McKee's order,
  the permutation and a work vector of n doubles; it keeps no pointer to A. `mk_snet_faces` returns a `malloc`'d array
  for `free`.
  Calls that need scratch space either take a work array from the caller (`MK_RK4_WORK(n)`, `MK_DOPRI_WORK(n)`,
  `mk_fftm_c`'s and `mk_fftv_c`'s `work` (n values, apart from a; `mk_fftv_c` takes NULL and allocates them),
  `mk_dct_pair`'s `work` of `mk_dct_work(p)` values, `MK_JAC_WORK(m, n)`, `mk_theil_slope`'s and `mk_theil_slope_f32`'s
  `work` of `mk_theil_work(n, o)` values (at most `maxpairs` when a cap is set)) or allocate and free it within the
  call; `mk_dct_grid` and both Poisson solves allocate and free their own, and so do `mk_svd`, `mk_icp` (84 bytes a
  source point), `mk_ols`, `mk_rank`, `mk_spearman`, `mk_theil_sen` (up to 64 MiB of slopes), `mk_median_filter` (n + w
  doubles and 20 w bytes), `mk_hull2` (32 bytes a point), `mk_dijkstra` (8 to 12 bytes a vertex), `mk_fastmarch` (12
  bytes a vertex and 12 a triangle) and `mk_bdf`; `mk_sym_eig`, the `mk_band` calls, `mk_dijkstra_near` (its workspace
  and arrays), `mk_tridiag_lu` and `mk_tridiag_lu_solve` (the factors in the caller's `lu`, 2 n doubles) need nothing
  beyond their arrays. In `mk_dsp.h` the sample-by-sample calls and `mk_fir_lowpass` use caller storage.
  Batch filters and angle resampling allocate temporary memory. Release a rate-conversion plan with `mk_resample_free`.
  `mk_amg_build` and `mk_cheb_init` allocate; free with
  `mk_amg_free` and `mk_cheb_free` (safe after a failed build). `mk_gmres_op` takes a work array of
  `MK_GMRES_WORK(n, m)` doubles from the caller, or NULL to allocate within the call.
  GMRES requires disjoint `b` and `x` arrays because it reads the right-hand side again after each update. `mk_sg_apply` and
  `mk_gauss_apply` take a work array of `mk_sg_work(s, n)` or `mk_gauss_work(g, n)` doubles, or NULL to allocate within
  the call; a work array must not share elements with x or y.
  `mk_path_map_init` builds a map and `mk_path_find` a path; free them with `mk_path_map_free` and `mk_path_free`
  (safe after a failed call). `mk_path_find` allocates 25 bytes a cell of scratch and frees it within the call.
- `mk_closest_seg_seg` takes finite 3-D endpoints. Each output is optional. Returned parameters lie in [0,1].
  A point segment gets parameter zero. The coordinates and squared distance are rounded independently.
  A null endpoint or a nonfinite coordinate returns NaN and leaves the outputs untouched. Squared distance
  above the double range gives +infinity. If `long double` has the binary64 exponent range and precision,
  the nonzero endpoint coordinates may span at most 141 binary exponents. A wider span gives NaN with
  outputs untouched. The x86 extended exponent range covers every finite double endpoint.
  Pass NULL for both points to calculate only parameters and squared distance. The call can then identify
  the active endpoints first and evaluate just their projections. Ambiguous cases use the full calculation.
- After moving the vertices of an `mk_bvh` in place, call `mk_bvh_refit` before querying it. Keep the triangles
  and their indices fixed. The call updates all node boxes in linear time using constant additional space.
  It returns 0 on success, including for a built empty tree, or -1 for missing storage or a nonfinite referenced
  coordinate. A refusal preserves every previous box. Restore or repair the vertices before using the tree.
  Free a dependent `mk_wind` before changing the mesh and build it again afterward because its stored moments use the vertices.
  In a test on a 4,608-triangle sheet, small box queries visited 31.78 nodes per query after a mild drape
  (31.72 after rebuilding). With a two-turn twist they visited 171.94 nodes (86.05 after rebuilding).
  Rebuilding recovered its extra cost after about 5,900 such queries at that pose on the test machine.
- Borrowed pointers: a tree (`mk_bvh`), a graft (`mk_graft`), a potential (`mk_vp`), an obstacle (`mk_refit_obj`), a
  delay line (`mk_delay`) and an allpass (`mk_allpass`) keep pointers to the caller's arrays (the last two to rings a
  power of 2 long), which must outlive them; a hierarchy (`mk_amg`) keeps its first level's matrix
  and a smoother (`mk_cheb`) its matrix; an `mk_wind` keeps a pointer to its tree (`mk_bvh`), which, with its mesh,
  must outlive it unchanged; an integrator (`mk_bdf_state`) keeps the caller's f, jac and ctx, not y or atolv (copied).
- Threads: no call has global or static mutable state. An object a call takes as `const` (a plan, tree, matrix or grid)
  is only read, so threads may share it. Each thread needs its own `mk_rng`, `mk_sum`, `mk_welford`, `mk_wwelford` and
  work arrays. `mk_dist` and `mk_rvar` do not call the C library's `lgamma`, which writes the global `signgam`, so
  threads may call them at once.
  An `mk_amg` or `mk_cheb` writes its own work vectors in a V-cycle or smoothing, so each serves one thread at a time.
  An `mk_ilu` factor in A's order (`MK_ILU_NATURAL`) is only read by `mk_ilu_pc`, so threads may share it; one in
  reverse Cuthill-McKee's order writes its work vector in each `mk_ilu_pc`, so it serves one thread at a time.
  An `mk_dijkstra_ws` is written by every `mk_dijkstra_near` call, so it serves one call at a time; threads keep one
  each and may share the graph.
  An `mk_bdf_state` serves one thread at a time.
- Non-finite values: `mk_sdf_mesh`, `mk_sdf_mesh_box`, `mk_sdf_vox_box`, `mk_overlap_volume`, the three `mk_sepvol`
  calls, `mk_decimate`, `mk_graft_init`, `mk_refit`, `mk_refit_obj_init`, `mk_cut_loops`, `mk_cut_clip`, `mk_reg_horn`
  and `mk_icp` refuse non-finite coordinates, the last two non-finite weights too (`mk_bvh_build` does not check them);
  `mk_wind_build` refuses a coordinate that is not finite or a mesh whose moments, times the kernel's factors (up to
  45), are not 8 times under DBL_MAX (more than about 1e76 across: a triangle 2.5e77 across is refused), and takes a
  mesh under 2^-200 across times the power of 2 that makes it 1 to 2 across (`mk_wind`'s `scale`; each query's point is
  taken times it too), whose moments and terms would underflow: it takes every mesh from the smallest to about 1e76
  across; `mk_hull2` refuses a coordinate that is not finite or past 2^500 in magnitude, `mk_edge_graph` and
  `mk_fastmarch` one that is not finite, and `mk_dijkstra` a length that is negative or not finite and a start that is
  not finite; `mk_dijkstra_near` refuses the same starts, and the same lengths among those it reads. The solvers return
  -1 for a NaN or vanishing pivot or a non-finite answer rather than return it; `mk_sym_eig`, `mk_svd` and
  `mk_ilu_build` refuse a NaN or infinite entry, and `mk_band_chol` a pivot that is not positive and finite. The
  statistics calls need NaN-free input and give NaN for an empty array; `mk_corr`'s calls refuse a non-finite value,
  except `mk_rank` and `mk_spearman`, which rank infinities, and the histograms, which count NaN and infinite values
  apart; `mk_theil_slope_f32` also refuses a value of magnitude 2^127 or more, and both `mk_theil_slope` forms a slope
  that comes out infinite. `mk_sum` gives the IEEE result once the sum is not finite.
- Units are the caller's, except temperatures in K where `mk_rate_arrhenius` and `mk_rate_walther` need them, and the
  latter's mm^2/s. The `mk_dsp` calls take rates and frequencies in Hz, every rate as an argument (`fs`), and gains in
  dB; the calls that work in samples (`mk_bq_run`, `mk_delay_read`'s n, `mk_allpass_init`'s d) take no rate. Angles
  are in radians, except `mk_dec_opts`' `minangle` and `fold` and `mk_remesh_opts`' `feature_angle`, in degrees. The field, network and fitting headers work
  in SI units with the time convention exp(+i omega t): frequencies in Hz (`mk_vfit`'s in rad/s), wavenumbers in rad/m,
  impedances in ohms, `mk_mom`'s currents in A/m; `mk_nf2ff` takes peak complex amplitudes, and `mk_mie_pec` gives cross
  sections in square metres.
- FFTs: forward is e^{-i}, inverse e^{+i}, and neither is normalized.
- Transforms: the cosine and sine transforms are FFTW's unnormalized ones (a factor 2 on the sums); `scale` multiplies
  every result, so a round trip is normalized by passing the inverse's factor. `mk_poisson_*` take the box's lengths in
  the caller's units; rho is phi's units over length squared.
- Mesh queries break ties by the lowest triangle index, so their results do not depend on the tree's shape.
  `mk_decimate` takes, of equal costs, the lower-numbered vertex first. Its `refused` counts nine refusals: link, turn,
  edge, angle, fold, owned distance, sample distance, crossing and low. `mk_vcache_order` takes, of equal scores, the
  lowest-numbered triangle.
  `mk_path_find` expands, of equal f, the cell of greatest g, then the lowest index, and keeps a cell's first parent of
  least g: its costs are integers of 2^-24, so equal paths tie exactly and the path does not depend on the heap or the
  order neighbours are pushed.
  `mk_hull2` keeps, of points at one place, the smallest index. `mk_dijkstra` and `mk_fastmarch` settle next the
  vertex of least distance so far, of equal ones the smaller index, and `mk_dijkstra`'s predecessor of a vertex is,
  of the equal offers made before it settles, the smallest index, so neither depends on the order of a graph's
  entries, a mesh's cells or the sources. `mk_dijkstra_near` lists the vertices it reaches in the order
  `mk_dijkstra` settles them.
  `mk_wind_at` adds its terms in the tree's depth-first order, so its bits depend only on the tree and the point, and a
  mesh scaled by a power of 2 gives the same bits where the tree is the same (a mesh under 2^-200 across is computed
  scaled up, so this holds for the smallest too: a cube 2^-370 across gives the unit cube's bits).
  `mk_theil_slope`'s upper median takes, of equal slopes, the one a stable sort in pair order puts at rank N / 2 (only
  a zero's sign tells).
  `mk_theil_slope` takes each pair at its own scale: dx and dy as the pair computes them, a difference past the largest
  double as twice the difference of the halves; where `mk_theil_sen`'s scaling (x and y by the powers of two that put
  their largest values under 1) keeps every value normal its slopes are `mk_theil_sen`'s bit for bit.
  An `mk_bdf_state`'s time is `s->t + s->tc` exactly, `s->t` the nearest double: each step moves the time, the
  differences and Newton by one step, so a small step on a large clock loses nothing to t's rounding; f is called at
  the nearest double of each time, and y is the state at `s->t` to within half an ulp of t (exactly at a stop).
  `mk_sobol`'s points are integers scaled once by 2^-53, so every machine and compiler gives the same bits; a scrambled
  sequence depends only on its seed, dimension j's scramble on (seed, j), so the first coordinates do not change with
  the dimension count. `mk_hex_rule`'s points come in a fixed order (each orbit's images by permutation, then sign).
  `mk_hex_map` forms the map from the corners relative to corner 0, so an element moved by an offset its corners hold
  exactly gives the same weights bit for bit and its places moved, each rounded once at its own magnitude.

### Storing the original triangle mesh

For exact geometry checks, write the input coordinates with `mk_lod_writer_exact32` or `mk_lod_writer_exact64`.
Both keep every vertex and triangle in input order. To limit storage, pass a positive distance in model units to
`mk_lod_writer_quantized`. The writer chooses 16–32 bits per axis from the part box, decodes every vertex, and records
the greatest movement. For example, a tolerance of 1e-6 on coordinates in metres permits one micrometre of movement.
Use `mk_lod_verify_packed` to check a mapped part against the original. The byte layout, example and use of existing
coarser levels are in [LOD_FORMAT.md](LOD_FORMAT.md).

### Tetrahedra and material interfaces

`mk_tet_stuff` fills a closed negative region of a scalar field on a body-centered cubic lattice.
Pad the bounding box with at least one spacing of exterior on each side. Use `mk_tet_stuff_grid` for
trilinear interpolation on an `mk_sdf` grid. `mk_tet_stuff_graded` takes a second callback for the
desired edge length. `mk_tet_stuff_bounded` uses sequential warping and the two face-diagonal rules
of Labelle and Shewchuk (2007, Figure 3 and Table 1). Each returned cell has positive volume and
dihedral angles from 9.0551 to 160.5331 degrees.

For successive binary cuts, convert the result with `mk_tet_labels_from_mesh`, then call
`mk_tet_cleave` for each material. Set the initial boundary bit to zero when the cut should meet
the exterior. Previously flagged vertices are held on the outside of the next cut. `mk_tet_materials`
takes simultaneous continuous material scores, including three- and four-way junctions. It covers
the box rounded up to whole cells in each direction. Each cell carries one byte of material identity.
Incident materials share vertex indices on their interface.

Initialize output meshes with `{0}`. A successful call releases earlier storage. A refusal returns
a negative code and preserves the output. Use `mk_tet_mesh_free` or `mk_tet_labels_free` for disposal.
`mk_tet_measure` takes a mesh and an independently known field volume. It reports counts, signed
volume, the difference from that reference, and the smallest and largest of the six dihedrals per
cell. Without an analytic reference, `mk_tet_measure_field` estimates the negative volume in an
independent box and at a caller-selected spacing using midpoint columns and linear crossings.
Refine the spacing to check this estimate. `mk_tet_quality` reports geometry alone.
`mk_tet_check_angles` checks a caller's interval and requires a nonempty mesh of positive cells.

### Reaction and diffusion in a closed volume

`mk_vrd.h` solves `cap du/dt = div(D grad u) + s0 - k1 u - vmax u/(km + u)` in each region of a tetrahedral mesh,
with outward flux `P (u - uout)` through the outer surface. The same equation serves a concentration (`cap` 1) and
heat (`cap` = rho c, `D` the conductivity, `s0` the heat production, `P` the heat transfer coefficient). Each region
has its own constant tensor, capacity and reaction. Regions meet with continuous value and flux, or across a
membrane of finite permeability, which gives the vertices on it a second unknown. `mk_vrd_init` assembles the
stiffness, capacity and membrane matrices with `mk_fem.h`. A non-isotropic tensor must be positive definite: it
enters through the affine map that makes it the identity. `mk_vrd_steady` runs Newton steps with AMG-preconditioned
CG. `mk_vrd_modes` returns the smallest decay rates against the capacity matrix with `mk_speig.h`, optionally with
the uptake linearized at a steady state; the slowest time constant is the reciprocal of the first. `mk_vrd_run`
advances in time with `mk_sbdf.h`. The outside value may follow a callback. `mk_vrd_tau_run` recovers the slowest
time constant from the run's approach to its steady mean by inverting the SBDF2 amplification, exact for a linear
system. `mk_vrd_mean`, `mk_vrd_flux`, `mk_vrd_pair_flux` and `mk_vrd_source` give region means, the outward flux,
membrane fluxes and the total source. At steady state the outward flux equals the total source to the solver's
residual. Refine the mesh at least three times and pass each derived number to `mk_conv3` for its observed order,
Richardson limit and band.

### Mesh diffusion on triangles and tetrahedra

Build the connectivity once with `mk_fem_init`, then call `mk_fem_assemble` with vertex coordinates each time the
mesh moves. The symmetric matrix `L` is the negative stiffness. The consistent mass `M` and its row sums `lump`
integrate a constant to the area or volume. Barycentric lumping stays positive on an obtuse simplex. An obtuse
triangle can give a negative off-diagonal cotangent weight. The quadratic form of `-L` stays nonnegative.
For a surface tensor, give each triangle the three entries of a symmetric positive semidefinite matrix in its
edge-aligned tangent frame. The scalar identity takes the same arithmetic path as an omitted tensor. Adjacent
triangles must agree on winding. Supply reference normals to detect an absolute reversal. Tetrahedra require
positive signed volume. Zero Dirichlet data restrict both matrices to the free vertices. Open boundaries have
natural zero flux. Release the shared storage with `mk_fem_free`.

### Semi-implicit BDF steps

For `u' = L u + f(t,u)`, `mk_sbdf_step` evaluates the explicit reaction on the whole vector. Its solve callback
receives the shift and right-hand side. With mesh mass `M` and signed stiffness `K = mesh.L`, solve
`(M - gamma K) x = M rhs` using the chosen sparse solver, per species or on a coupled matrix.
The first SBDF2 step uses SBDF1. Provide two doubles per unknown for SBDF1 or five for SBDF2.
On a moving mesh with lumped mass, the conserved state can be carried as `q = M u`: evaluate the reaction as
`M f(q/M,t)` with its current mass. In the shifted solve use the new mass on the left, solve for concentration
against the supplied right-hand side, and return the new mass times that concentration.

### Exponential Runge–Kutta on periodic grids

On a periodic grid, plan `mk_etdrk4` with the step, axis lengths and a constant Fourier symbol for each species.
The complex arrays are species-major with x varying fastest. The callback reads and writes physical-space fields.
The plan holds twelve complex values per species and grid point, two scratch lines and the axis FFT plans.
The contour calculation runs once at setup. Each step uses four explicit evaluations.

### Sparse generalized modes

For `mk_speig`, supply both triangles of the symmetric stiffness and mass in sorted CSR. For the longest diffusion wavelengths, negate the assembled `mk_fem` matrix
`L` and pass that positive semidefinite stiffness together with its mass `M`. The smallest algebraic eigenvalues of a negative stiffness describe the shortest spatial scales.
The k returned vectors occupy consecutive columns of length n and satisfy `X^T M X = I` to rounding. The constant
Neumann mode is included. A positive definite preconditioner may use `mk_amg_pc` on a regularized stiffness.
For a changed mesh, `mk_speig_start` takes the previous low modes in the first supplied vector columns. Other columns
start from the seed. An initial space containing only higher invariant modes may reproduce those modes.
The block width sets working storage. A width greater than k supplies extra search directions. Return 0 gives all k
pairs, 1 signals an exhausted iteration budget or stalled search, and -1 signals an invalid input or numerical failure.

### Reaction–diffusion stability

`mk_turing_rate` takes `q = k*k` and returns the largest real part of the eigenvalues of `J - q D` for the supplied
reaction Jacobian and diagonal or full diffusion matrix. With `J = {0.8, 1, -1.8, -1}` in row-major order and
diagonal `D = {1, 20}`, the scan on `0 <= k <= 1.1` finds a growing band from 0.2719561 to 0.8222164 and a fastest
wavelength of 12.91072 length units. Test that the homogeneous mode decays to establish a diffusion-driven instability.
`mk_turing_spectrum` takes nonnegative eigenvalues of the positive spatial operator. It returns growth rates and
zero-based indices in input order. An exactly zero angular wavenumber has infinite wavelength.

### Speech onsets

`mk_onset_push` takes one frame's speech score, such as a voice-activity detector's probability, and the frame's time
in seconds. It returns 1 at an onset: speech that lasts at least `min_on` after at least `min_off` of silence. Speech
starts at a score of at least `on` and lasts while scores stay at or above `off`, so scores between the two neither
start nor end it. A run shorter than `min_on` is ignored and does not restart the silence clock. The onset's time is
the first frame of its speech; the report comes `min_on` later. Speak 5 s, pause 30 s, speak 1 s and pause 6 min: two
onsets, at 0 s and 35 s. `mk_onset_run` does the same over an array of frames at equal steps. Without a detector,
`mk_onset_floor_score` scores a frame's level (`mk_onset_dbfs`) by its height over a noise floor that rises at most
1 dB/s and falls at most 30 dB/s. Every default is MADE UP: `on` 0.5, `off` 0.35, `min_on` 0.10 s, `min_off` 1.0 s,
and the floor's -50 dBFS start, its rise and fall, and its score from 6 dB (0) to 18 dB (1) over the floor.

### Automatic FDTD grids

`mk_fdtd_auto_build` turns a scene in metres into everything `mk_fdtd` needs: three graded axes, a material for each
cell, the edges conductors hold at zero, dispersion poles with each cell's fraction, line ports and probes.
A scene lists materials (the background first), shapes with priorities (boxes, extruded polygons with holes, closed
triangle meshes, sheets), ports, probes, the band `fmin` to `fmax` in Hz and `phase_error`, the fractional phase error
a wavelength allowed. Give the limits and the wall type of each face with `bounded` 1, or leave them out for six
absorbing faces around the shapes. Start the plan with `{0}` and free it with `mk_fdtd_auto_free`.

```c
#include "mk_fdtd_auto.h"

mk_fdtd_auto_material air = {.eps_r = 1, .mu_r = 1};
mk_fdtd_auto_line port = {.start = {0.006, 0.007, 0}, .end = {0.006, 0.007, 0.003}, .resistance = 50};
mk_fdtd_auto_scene s = {.materials = &air, .nmaterials = 1, .ports = &port, .nports = 1, .fmin = 1.4e8, .fmax = 2.8e8,
    .phase_error = 0.04, .bounded = 1, .hi = {0.012, 0.014, 0.003}, /* a capacitor: plates at z 0 and 3 mm, */
                                                                    /* magnetic walls at its sides */
    .face = {MK_FDTD_PMC, MK_FDTD_PMC, MK_FDTD_PMC, MK_FDTD_PMC, MK_FDTD_PEC, MK_FDTD_PEC}};
const double f[3] = {1.4e8, 2.1e8, 2.8e8};
double re[3], im[3];
mk_fdtd_auto_record rec;
mk_fdtd_auto p = {0};
const char *err = mk_fdtd_auto_build(&p, &s, 1.0); /* NULL, or the reason; refinement 1; 2 halves the cells' widths */
if (!err) err = mk_fdtd_auto_scatter(&p, f, 3, s.fmin, s.fmax, (mk_fdtd_auto_stop){60000, 45}, re, im, &rec); /* S11 */
mk_fdtd_auto_free(&p);
```

A material with `conductor` 1 is a perfect conductor: every electric edge inside or on the part is held at zero, along
all three axes (bit a of `pec` at a vertex is the edge along axis a). A metal given by `sigma` alone is taken for one when
its surface impedance is under `phase_error` of free space's over the band, and refused, with the advice, when the part is
too thin for that; `conductor` -1 keeps it as a lossy medium, whose cells then follow its skin depth. Use
`mk_fdtd_auto_metal_init` to retain the surface loss of metal identified by its conductivity. `parts` in the plan says
for each shape what it was taken for and how many cells it holds.

In a scene with a mesh the cell widths follow the parts, not the vertices. Rays measure each part's thickness and the gaps
between conductors, a perfectly conducting wall of the domain being one more; on every grid line a part's thickness takes
`cells_part` cells (1), the gap between two conductors a port joins `cells_gap` (as many as a wavelength), any other gap
between conductors `cells_slot` (1). Ports, boxes, extrusions and sheets keep their coordinates as grid planes. A mesh's extents and its large faces normal to an axis become
planes unless one lies too near already: within half a cell, and for a flat face nearer than the narrowest cell the axis
has elsewhere. A flat face left out is at that other plane on the grid. The plan's `moves` and the count's list each one:
shape, axis, where it is, where the grid has it, and the share of the gap before it (or of the thickness behind it) that
this is. A share over `max_moved` (0.05) is refused, for an impedance that the gap sets is off by up to that share: draw
the two faces on one plane, or apart. A part that holds no cell center, or is thinner than a cell, is refused unless
`accept_missed` is set.

Refinement r splits every cell in r where r is whole. Between whole numbers a span takes as many cells as its size over r
asks for, and a cell that two planes hold stays until the next is due: `finer` and `denser` in the count tell what the
narrowest and the mean cell of each axis came to. Count a scene before you build it:

```c
mk_fdtd_auto_tally t;
mk_fdtd_auto_part parts[2];                          /* one a shape */
err = mk_fdtd_auto_count(&t, &s, 1.0, 5e-9, parts);  /* the grid's size, without its cells: 5 ns to simulate */
/* t.cells, t.plan_bytes + t.solver_bytes, t.smallest[3], t.dt, t.steps, t.missed, t.thin; t.force[a][0]: the narrowest
   cell on axis a, where it is, why (a wavelength, a part, a gap, two planes) and in or between which shapes;
   t.nmoves, t.move[0]: flat faces off their planes, the worst; t.nopen, t.open[0]: port ends that touch nothing */
```

Both ends of a port touch a conductor on the grid (a held edge or an outer wall), or the build refuses and names the port
and the end. An end meant to be open, as a probe's, is asked for with `open` in the port: 1 the start, 2 the end.

For a port with physical width, supply `port_widths` with one `mk_fdtd_auto_width` per port. Its `axis` is transverse
to the wire. Its `minus` and `plus` give the distances in metres on each side of the wire. A centred 3 mm terminal
extends 0.0015 m in each direction. A model cut at its plane of symmetry can use just one side. Each parallel path
gets the conductance for its share of the width. The solver drives all paths together and sums their currents.
A null array or two zero distances select the single wire. A wire, or a branch of a wide port, that lies in an outer
face of the domain is refused ("port lies along a fixed outer wall") unless that face is magnetic (`MK_FDTD_PMC`), as a
symmetry plane is: an aperture that reaches within half a cell of a conducting side wall puts a branch on it.

Beside a square edge of a solid conductor the field grows without bound and a grid with its planes on both faces finds too
much capacitance, by a share that falls only as the cell to the power 4/3: 2 to 20 % of the impedance at one to four cells
across a trace. The cells round such an edge therefore hold their material's permittivity times a factor under 1 and the
permeability times one over 1, which depend on nothing but the shape of the cells. On ten cross-sections (square lines,
strips, bars on a board and in pairs) at four cell sizes each the impedance came 3 to 1000 times nearer the truth. With a
single cell between two bars it was 0.9 to 6.5 % off, against 12 to 20 %. Only edges whose two faces lie on grid planes
are treated; `rims` counts the cells, and `plain_edges` 1 leaves them alone. The time step is 7 to 25 % shorter with them,
40 % with cells eight times as long as wide. A static solve of your own on the plan has to take the permittivity for the
capacitance and the permeability for the inductance, not 1 for both.

A shielded line of 48-sided parts with a 25 um tape round it, 4 mm long, takes 32,000 cells at 10 GHz; with a plane at
each vertex it would take 1.6e12. `max_cells` and `max_bytes` refuse a larger grid before its cells are allocated.
`min_cell` is a least width by axis. Shapes of equal rank may touch, along faces, edges or at points, but not overlap: the
test is exact on the coordinates given and takes about 2 s for 100,000 triangles that touch all over and 20 s for a
million, on one thread. `disjoint` skips it, for parts whose shared faces cross by rounding or were triangulated apart.
A refusal names the shapes and a place, and for a mesh that crosses itself the two triangles.

`mk_fdtd_auto_scatter` drives each port in turn until the field energy has fallen by `energy_db` from its peak and
returns the complex scattering matrix on power waves; `mk_fdtd_auto_converge` refines the grid until no entry at any
frequency changes by more than a tolerance. `mk_fdtd_auto_init` starts the solver from a plan for a run of your own, and
`mk_fdtd_auto_write_axes` writes each grid line with the reason it is there. A loaded cavity's first two modes converged
at order 2.18 over five grids, to 0.055 % of the exact roots; at 0.5 % the automatic grid took 1848 cells, the best
nearly uniform grid made by hand 2400.

### Coaxial cable ports, metal loss and shields

Build the grid with `mk_fdtd_auto_build` and solve the two-net transverse drawing with `mk_xsec_solve`. Each
`mk_fdtd_ring_spec` selects an axial grid plane and a vertex on each conductor using physical coordinates.
Use the signal and return coordinates in cyclic order about the positive axis. A closed metal shield supplies the
return. For a thin shield choose a vertex on a split tangential edge, available from `mk_fdtd_shield_field`.
Magnetic-wall (`MK_FDTD_PMC`) end planes accept a distributed source or load over the annulus.
The transverse potential gives the electric field per volt. Its area-weighted projection gives port voltage.
The matching magnetic projection gives current in amperes. `section.z` carries the impedance and bounds of the
physical section. `grid_z` gives the impedance of its discrete mode and helps assess transverse refinement.

`mk_fdtd_auto_ring_scatter` drives each ring in turn and returns complex S indexed by drive, receiver and frequency.
Its displayed reference is the section impedance. A positive `length` removes that much uniform, matched feed from
that port. The default phase uses the section's propagation delay. Supply `gamma[f]` in inverse metres for a lossy
feed with known propagation constant. A finite step budget and the required field-energy decay bound each launch.
For a time trace, set `source` and `resistance` on each `mk_fdtd_ring_terminal`, then call `mk_fdtd_ring_step`.
Terminal voltage and current both refer to the midpoint of the step. Independent E and H projections are separated
by half an axial cell and half a time step. Align their phases before forming an impedance.

To compute conductor loss, initialize from the scene with `mk_fdtd_auto_metal_init`. A thick, good conductor given
by conductivity loses energy on its exposed cell faces. An explicit `conductor=1` is ideal. To add a thin shield,
pass a closed envelope to `mk_fdtd_auto_shield` after initialization. Its boundary carries the sheet and its interior
keeps the scene's dielectric. Supply one sheet law per Cartesian direction. The foil law takes thickness, conductivity
and relative permeability. The axial braid law takes mean circumference, carrier and wire counts, wire diameter,
lay angle from the axis, conductivity and relative permeability. Divide the sheet's transfer impedance in ohms per
square by the circumference in metres for the cable's axial transfer impedance in ohms per metre. A cold initializer
for `mk_fdtd_auto_ring_scatter` can perform both steps. `test/t_fdtd_ring_sweep.c` runs this sequence.

The cable field extensions contain 30 planted faults.

### Near magnetic fields of wires

`mk_mqs.h` is for circuits small against the wavelength: currents drive fields without delay, by Biot and Savart's law,
and couple through mutual inductance, by Neumann's formula. SI units. A ring's field (`mk_mqs_ring_b`) and two coaxial
rings' mutual inductance (`mk_mqs_coax_mutual`) are closed forms in the complete elliptic integrals (`mk_ellipke`).
Other shapes are straight segments: `mk_mqs_seg_b` adds a segment's field to a vector, `mk_mqs_seg_mutual` and
`mk_mqs_wire_mutual` give two segments' partial mutual inductance as filaments and as round wires, and
`mk_mqs_par_mutual(l, r)` a wire's own. `mk_mqs_mesh_solve` finds the currents that source wires induce in a network of
resistive branches, above a perfectly conducting plane if there is one, and `mk_mqs_net_b` their field. By reciprocity
the voltage a loop picks up from a magnetic moment m is j omega m . B, B the field at the moment of 1 A in the loop.
`mk_mqs_line_ground` is a long wire over layered conducting ground, with or without a thin conducting sheet between.

### Propagation along a microstrip

`mk_tline_microstrip_kj(w,h,er,hz,eps_static)` gives effective relative permittivity at frequency `hz`. The strip
width and dielectric height are in metres. Supply the static value for the same `er`, for example
`mk_tline_microstrip(w,h,er).eps_eff`. Pass the resulting effective value to
`mk_tline_dielectric_loss_at(er,eps_eff,hz,tan_delta)` for the substrate attenuation in Np/m. Multiply by the
length in metres and by 20/ln(10) for decibels. Add the conductor loss separately.

For measurements, call `mk_net_two_line(short_s,long_s,delta_m,gamma_hint,&result)` at each frequency. The inputs
are row-major two-port S matrices (`S11,S12,S21,S22`) under the same port references. `delta_m` is the extra length.
A model or a preceding frequency supplies the signed propagation estimate `gamma_hint` to resolve the direction
and whole phase turns. On success, `result.gamma` gives attenuation in Np/m and phase in rad/m as its real and
imaginary parts. `factor` and `inverse_factor` are the individual estimates of exp(−gamma × delta_m).

### Cross-sections of transmission lines

`mk_xsec_solve` takes the bodies of a straight line's cross-section as closed contours, a dielectric by its relative
permittivity and a conductor by its net, and gives the capacitance matrix with and without the dielectrics. The plane
goes on to infinity; what a shield encloses does not see it. Each matrix comes as two bounds, from the two energy
principles of electrostatics on one mesh of triangles, which is refined where they disagree until they are `tol` apart.
The bounds hold whatever the mesh and the linear solver did, and carry over to every impedance:

```c
#include "mk_xsec.h"

/* a pair of 0.25 mm wires in a foil: loops of x, y, each with its first point again at its end (mm, any unit) */
mk_xsec_body b[] = {
    {.xy = wire_a, .end = (int[]){65}, .loops = 1, .net = 0},
    {.xy = wire_b, .end = (int[]){65}, .loops = 1, .net = 1},
    {.xy = foil, .end = (int[]){129, 258}, .loops = 2, .net = 2},        /* outside and inside */
    {.xy = fill, .end = (int[]){129}, .loops = 1, .net = -1, .eps = 2.1, .priority = -1}, /* under the wires */
};
mk_xsec x;
mk_xsec_modes p;
int bad, rc = mk_xsec_solve(&x, 4, b, NULL, &bad);      /* NULL: the bounds of C within 0.1 % of each other */
if (rc < 0) return rc;                                  /* MK_XSEC_CROSS, MK_XSEC_TOUCH ...: body bad is at fault */
if (!mk_xsec_pair(&x, 0, 1, NULL, &p))                  /* net 2 is the ground; a list of nets could float instead */
    printf("%g ohm, from %g to %g; %g ps/mm\n", p.diff.z.v, p.diff.z.lo, p.diff.z.hi, 1e9 * p.diff.delay.v);
mk_xsec_free(&x);
```

The mean of the bounds is usually 10 to 100 times nearer the truth than half their distance. One core took 0.1 to 0.4 s
for brackets of 0.1 % on pairs and coaxes, 1 to 2 s for 0.01 %. The time grows with the number of nets, as every one is
solved for and every combination of them is bracketed: 4 s for eight wires with their coats at 0.1 %.

### Paths in a velocity grid

`mk_trace_grid` holds a grid's nodes (`n`, `lo`, `h`), the three velocity components at them and a byte mask, 0 for a
node in the flow. `mk_trace_line` follows the streamline through a seed in steps of equal length, downstream or, with a
negative step, upstream. It says why it ended: a closed node (a solid, or outside the flow), the grid's box, the length
asked for, a speed under the limit, the room for points, or a velocity that is not finite. `mk_trace_carry` moves a point
for a time, each step at most one spacing long. Each takes fourth-order steps (`mk_rk4_step`) through the trilinear
velocity (`mk_sdf_sample_fields`, which finds the cell once for all the fields it is given).

```c
#include "mk_trace.h"

/* u, v, w: 64^3 floats each, x fastest; solid: a byte a node */
mk_trace_grid g = {.n = {64, 64, 64}, .lo = {0, 0, 0}, .h = 0.01, .u = {u, v, w}, .mask = solid};
static double xyz[3 * 2000];
static float speed[2000];
int stop, n = mk_trace_line(&g, (double[3]){0.1, 0.3, 0.3}, 0.003, 2.0, 1e-3, xyz, speed, 2000, &stop); /* n points */
```

### Lumped circuits

Describe terminals by node number (0 is ground), and currents from the positive terminal to the negative one.
`mk_mna_init` copies the element list into a zeroed circuit. An ideal voltage source, switch, capacitor or coil exposes
its branch current. A resistor, independent source, any of the four linear controlled source forms, exponential diode,
mutual inductance or two-terminal current/derivative callback can share the same circuit. A time-dependent independent
source takes a waveform and caller context. Node `k` has voltage `s.x[k-1]`. `s.current[j]` gives element `j`'s
accepted terminal current. The circuit's fields are read-only to the caller.

Start from a DC operating point with `mk_mna_dc`, or specify capacitor voltages and coil currents by element index with
`mk_mna_start`. `mk_mna_ac` returns complex node voltages and branch currents at a frequency in Hz, using the derivatives
at the DC operating point for nonlinear devices. A linear AC solve can start directly from the element list.

`mk_mna_step` advances using trapezoidal or variable-step BDF2 integration. With null options it takes the requested
duration. With `mk_mna_opts` the duration is a ceiling and a report is required. Read `used` for the accepted step and
`next` for the next suggestion. The error estimate compares stored voltages and currents against backward Euler.
Land at a switching instant, then change the switch settings or set the event argument for a discontinuous source.
Two backward-Euler half steps damp the edge before second-order integration resumes. Endpoint current imbalance is
reported in amperes, maximum node charge defect in coulombs, stored energy, source work, dissipated work and the
signed energy defect in joules. Positive source work delivers energy to the circuit, and the defect is the change in
storage plus dissipated work minus delivered work. The trapezoidal rule uses midpoint voltage times midpoint current.
BDF2 uses the same work quadrature, while backward Euler uses right-end work.

`MK_MNA_DENSE` factors the real equations for every solve. `MK_MNA_FIXED` reuses the same dense factor for identical
linear coefficients and switch positions. `MK_MNA_SPARSE` applies GMRES to the same coefficients in compressed rows.
All three reserve their real-step storage at initialization. AC uses a temporary complex dense factor. A refused call
preserves the accepted circuit, time and output. Call `mk_mna_reason` to describe the status, and `mk_mna_free` when done.

### Pipe and duct networks

Use pressure in Pa as the MNA potential and mass flow in kg/s as its current. Node 0 is the chosen pressure reference.
A pressure source prescribes a difference. For example, this pipe discharges into the reference reservoir.
The caller supplies its geometry and fluid properties.

```c
#include "mk_flow.h"

int pipe_delivery(const mk_flow_pipe *pipe, double supply_above_reservoir, double *kg_s)
{
    mk_mna_element e[2] = {{.kind=MK_MNA_V,.p=1,.value=supply_above_reservoir}};
    mk_mna s = {0};
    int rc = mk_flow_pipe_element(e+1,1,0,pipe);
    if (!rc) rc = mk_mna_init(&s,1,e,2,MK_MNA_DENSE);
    if (!rc) rc = mk_mna_dc(&s,0,NULL);
    if (!rc) *kg_s = s.current[1];
    mk_mna_free(&s);
    return rc;
}
```

Pipes use Darcy–Weisbach with absolute roughness, hydraulic diameter and a loss coefficient referred to the supplied
flow area. Colebrook–White is solved implicitly. The MADE UP transition blends 64/Re into Colebrook with
`t*t*(3-2*t)` between Re 2300 and 4000. Pump and fan points give pressure rise in Pa against increasing mass flow.
A valve and a fixed orifice share the same discharge coefficient law. Pass both absolute pressures to
`mk_flow_orifice_rate` to read mass flow, both pressure derivatives, choking and local vapor onset. In a network, give
each orifice the same absolute `reference` in Pa and a retained `mk_mna_port` descriptor. This port's callback receives
both terminal potentials and supplies one derivative for each. Hold each model, curve array and descriptor at its address
through the last solve. Change the valve's open fraction between steps and signal a discontinuity to `mk_mna_step`.

A fixed volume stores `V/a²` kg/Pa and a line carries inertance `length/area` in 1/m. Put the line in series with
its loss element and connect volumes to node 0. Supply sound speed at the operating state, including wall compliance
where needed. Start with `mk_mna_dc` or use `mk_mna_start` with volume gauge pressures and line mass rates.
`mk_mna_step` reports the node mass imbalance in kg/s and integrated mass defect in kg. Its pressure-times-mass-flow
work entries require division by a common constant density to obtain joules. The flow tests exercise 30 planted faults.

### Input sensitivity and numerical convergence

Use `mk_sens_make` to obtain model inputs for a power-of-two number of point pairs per independent scramble.
Each pair has one A row, one B row and one row per group with that group's B values substituted in A.
Evaluate each row once. With `m` outputs store output `o` in `y[row*m+o]`. A nonzero byte in the optional
failure array or any nonfinite model result returns `MK_SENS_FAILED` and preserves the destination.

`mk_sens_analyze` gives the variance share due to each group alone (first order) and including all its interactions
(total). Its optional intervals resample complete independent scrambles with a separate seed. `mk_sens_bands`
computes marginal output quantiles using the A and B responses. For cheaper screening, `mk_morris_make` needs
only `d+1` evaluations per trajectory. `mk_morris_analyze` returns the mean signed effect, its mean magnitude
and sample standard deviation per unit of input probability. Release the generated design with its matching free call.

`mk_conv3(h, value, safety, &out)` takes fine, medium and coarse spacings and one scalar value on each grid.
For `h={1,2,6}`, `value={11,14,46}` and `safety=3`, it returns order 2, extrapolated value 10 and absolute
fine-grid error estimate 3. The resulting band around the fine value runs from 8 to 14. For a nonzero fine value, dividing the
absolute estimate by its magnitude gives the fractional index.

### Measurement uncertainty

Give each input a name, its estimate, standard uncertainty, degrees of freedom and probability law.
A scalar `mk_vecfn` writes the model output to `y[0]`. The optional row-major correlation matrix has ones
on the diagonal. For independent inputs pass NULL. In this MADE UP example the model is `f(a,b) = 2a-b`.

```c
mk_ub_input in[] = {{"a", 3, 2, INFINITY, MK_UB_NORMAL}, {"b", 1, 1, INFINITY, MK_UB_NORMAL}};
mk_ub_gum g;
mk_ub_mc m;
mk_ub_row rows[2];
int rc = mk_ubudget_gum(f, NULL, 2, in, NULL, 0, 0.95, NULL, &g, rows);
if (!rc) rc = mk_ubudget_mc(f, NULL, 2, in, NULL, NULL, NULL, 0.95, 100000, 42, &m);
```

The estimate is 5. The input effects are 4 and −1 in output units. Their variances add to 17.
For correlated inputs a row includes half of each covariance cross term it shares. Rows are sorted by
absolute contribution to variance. Negative values show cancellation. `g.low, g.high` give the
first-order interval and `m.low, m.high` the equal-tail sample interval. After both calls succeed,
`mk_ubudget_compare(&g, &m, tol)` compares both endpoints at an absolute tolerance in output units.
A finite degree of freedom describes the uncertainty of an input's stated spread. For a whole covariance
estimated from one set of simultaneous observations, supply its degrees of freedom in `joint_dof`.
All output storage belongs to the caller. A refusal preserves both the result and the rows.
`MK_UB_INVALID` identifies invalid arguments, a bad correlation matrix or coverage the trial count cannot resolve.
`MK_UB_NOMEM` identifies an allocation failure. `MK_UB_MODEL` identifies a failed draw or model evaluation,
including a derivative the model cannot supply at the requested step. `MK_UB_RANGE` identifies a numerical
range or factorization failure. `MK_UB_JOINT` requests a joint sampler for the specified laws.
The interval comparison returns `MK_UB_UNAVAILABLE` for missing bounds, unequal coverage or an invalid tolerance.

### Changes in a stream or a recorded series

Include `mk_change.h` for all three procedures. Give the streaming chart a healthy reference line, its noise standard
deviation, a block size and a false-alarm budget. `mk_change_push` checks the level, slope and residual spread when a
block fills. Each alarm gives the test, the first and last observed times, the statistic and its probability bound.
At eight complete blocks a day and a budget of 0.03 (MADE UP example), a healthy Gaussian stream produces 0.24 alarms a day on average.
For exponentially correlated noise supply its correlation time in seconds. A separate healthy sample can provide a
robust scale through `mk_change_scale`, which uses the median absolute deviation.

For sensor faults, supply the smallest reported step and a lower bound on fresh noise after accounting for past values.
Include any saturation rails. Each rail needs its own healthy hit probability bound. The silence test takes a lower
bound on the arrival rate of valid readings. Call `mk_change_sensor_tick` to test a gap while the sensor is quiet.
Unknown step or noise disables run and repeat checks. NaN marks a missing observation. For a recorded series,
`mk_change_sensor_scan` returns the same alarms, including silence up to the specified end time.

For a recorded series, choose level, spread about a known center, or a change in fitted line. `mk_change_segment`
minimizes the total segment cost plus a penalty for each cut. It returns original row numbers, times and probability
bounds for the chosen model across the whole record. The header gives the costs, scale units and output capacities.

### Mass and distance on triangle meshes

Give `mk_mmeas_mesh` the vertex and triangle counts followed by the coordinate and index arrays.
For a closed solid of uniform density, `mk_mmeas_mass` returns surface area, volume, mass, center of mass,
inertia about the center and the coordinate origin, and the three principal moments with their unit axes.
Use density 1 for unit density. The area includes cavity walls. The tensors use the mesh coordinate axes.
Row `axes[k]` belongs to ascending moment `principal[k]`. For example, a solid cube of side 2 centered at
the origin and with unit density has volume 8, area 24 and three principal moments of 16/3.

`mk_mmeas_vertices` fills one hit per source vertex with the closest point on the target, its original
triangle index and the distance. The sign is negative inside a closed target by absolute winding.
An open target gives unsigned distances. The sign indicator reports which convention the call used.
`mk_mmeas_directed` bounds the greatest distance from any point of the source surface to the target.
`mk_mmeas_symmetric` takes the greater of the two directions. Each returns lower and upper bounds, an
absolute mean distance and an RMS distance. The means weight the source by area in a directed call and
both surfaces by their areas in a symmetric call. Supply a positive absolute tolerance in length units and
a maximum number of triangle regions to visit per direction. Each area average uses a distance field
within that tolerance of the true field, up to summation roundoff. `mk_mmeas_reason` describes a refusal.
The output retains its previous contents when a call fails.

### Repairing a triangle surface

Call `mk_mrepair(&mesh, &options, &report)` on an owned `mk_gmesh`. For independent triangle corners,
`mk_mrepair_soup(xyz, nt, &options, &out, &report)` reads nine doubles per triangle. Initialize `out` to
zero or pass an earlier owned result. Free a mesh with `mk_gmesh_free`. Null options select
`mk_mrepair_defaults()`. A null report is allowed. A refusal preserves the mesh, its buffers and the previous report.

The weld radius joins all vertices connected by steps within that distance. The lowest original index supplies the
coordinate and mark. The default radius is zero. Cleanup removes zero-area faces, then later copies of a face in
either winding, then unused vertices. Splitting separates vertex fans and copies their marks. Filling closes a simple
boundary using its existing vertices and a triangulation of minimum area. The full repair orients walls outward from
material, including cavity walls. The individual orientation call makes each closed component positive and each open
component internally consistent.

Crossing solids use the union of their occupied regions. Axis-aligned faces can use the exact cells bounded by
their original coordinate planes. Two convex polyhedra with triangular facets can also use an exact cut when
each required new point has a certified binary64 representation on both its edge and its cutting plane.
Other crossing groups can use a winding-signed distance field and marching tetrahedra. Set `allow_field=0` to
require an exact construction. Unaffected components keep their geometry, face order and marks. The marks of
newly constructed vertices are zero. An unchanged indexed result keeps its original buffers. A balanced axis-aligned
soup can share a whole face or interleave several sheets on one edge. Its directed edge uses and exact cells can
identify the exterior before dropping duplicate faces would erase the shared interface. Along a line of tangency,
splitting can copy the shared vertices while preserving every triangle and corner coordinate.

The report counts merged vertices, discarded flat and duplicate faces, unused vertices, split edges, extra fan vertices,
face reversals, filled loops, inserted cap triangles, intersecting face pairs and exact or field reconstructions.
`seam_edges` counts overused edges in soup components rebuilt before splitting. `crossings` counts face pairs
on the surface after that step. One geometric intersection may involve several face pairs.
`weld_move` is the largest movement to a retained representative, including across a chain. Split, orientation
and cap operations retain coordinates. An exact cut places new vertices on the original boundary planes.
`field_move` is the larger of the two maximum vertex-to-opposite-surface distances on rebuilt groups.
`field_spacing` records their largest grid spacing. Distances use the input units.

### Isotropic triangle remeshing

Use `mk_remesh(V, nv, T, nt, &options, &out, &report)` to redistribute triangles on an oriented
surface. Start with `mk_gmesh out = {0}`. Set `options.edge` to the desired length, or point
`options.field` at one positive length per original vertex. The field varies linearly over each
original triangle. Set `options.iterations` to the number of split, collapse, flip and relaxation
cycles. Zero validates and copies the surface.

Set `feature_angle` in degrees. A turn exceeding that angle between adjacent face normals marks a crease.
Use 180 to disable angle detection. An optional `feature[3*nt]` marks side k from corner k to
corner (k+1) modulo three. A mark on either incident face suffices. Original feature and boundary
vertices stay in place, and a long protected edge can acquire a midpoint. Each new or moved free
vertex projects onto the input patch to which it belongs. The split and collapse thresholds and the
valence targets follow Botsch and Kobbelt, *A Remeshing Approach to Multiresolution Modeling*,
section 4, p. 193. [Authors’ paper](https://www.graphics.rwth-aachen.de/media/papers/remeshing1.pdf)

On success, `out.V` and `out.T` hold the new surface and `out.keep` marks constrained vertices.
Use `mk_gmesh_free(&out)` to release it. The optional report counts splits, collapses, flips and moved
vertices across completed cycles. A refused call returns −1 and preserves the previous output and report.

### Placing flat parts by their outlines

Pass the stationary outline first and the moving outline second. Both are `mk_poly2_set` values on the same integer
grid, with holes given by even-odd fill. A point in the result is the translation added to every moving vertex.
Supply the part in its intended orientation. For a cutting allowance, use `mk_poly2_offset` first. Convert its result
to the chosen input lattice with `mk_poly2_snap` and account for any rounding when setting the clearance.

Initialize a `mk_nfp_result` with `{0}`. After `mk_nfp_build(fixed, part, &map)`, `mk_nfp_locate(&map, t)` reports
`MK_POLY2_INSIDE` for material overlap, `MK_POLY2_BOUNDARY` for touch and `MK_POLY2_OUTSIDE` for separation.
After `mk_nfp_inner(sheet, part, &map)`, the same values mean fits with clearance, fits touching and fails to fit.
A successful build replaces the map. A return of −1 preserves the previous map. Release it with `mk_nfp_free(&map)`.

Walk `map.area` for the oriented contours, `map.lines[0..nlines)` for additional closed contact segments, and
`map.points[0..npoints)` for isolated fits. All coordinates are exact homogeneous rationals. For example, a 4 by 2
part in a 4 by 6 rectangular sheet, both with lower left at the origin, fits along the line from (0,0) to (0,4).

### Packing a field

Give `mk_fpack_encode` the sample type, the number of axes, their lengths and a nonnegative finite bound.
With `MK_FPACK_ABS`, the bound has the same units as the samples. With `MK_FPACK_REL`, each finite
sample `x` has its own allowed absolute error `bound * abs(x)`. A zero bound copies the exact bits.
Both signed zeros, both infinities and each NaN payload retain their bits at every bound. Use
`MK_FPACK_U8/U16/U32/U64` with zero bound for integer words of either sign and indices. Decimal-origin
readings passed as binary32 or binary64 round-trip in their original binary representation at zero bound.

```c
mk_fpack_spec spec = {MK_FPACK_F64, 2, MK_FPACK_ABS, {width, height, 1}, 0.001};
mk_fpack_view input = {samples, bytes, 0, {sizeof(double), row_bytes, 0}};
mk_fpack_buf packed = {0};
int status = mk_fpack_encode(&spec, &input, &packed);
if (status == MK_FPACK_OK) status = mk_fpack_decode(packed.data, packed.size, &destination);
free(packed.data);
```

Each view describes an allocation in bytes. `origin` locates its first logical sample. Signed byte strides
allow padding, transposes and reversed axes. Pass 1 for unused dimensions. Broadcast input is allowed.
Output accepts every layout with disjoint sample bytes, including interleaved strides. Zero-initialize
the packed buffer on first use. Calls return `MK_FPACK_OK`,
`MK_FPACK_INVALID` (arguments), `MK_FPACK_FORMAT` (unreadable frame) or `MK_FPACK_NOMEM`.
A refused call preserves the caller's outputs.

`mk_fpack_info` reads the shape, bound and block count. `mk_fpack_tile` gives a block's origin and shape.
`mk_fpack_block` decodes that block into a local view from a read-only mapping. Blocks are numbered with
axis 0 fastest. Their maximum shapes are 256, 32 × 8 and 8 × 8 × 4 in one, two and three dimensions.
The encoder measures the stored lengths of exact shuffled words, Lorenzo residuals and residuals from
linear and quadratic fits along each available axis. It keeps the shortest. Each block starts a fresh
prediction history. The built-in byte coder stores runs or literals. The calls ending in `_with` take
a final `const mk_fpack_codec *` argument for a caller-supplied byte coder with a stable on-disk ID.

Revision 1 uses little-endian words. The 88-byte header contains `MKFP`, revision, type, rank, bound mode
and coder (one byte each), seven zero bytes, three 64-bit dimensions, the binary64 bound, the 64-bit total
size and SHA-256 over the preceding 56 bytes. A directory of 64-bit offsets gives each block start and
one final end offset. A block begins with its 64-bit ordinal, predictor, lane width, payload coder
(zero for verbatim) and a zero byte, then a 16-bit binary exponent biased by 1074 and a 16-bit expanded
byte count. The payload follows, then SHA-256 over the block descriptor and payload. Predictor 0 stores
exact words, 1 uses Lorenzo, and pairs 2/3, 4/5 and 6/7 select linear/quadratic prediction along x, y and z.
Integer residuals use even codes for nonnegative values and odd codes for negative values. An all-ones
lane word marks an exception whose literal sample bits follow the shuffled planes in sample order.
`test/bench_fpack.c` compares both directions on generated fields against the zstd command at levels 1, 3 and 19.

### Flattening a triangle patch

`mk_flatten` places an indexed surface in the plane. Start with `mk_flat_map map = {0}` and pass flat arrays of
three coordinates per vertex and three vertex indices per triangle. The default conformal map (LSCM) minimizes
the area-weighted squared departure from the conformal equations. Two vertices set the frame. With automatic pins the initial pattern has the same total rim
length as the surface. To prescribe points, set both indices in `pin` and both planar positions in `pin_uv`.

```c
mk_flat_map map = {0};
mk_flat_opts o = mk_flat_defaults();
o.arap_steps = 8;
int status = mk_flatten(nv, xyz, nf, triangles, &o, &map);
```

The optional rigid refinement (ARAP) starts from LSCM. Each update fits a rotation per face, then solves for
shared planar positions. Naturally narrow vertex orderings use the kit's banded Cholesky solver. Wider systems
use sparse conjugate gradients. Both paths check the residual. `iterations` counts completed updates. At success `map.uv` gives two coordinates per
vertex. For each face `area_ratio` is signed and `angle_error` is the largest absolute corner-angle change in
radians. Edge `boundary[i]` to `boundary[(i+1)%nb]` has length ratio `stretch[i]`. For instance, `1.02` means a
flat seam 2% longer than its original edge. `mk_flat_reason(status)` explains refusals. A successful call replaces
the map, a refused call preserves it, and `mk_flat_free(&map)` releases it.

### Planar distance ranges

Give `mk_locate2(r, k, f, &out)` one `mk_locate_range {x, y, lo, hi}` per reading and an output initialized with
`{0}`. Use one length unit throughout. A measured distance `d` with absolute tolerance `t` gives lower bound
`max(0,d-t)` and upper bound `d+t`. The solver treats the supplied binary64 endpoints as exact. If the application
needs to enclose an interval whose ends fall between representable values, round its lower end down and its upper
end up. The quorum is `k-f` with `0 <= f < k`. The call returns zero on success.

`out.point` lists the distinct feasible circle extrema and crossings, each with its depth and exact generating
boundary IDs. `out.npoint == 0` means the feasible region is empty. To test a location anywhere within the inputs' 189-bit span, call
`mk_locate2_count(r, k, x, y, &count)` and compare the count with the quorum. The feasible region may include interior,
holes, disconnected pieces or single points. A nonempty intersection of any quorum is compact. Its leftmost point
lies on a boundary. Where only one distinct boundary is active its leftmost or rightmost extremum is a witness, and
where two are active their crossing is a witness. The two horizontal extrema on each circle are antipodes.

For candidate `j`, bit `i%8` of `out.excluded[j*out.stride+i/8]` identifies a reading left out. Each of the
`out.nbest` entries in `out.best` indexes a different minimum omission set. For example, take radius-five circles
centered at (0,0) and (6,0), and a third reading fixing the point at (3,5). With one allowed omission, (3,4) and
(3,-4) satisfy both circles. Both name only reading 2. If more than one explanation ties, all appear in `best`.
`mk_locate2_quorums(&out, visit, arg)` optionally calls `visit(ids, f, arg)` for each feasible list of exactly `f`
omitted readings, once each. Returning nonzero from the callback stops enumeration. End with `mk_locate2_free(&out)`.

### Fatigue under repeated loading

Give `mk_fatigue_rainflow` signed samples in time order. Each closed cycle counts once and each remaining
excursion counts one half. Each event retains its original endpoints, full range and mean. For a repeating
block, a complete period starting and ending at a global extreme includes the closing excursion.

`mk_fatigue_sn` takes a fully reversed amplitude in Pa, cycles there and a positive inverse slope on
either side. Equal slopes give one Basquin line. A zero lower slope gives an endurance limit. In a MADE UP example,
a material curve through 32 MPa at 128 cycles with slope 3 predicts 16 cycles at 64 MPa. A record of
16 complete excursions between −64 and +64 MPa gives Miner damage 1.
`mk_fatigue_miner` applies the chosen mean-stress correction to half of each recorded range and adds
count divided by life. Goodman and Gerber take tensile strength. Elastic Morrow takes the fatigue strength
coefficient. Elastic Smith–Watson–Topper uses peak stress and amplitude. The Marin functions adjust a
polished specimen's endurance using supplied ratios or empirical steel fits for finish, size, temperature
and reliability (Budynas and Nisbett, 8th ed., pp. 279–285).

For a centered, stationary Gaussian stress, `mk_fatigue_psd_moments` accepts one-sided FFT-bin densities
in Pa²/Hz with uniform spacing in Hz. `mk_fatigue_psd_damage` returns damage per second by Dirlik or the
narrow-band approximation for one S–N **range** slope. Use twice the material curve's reference amplitude.
Multiply the rate by seconds of exposure.

For a straight fillet or butt weld, give `mk_fatigue_weld_throat` the signed force and moment at the
effective throat centroid. `mk_fatigue_weld_ranges` resolves two proportional load extrema into transverse
and longitudinal ranges. `mk_fatigue_en1993_life` takes the nominal stress range in Pa and the applicable
class number in MPa from EN 1993-1-9:2005, §7.1, pp. 14–16. Table 8.5, detail 8, p. 25 gives class 80
for longitudinal throat shear in a continuous fillet transmitting shear flow. For a one-sided transverse butt
without backing, Table 8.3, detail 13, p. 23 uses the nominal plate stress and specifies the conditions for
classes 36 and 71. Use `mk_fatigue_miner_add` to accumulate counts at these detail lives or at supplied
material-test lives.

### Three-dimensional frames

Use `mk_frame_node` for joint positions and `mk_frame_member` for straight members. Supply Young's modulus,
shear modulus, density and section properties referred to centroidal principal y and z axes. The beam
model places the shear center on the member line. A beam takes its local x direction along the two material
ends. Its reference vector sets local y by projection perpendicular to x. Optional rigid offsets connect
each joint to its material end. Use `mk_frame_round` or `mk_frame_box` to obtain the section from its outside
dimensions and wall thickness. A positive `bend_flexibility` scales bending compliance while retaining the physical
section for mass and stress, for example in a preprocessed tube bend. Zero takes the nominal compliance. A truss carries axial force. Choose Euler–Bernoulli bending or shear-flexible
Timoshenko bending for a beam.

Zero-initialize inputs. Nodes use three translations followed by three rotations, in world axes by default.
A node can supply a right-handed orthonormal basis for all six components. Bits of `fixed` select prescribed
values. `spring` gives stiffnesses to ground. `load` gives applied forces and moments. Welded ends share
the joint rotation by default. To release an end rotation, set its axis bit in `release[end]`.
Use zero `joint[end][axis]` for a hinge or supply a positive rotational spring stiffness.
Member point forces use a length fraction. Line loads vary linearly between their end intensities.
Both use member axes. Thermal load takes a free axial strain (expansion coefficient times temperature change).
Multiple loads add in input order. Apply transverse forces to a truss at its nodes.

`mk_frame_static` and `mk_frame_pdelta` return nodal motions, residual reactions on prescribed DOFs,
local end motions and local end forces acting on each member. A ground spring exerts `-spring[d]*u[d]`.
`mk_frame_station` gives section forces, moments and stresses at a length fraction, immediately to the
right of an applied point force. A fiber supplies its y and z and its two rows of shear-stress factors
for local shear forces and torque. For pure twist of a circular tube the torque factors are `-z/J` and
`y/J`. A positive yield stress gives the von Mises stress divided by yield. A missing yield gives -1.
Consistent SI inputs give metres, radians, newtons, newton-metres, pascals and hertz.

`mk_frame_frequency` returns the requested lowest natural frequencies. `mk_frame_buckling` returns the
smallest positive multipliers on the model's reference loading. Both return mode-major nodal and local
motions. Prescribed motions are homogeneous in a mode. The largest absolute generalized coordinate is
scaled to one. A free body's zero-frequency shapes can span any basis of its rigid-motion subspace.
Initialize a result or mode set to `{0}` and release it with `mk_frame_result_free` or `mk_frame_modes_free`
before reuse. A failed call leaves the output untouched.

### Feedback control and linear systems

A PID step takes a reference, a reading, feedforward in actuator units, and the elapsed time in seconds.
Initialize with `mk_ctrl_pid_init`, then read `pid.out` after each successful `mk_ctrl_pid_step`.
The proportional and filtered derivative terms have independent reference weights. The integral uses the full
tracking error. Set independent rising and falling slew rates and hard output bounds. Select conditional
integration or back-calculation. Manual mode obeys the same limits. Switching in either direction or changing
active gains with `mk_ctrl_pid_retune` holds the applied output for the transfer sample.

Transfer-function coefficients descend in powers of s or z. Matrices are row-major. A sample period of zero
selects continuous time. The following unit step through a one-second lag with 0.05 s transport delay
has output 0 at time zero and `1-exp(-0.05)` at 0.1 s.

```c
#include "mk_ctrl.h"

double b[] = {1}, a[] = {1, 1}, plant_store[3], sample_store[8], y[21];
mk_ctrl_tf tf = {1, 2, b, a, 0, 0.05};
mk_ctrl_ss plant, sampled;
if (mk_ctrl_tf_ss(&tf, plant_store, 3, &plant) ||
    mk_ctrl_zoh(&plant, 0.1, sample_store, 8, &sampled) ||
    mk_ctrl_step_response(&sampled, 0.1, 1, 21, y)) return -1;
```

`mk_ctrl_zoh_order` includes the input history in the state count. `mk_ctrl_ss_size` gives storage in doubles.
`mk_ctrl_tustin` optionally matches a specified frequency in rad/s. `mk_ctrl_pade` replaces a continuous
delay with a rational approximation of the requested order. Convert a state model back with `mk_ctrl_ss_tf`.
`mk_ctrl_roots` gives finite poles or zeros. `mk_ctrl_bode` returns dB, radians and the complex Nyquist
coordinates on the caller's frequency grid. `mk_ctrl_margins` returns the gain factor, signed phase margin
and additional delay in seconds, each with its own crossing frequency.

`mk_ctrl_kalman_predict` and `mk_ctrl_kalman_correct` update the state and its covariance in caller storage.
`mk_ctrl_riccati` computes the stabilizing steady correction gain. `mk_ctrl_arx` fits output and delayed
input coefficients by least squares. `mk_ctrl_fopdt` estimates gain, lag and delay from a recorded step
of known size and baseline. The control tests exercise 40 planted faults.

### Sampled signals

For a rate change by positive integers L/M, start with `mk_resampler r = {0}`. Call
`mk_resample_plan(&r,L,M)`, get the output count with `mk_resample_count(&r,n)`, and call
`mk_resample_apply(&r,x,n,y,capacity)`. Output sample j is at j M/L input intervals, with the first
output aligned to the first input. Release the taps with `mk_resample_free(&r)`.

`mk_analytic_fft` returns a complex signal for one periodic record. `mk_analytic_fir` computes
the quadrature with a centered finite filter. `mk_analytic_envelope(z[i])` gives the amplitude.
`mk_analytic_frequency(z[i],z[i+1],fs)` gives the mean phase rate over that sample interval, in Hz.
`mk_filtfilt(sections,ns,x,n,y)` filters a record in both directions with matched end states. For
a rotating shaft, `mk_order_speed` takes speed in turns/s and `mk_order_tach` takes pulse times
and pulses/turn. Both return samples spaced by the caller's step in turns. At 32 samples/turn,
a third-order vibration makes three cycles in each group of 32 samples.

To measure a transfer function, initialize `mk_spec` with the desired window, then call `mk_csd`
once on synchronized input x and output y. Feed its cross-spectrum and input power to `mk_transfer`
for H1, its cross-spectrum and output power to `mk_transfer_h2` for H2, and all three spectra to
`mk_coherence`. H1 estimates the gain with uncorrelated noise on the output. H2 assumes such noise
on the input. With both channels noisy these assumptions can give different answers.

`mk_allan_dev(y,n,m,kind,&dev,&terms)` measures variation between consecutive groups on a gap-free
record of fractional frequency. At 100 samples/s, m = 20 gives an averaging time of 0.2 s.
Choose `MK_ALLAN_CLASSIC`, `MK_ALLAN_OVERLAP` or `MK_ALLAN_MODIFIED`. The optional term count is
the number of squared differences in the estimate. `mk_allan_noise` compares the log slope across
two averaging times to the single-noise slopes within a caller-supplied tolerance.

### Earth coordinates and map grids

Pass latitude and longitude in degrees, north and east positive, and height in metres above the WGS 84 ellipsoid.
`mk_earth_ecef` converts a geodetic position to Earth-centered Cartesian metres. `mk_earth_geodetic` recovers
the nearest point on the ellipsoid and its height. Initialize a local frame with `mk_earth_frame_init`, then use
`mk_earth_to_enu` and `mk_earth_from_enu` to change between Earth-centered coordinates and metres east, north and
up from the origin. `mk_earth_geodesic` gives the shortest surface distance and the forward bearing at each
endpoint, clockwise from north. It returns −2 when Vincenty's inverse cannot supply a result.

`mk_utm_forward(lat, lon, 0, &grid)` selects the UTM zone, including the exceptions for Norway and Svalbard.
Keep the zone and hemisphere with the easting and northing. `mk_utm_inverse(grid, &lat, &lon)` uses both to
recover the geographic position. The centre-line scale is 0.9996. Grid differences therefore include projection
scale and meridian convergence. For physical displacements at a site, use the local east/north/up frame.

### Integer CAN signals

Start with a zero-initialized `mk_can_db`. Pass the DBC text to `mk_can_parse`, find a message with `mk_can_find`
using its arbitration ID and extended flag, and pass the payload and its actual byte count to `mk_can_decode`.
The result holds the exact raw bits, the scaled physical value and its range status. A parsed `[0|0]` gives
`MK_CAN_RANGE_UNKNOWN`. Intel signals
start at their least significant bit. Motorola signals start at their most significant bit and continue in the
next byte after bit zero. For a multiplexed message, the raw selector chooses the active branch.
`mk_can_encode` writes a physical value rounded to the nearest representable integer, with ties away from zero.
`mk_can_encode_raw` preserves all 64 bits even where a double cannot. Write the selector before encoding its
branch. For a whole message, `mk_can_decode_frame` marks active signals in table order. `mk_can_encode_frame`
resolves the selector and commits the payload once all active values fit. Release a parsed database with `mk_can_free`.

### Lossless compression

`mk_pack_bound(n, level)` gives the capacity to allocate for `mk_pack(src, n, dst, cap, level, width)`.
The encoder returns the number of bytes written. `MK_PACK_FAST` and `MK_PACK_FAST_OPTIMAL` write LZ4 frames
with a greedy or a shortest-path match parser. `MK_PACK_BALANCED` and `MK_PACK_ARCHIVE` write Zstandard frames
with lazy matching or a shortest-path search over candidate matches. Archive compares the actual encoded sizes
of alternative parses, including a bounded search that carries recent match distances. Ordinary frames recover the original bytes
in standard LZ4 or Zstandard readers. All four levels default to 4 MiB per independent frame
(`MK_PACK_BLOCK_BYTES`). Use width 0 for bytes, 4 or 8 for an array's element width.

`mk_unpack_size(src, cn)` gives the total original byte count. `mk_unpack(src, cn, dst, cap)` reads the
concatenated frames, verifies the available checksums and returns the number of bytes restored. These memory
calls return zero on failure and preserve the destination on refusal. A valid empty result also has size zero.
At a known frame boundary, `mk_unpack_frame(src, cn, dst, cap, &consumed, &written)` returns 1 for a verified
frame, including an empty frame, and reports the next offset and original size. Its two result pointers must be
distinct and disjoint from the data buffers. For stock-reader byte order, `mk_unpack_standard_frame` takes
the same arguments and skips every application record, including an array marker. For a modern LZ4
or Zstandard frame that needs a dictionary, use
`mk_unpack_frame_dict(src, cn, dst, cap, dict, dict_n, lz4_id, &consumed, &written)`. Supply raw LZ4 history
and its identifier, or a formatted Zstandard dictionary or raw Zstandard history of at least eight bytes.
If raw Zstandard history happens to begin with the formatted-dictionary magic, use
`mk_unpack_zstd_raw_dict(src, cn, dst, cap, dict, dict_n, &consumed, &written)` for an ID-free frame.

`mk_pack_blocks(src, n, dst, cap, level, width, block_bytes)` sets the maximum original bytes per independent
frame. Size its destination with `mk_pack_bound_blocks(n, level, block_bytes)`.
`mk_pack_locate(src, cn, original_byte_offset, &wire_offset, &original_start)` finds the frame containing
an original byte. It skips preceding frames with declared sizes without expanding them. Pass the returned wire
offset to `mk_unpack_frame` and subtract the original start to locate the byte within the restored frame.
For typed arrays,
`mk_pack_array` takes the same arguments as `mk_pack`. Its `mk_pack_array_blocks` form also takes
a frame length. At archive level these calls try grouping equal byte positions from
each 4- or 8-byte element, including the filter marker's cost when deciding whether to keep it. A partial last
element passes through intact. On a marked frame a stock Zstandard reader returns the grouped bytes, and
`mk_unpack` restores the caller's original order.

`mk_pack_stream(src, dst, level, width, block_bytes, filter)` and
`mk_unpack_stream(src, dst, max_stored_frame, max_original_frame)` work on open C `FILE *` streams one
frame at a time and report success with 1. Pass zero for `filter` to write ordinary interoperable frames.
For whole-file recovery, pass an empty seekable scratch file as the third argument to
`mk_pack_stream_staged` or `mk_unpack_stream_staged`. The other arguments match the stream calls.
Both finish checking the input in scratch before writing the destination. A failed destination write can be partial.
Choose the decode limits to bound the stored and restored size of one frame. An I/O error can leave a prefix
in the output stream.

`mk_zlib.h` reads and writes the zlib (RFC 1950), raw DEFLATE (RFC 1951) and gzip (RFC 1952) streams of zip, PNG,
gzip files and git, and computes their Adler-32 and CRC-32. Output goes to an `mk_zlib_out`: `mk_zlib_fixed(dst, cap)`
for a buffer of fixed size, or `{ .grow = mk_zlib_realloc }` (or a grow call of your own, which acts as realloc does,
with its `ctx`) for one that grows. The calls allocate nothing else. Each call appends after `out->len` and returns 0,
`MK_ZLIB_BAD` (not a valid stream, or longer than the limit) or `MK_ZLIB_ROOM` (no room, or the grow call refused).
`mk_zlib_inflate(&out, src, n, max, &used)`, `mk_zlib_inflate_raw` and `mk_zlib_gunzip` decode one stream at the start
of `src`, at most `max` bytes, and give its length in `used`. Pass NULL for `used` when the stream must fill all `n`
bytes. A zero byte follows the output, so a fixed output needs one byte more than the data. For a gzip file of
several members, call again at `used`. Checksums and trailers are verified; the header comment lists every refusal.
`mk_zlib_compress(&out, src, n, &work)`, `mk_zlib_deflate` and `mk_zlib_gzip` find matches through hash chains with
one step of lazy matching and send each block as stored, fixed or dynamic Huffman, whichever is shortest. `work` is
the caller's `mk_zlib_work` (about 350 KiB; one call at a time on each). `mk_zlib_store` writes stored blocks only.
`mk_zlib_bound(n)` is enough room for the output of any of them. A refused encoding leaves `out->len` where it was.
`mk_zlib_crc32(crc, p, n)` carries a CRC-32 on from `crc` (start with 0); `mk_zlib_adler32(p, n)` sums a whole buffer.

### Hashes, UTF-8 and base64

`mk_sha.h` gives SHA-256 and SHA-1 (FIPS 180-4): `mk_sha256_init(&c)`, `mk_sha256_update(&c, p, n)` as often as
needed, `mk_sha256_final(&c, digest)`, or `mk_sha256(p, n, digest)` for one buffer; `mk_sha1_*` alike with 20 bytes.
On x86-64 a processor with the SHA instructions runs them (`mk_sha_ni()` says whether it has them), others the portable
rounds; the digest is the same. `mk_sha256_init_portable` and `mk_sha1_init_portable` make a state that always takes
the portable rounds, and `MK_SHA_PORTABLE` defined before the include leaves the instructions out.

`mk_text.h` reads and writes UTF-8 one scalar value at a time: `mk_utf8_get(s, size, i, &c)` returns the bytes the
value at `s[i]` took, or 0 for anything RFC 3629 does not allow (overlong forms, surrogates, values past U+10FFFF, bad
or missing continuation bytes, `i` at the end). `mk_utf8_put(c, out)` writes 1-4 bytes, or none for a value that is
not a scalar value. `mk_base64_encode(src, n, dst)` writes `mk_base64_encoded_size(n)` padded characters;
`mk_base64_decode(src, n, dst, cap, &len)` returns 0 for strict padded base64 and -1 for anything else, line breaks
included. `mk_base64_char` and `mk_base64_digit` map one digit.

### Drawing 2-D paths

`mk_raster2.h` turns a path into the share of each pixel it covers. Build the path on a `{0}` `mk_r2_path` with
`mk_r2_move`, `mk_r2_line`, `mk_r2_quad`, `mk_r2_cubic` and `mk_r2_close` (its `fail` is set when an allocation failed)
and release it with `mk_r2_path_free`. `mk_r2_fill(p, m, rule, cw, ch, tol, &mask)` maps the path by the affine `m` onto
a `cw` by `ch` canvas, pixel (x, y) covering [x, x+1) x [y, y+1), and gives the coverage, 0 to 1, of the pixels in the
path's box clipped to the canvas, as floats at `mask.a[(y - y0) * stride + (x - x0)]`, by `MK_R2_NONZERO` or
`MK_R2_EVENODD`. Each line adds its exact signed area to the pixels it crosses, so a pixel that one edge crosses gets
its exact covered area; where several edges meet in one pixel their areas are summed, which can differ from the area of
their union. Curves become chords at most `tol` device pixels from the curve (Wang's bound on the chord count), up to 4096
chords a curve: a curve that needs more (a circle of radius over about 5e6 pixels at `tol` 0.1) can be drawn farther than `tol`.
`mk_r2_stroke(p, &style, tol, &out)` appends the outline of the stroke to `out` as closed polygons in the path's own
units, to be filled nonzero: miter joins with a miter limit, clipped miter, round and bevel joins; butt, round and
square caps; dashes with an offset. A subpath of one point gets a dot for round caps and a square for square caps.
For a stroke that keeps its width on screen, transform the path first. `mk_r2_mask_clip` multiplies a mask by another
on the same canvas, and `mk_r2_tight_bounds` gives the box of the curves themselves, not of their control points. The
calls return 0, or -1 when out of memory; release a mask with `mk_r2_mask_free`.

`mk_poly2_offset` is the other way to widen an outline: exact, on integer coordinates, for closed polygons such as
cutting paths, with unbounded miters. The stroker here works in floating point on open and closed curves and unions
its pieces by the coverage rule, which is all drawing needs.

## Known limits

- `mk_sha.h`'s SHA-1 has no collision detection: inputs built to collide hash as plain SHA-1 does. The SHA
  instructions are used on x86-64 only.
- `mk_text.h` reads and writes UTF-8 and base64 only: no normalization, no other encodings, no line breaking in
  base64.
- `mk_zlib.h` has one encoding level and no streaming: input and output are whole buffers in memory, and a
  stream's back-references reach only into output of the same call. Preset dictionaries are refused. Input of
  4 GiB less 2 bytes or more is sent as stored blocks. The gzip header it writes has no name and time 0.
- `mk_flatten` needs a connected, orientable triangle disk with one boundary. Cut edges use distinct indices on
  each side. It can correct inconsistent face winding. The returned signed areas follow the winding of the first
  face. The status distinguishes a hole, a handle, a closed surface and a nonmanifold edge or vertex.
  Curved patches can stretch, fold or overlap. A negative area ratio identifies a flipped triangle. Overlaps
  between distant triangles require a separate intersection check. The refinement minimizes a local objective
  for at most the requested number of updates. Lower total rigid distortion can increase the worst seam error. Automatic pins let the perimeter change during refinement,
  and explicit pins keep both prescribed positions. A collapsed planar edge has an undefined angle and is refused.
- `mk_mmeas_mass` assumes each shell is simple, with disjoint boundaries between shells. It checks edge
  winding, vertex fans and the alternating winding of nested shells. Detect intersections or geometric
  contacts separately. The overall winding may be reversed. Repeated moments leave their principal
  directions nonunique. Very small or large answers can exceed the representable range.
- `mk_mmeas_directed` and `mk_mmeas_symmetric` return `MK_MMEAS_LIMIT` when the subdivision budget or
  floating-point resolution prevents the requested bound. Thin triangles and surfaces that agree across
  different triangulations can need more subdivisions. `mk_mmeas_vertices` can also report this status
  if its nearest-point witness cannot be resolved. A vertex query whose coordinate reaches
  `1/DBL_EPSILON` in the target's scaled frame returns `MK_MMEAS_RANGE`. Each mesh count is limited
  to `INT_MAX/3` for indexing.
- `mk_mrepair` needs an orientable surface and a simple cap boundary. An isolated triangle cannot bound a solid.
  A warped loop uses a cubic-time, quadratic-storage disk triangulation in its given order. Equal area choices are
  deterministic. The crossing stage checks the assembled surface. The default limit of 256 vertices per loop is MADE UP.
- Mesh repair uses exact signs within the existing predicates’ exponent and integer-width ranges. Every nonzero
  coordinate used in a cap or crossing test must have magnitude from 2^-480 through 2^500. The three axis widths of
  the lifted determinant, including guard bits, must fit 1,536 bits and the long-double exponent range.
  Unsupported coordinates return `MK_MREPAIR_RANGE`. Bad arguments return `MK_MREPAIR_INVALID` and allocation
  failure returns `MK_MREPAIR_MEMORY`. An inconsistent surface, unfillable rim or unresolved crossing returns
  `MK_MREPAIR_TOPOLOGY`, `MK_MREPAIR_HOLE` or `MK_MREPAIR_CROSSING`, respectively.
  A field grid or exact arrangement that exceeds its work budget
  can also be refused. The default budget of 1,000,000 nodes and the automatic long-axis resolution of 16 cells
  are MADE UP. A caller can set `field_h` and `max_nodes`. Field reconstruction can change details and topology
  below the grid spacing. Its distance report samples vertices and may miss a larger deviation between them.
- `mk_remesh` accepts consistently wound triangle manifolds. Every vertex must have one connected fan.
  Sharp polylines and rims can retain edges below the target length. The number of cycles bounds refinement
  to one generation of splits per cycle. The target is a sizing request. Distance to the original surface
  between output vertices depends on the local curvature and triangulation. A cycle whose final surface
  crosses or becomes singular can return the preceding surface with `report.stopped` set to one. The
  self-crossing test counts strict penetrations between vertex-disjoint faces. Coplanar overlaps and
  tangential contacts lie outside this test. Coordinates and lengths must survive a common power-of-two
  rescaling, and triangle normals must be representable in that scale. A cycle refuses a surface spanning
  2^32 or more of its mean edges along an axis (the decimator's grid), as distant pieces can.
- `mk_nfp_build` and `mk_nfp_inner` require the corners of the filled input and the endpoints of the constructed
  translation edges to lie on the signed 64-bit grid. Intersections of translation edges can fall between grid
  points. A query numerator or denominator can have up to 500 bits. An empty part's unbounded inner map is refused.
  Each convex outline stays whole. A concave outline or one with holes uses a constrained triangulation.
  For S edges across all pairs of convex pieces, the intersection search can take O(S²) and the workspace grows
  with the number of cuts on those edges. Many concavities on both parts can make construction expensive.
- `mk_fpack.h` requires IEEE binary32/binary64 arithmetic with gradual underflow. Every active axis
  has at least one sample. The relative grid uses the smallest finite nonzero magnitude in the block,
  so a single small value can reduce compression. Whole-array decoding stages one sample per value
  before writing the destination. Single-block decoding needs at most 256 staged words. Block headers,
  offsets and checksums can make small or noisy arrays larger than their input. The checksum detects
  corruption. It provides no authentication.
- An exact LOD level preserves the precision passed to the writer. Use binary64 for double-precision sources whose
  low bits matter. Bounded rounding can change a crossing or close a narrow gap. A box that needs more than 32 bits
  on an axis can require exact storage. Indexed level zero carries coordinates and triangles. Display consumers that
  use cluster bounds or octahedral normals can select a clustered level. Check the mode before using the mapped arrays.
- `mk_locate2` decides boundary signs exactly for its accepted binary64 inputs. The occupied binary places from
  the lowest set bit to the highest set bit across the inputs must span at most 189 bits with the supplied integer
  workspace. Units can be scaled by powers of two. Displayed coordinates are double approximations and distinct
  exact witnesses may round to one displayed pair. A display overflow, invalid input or insufficient memory returns
  -1 and preserves the previous result. The candidate search takes O(k³) time. Explicitly listing all minimum
  quorums can produce binomial(k,f) lists.
- `mk_fatigue` estimates elastic stress-life fatigue. Select an S–N curve for the material, condition and stress
  component. Miner adds damage linearly and omits load-sequence effects. The empirical steel size fit covers
  rotating round members 2.79–254 mm in diameter. The temperature fit covers 70–1000 °F. Elastic SWT assigns
  zero tensile-opening damage when the maximum stress is nonpositive. A spectrum with a knee, a mean correction,
  or a non-Gaussian history needs another assessment. Widely separated spectral bands can disappear on rounding
  the four input moments. Weld stresses use an ideal rectangular throat with elastic nominal tractions. Apply the
  geometry, inspection, thickness, stress-component and design-factor rules for the selected detail. Local notch
  stresses, nonproportional loading and weld-group load sharing require separate analysis.
- `mk_frame.h` uses straight, prismatic members, small rotations and elastic material. The P-delta and
  buckling analyses use the mean axial force on each member. Split a member where its axial force varies.
  For a box, the area and bending moments of area include the full wall. The torsion constant and shear
  areas assume a sharp-cornered, single-cell thin wall. Section stresses omit local weld and warping stresses.
  Static solves need positive stiffness on the free coordinates. A fully disconnected joint rotation is
  omitted. The unobservable spin of a partial hinge is set to zero in the nodal rotation.
  Triplet assembly uses 32-bit sparse indices. The direct solve stores the occupied lower band.
  Mode extraction uses dense symmetric work on the free coordinates and has the kit solver's 46,340-coordinate
  limit and quadratic storage. A missing positive buckling factor, singular constrained pencil, or P-delta
  iteration that fails to converge gives -1.
- Control transfer functions are proper, real and single-input/single-output. State-space conversions can retain
  common factors and high-order polynomial coefficients can be ill-conditioned. A finite positive frequency grid
  bounds each margin search. It must resolve resonances, turns and crossings. An infinite margin here means that
  crossing was absent from the supplied band. Tangencies between grid points can be missed. Use a stability
  test on the closed loop to interpret margins for an unstable open loop. Discrete transport is in whole samples.
  ZOH embeds the effect of a fractional continuous delay exactly for held inputs. For Tustin with a fractional
  continuous delay, approximate it first with Padé. Padé accuracy falls as frequency times delay increases.
- The Kalman equations use independent process and measurement errors, a positive-definite innovation covariance,
  and a detectable model for a stabilizing steady gain. ARX needs full-rank data and more usable samples than
  coefficients (at most 64). The delayed step fit is a local fit and needs data that resolve a transition.
- `mk_flow` uses local, fixed pipe density and viscosity. The laminar 64/Re law assumes a round tube. Compressible
  pipes with appreciable density variation need spatial sections and updated properties. Pump curves require strictly
  falling rise and continue the nearest end segment outside the supplied points. Check whether a predicted operating
  point lies inside measured data. Each gas restriction assumes an ideal gas with a common stagnation temperature
  in either direction. A caller-chosen low-drop band joins either square-root law to rest with an odd cubic matching
  the outer value and slope. Give `linear_drop` in Pa for liquids or `linear_fraction` as a fraction of upstream
  pressure below the critical drop for gases. Liquid vapor onset uses the measured incipient ratio
  `(p_up-p_down)/(p_up-p_vapor)` at this opening in each direction (`onset_pn`, `onset_np`).
  Catalog pressure-recovery factors describe fully choked liquid flow. Beyond onset the output rate continues the
  single-phase law. Transients use lumped acoustic storage and inertia. Refine the sections and the time step to resolve a pressure wave.
- The rate converter zero-extends both ends. With q = max(L,M) after reduction and q > 1, its
  Kaiser lowpass has 64q + 1 taps, shape 8.6 and cutoff 0.45/q cycles per upsampled sample.
  The preset and its design targets are engineering choices (MADE UP). The targets are
  0.002 dB peak-to-peak ripple through 0.8 times the lower Nyquist frequency and
  75 dB rejection from that Nyquist frequency upwards. Across seven rate pairs, measurements on
  FFT grids of 8,192 to 524,288 points plus both exact band edges gave at most 0.000656 dB ripple
  and at least 87.30 dB rejection. Equal rates copy the input exactly.
- FFT quadrature treats the ends as adjacent. FIR quadrature uses zero extension, with an edge
  region of half the tap span. Phase rate aliases above a half turn per sample and is undefined at
  a zero amplitude. Forward-backward filtering squares the single-pass magnitude response and uses
  the whole record. The end-state solve uses O(n d + d²) space for d filter states.
- Order tracking needs a continuous increasing shaft angle, valid event times and a signal already
  band-limited for both grids. Two pulses or a three-pulse fit that predicts reversal use constant
  speed in that interval. Pulse loss and direction changes require separate information.
- H2 returns complex NaN at zero cross-power. Classical and overlapping Allan estimates share
  nearly the same slope for white and flicker phase noise. The modified estimate can separate them.
  Finite bandwidth, drift and mixtures affect slopes. Term counts from overlapping samples do
  not give independent degrees of freedom.
- Earth distances use Vincenty's inverse. Exact antipodes and some nearly antipodal pairs return −2 with the
  previous result intact. At a pole ECEF alone cannot determine longitude. The inverse uses zero there and chooses
  the northern normal when two ellipsoid normals are equally near.
- UTM covers latitudes from −80° through +84°. An explicit zone accepts positions within 6° of its central
  meridian. Both spellings of the antimeridian select zone 1 when the zone is automatic.
- CAN supports integer fields of 1–64 bits in payloads up to 64 bytes, one raw selector per message and one
  selector value per branch. Floating signals and extended multiplexing are outside this format. The pseudo
  message 3221225472 (VECTOR__INDEPENDENT_SIG_MSG) is skipped with its signals. The caller
  selects data frames before decoding. The header documentation gives ownership and numeric-locale requirements.
- Ring ports use one TEM mode in a homogeneous nonmagnetic two-conductor section. The conductor seeds must be
  distinct and the return must enclose the signal on the selected plane. Ports driven together share an axis and
  occupy different planes. Section bounds cover its polygon drawing. Staircase, axial dispersion, fitted pole band,
  and loss errors require separate mesh and band checks. The inner surface law requires thick, locally planar good
  conductors. A split shield requires compatible magnetic media and disjoint active material loads at its edges.
  A braid's axial law includes wire diffusion and electrically small apertures. Transverse weave properties are
  supplied separately. Wire contact resistance, interweave inductance and capacitive aperture transfer require
  additional material data. The decay test measures the ordinary grid fields. Stored material and sheet energy
  and the second interface field trace need separate checks.
- `mk_fdtd_auto` draws sloping and curved surfaces as staircases and bounds each shape by its box when it picks cell
  widths for the wavelength. `phase_error` bounds the phase of a wave in a uniform medium; it does not qualify a device:
  refine until the answer settles. A dielectric's edge on a conductor leaves an error of first order in the cell (a bar
  on a board of permittivity 4: 0.8, 0.4 and 0.2 % at 2, 4 and 8 cells across it). A round conductor's error is of first
  order in the cell and scatters with how its facets meet the grid: over six coaxial lines of 4 to 48 sides and 13, 26
  and 52 cells in the gap the impedance was off by 1.8, 0.9 and 0.4 % rms, and a finer grid was not always nearer.
  Explicit perfect conductors have zero surface resistance. The shares of a part that may be thinner than a cell (a twentieth) and the
  points its surface gets (1000) are MADE UP, and a feature smaller than them can be missed inside a part that holds
  cells. Two conductors nearer than a millionth of the scene count as touching. A gap narrower than a cell may close on
  the grid; `parts` gives the gaps. Its field energy leaves out what dispersive media and absorbing layers store. The
  open faces' margin assumes the decay of waves at `fmin`, not of a near field. A sheet is a perfect conductor on a plane
  of constant z.
- `mk_mqs` leaves out the displacement current, so its error grows as (2 pi r / wavelength)^2 over a distance r: 0.1 %
  at 1/200 of a wavelength. Wires are thin against their length and spacing: a ring of 200 pieces was 9.3e-5 off
  mu0 R (ln(8R/r) - 2). Near m = 1 `mk_ellipke`'s E loses digits as K/E grows, and `mk_mqs_coax_mutual` loses them as
  1/k^3 for small or distant rings.
- `mk_xsec` is static: no skin effect, no internal inductance, no loss and no dispersion. Its L is that of currents on
  the surfaces, the limit at high frequency. Bodies are straight, without twist.
- `mk_xsec`'s bounds are for the polygons given. A circle drawn with its n corners on it is too small: two wires in a
  round shield were 2.1e-3 off the circles' impedance as 24-gons, 5.6e-4 with 48 corners, 1.5e-4 with 96. Corners moved
  out until the area is the circle's, by sqrt(t / sin t) with t = 2 pi / n, leave little of that: 2.7e-4, 3.4e-5 and
  4.6e-6.
- A conductor has an inside: a strip of no thickness has to be given one. Two nets nearer than `snap` (1e-7 of the
  drawing) touch, and a layer thinner than that is refused as empty. Contours that cross are refused, whatever their
  priorities. `snap` moves points, so the bounds are the moved points': a body whose points it moves by more than `tol`
  of its smallest loop's size (a wire's radius, a strip's thickness) is refused with `MK_XSEC_SNAP`. A wire under about
  1e-5 of the drawing with 48 corners needs a smaller `snap`, and under about 1e-6 of it the solver may end at
  `max_nodes` with wide bounds.
- `mk_xsec` can end with `MK_XSEC_WIDE` where permittivities differ by over about 1e8 times. Its bounds hold all the same.
  A medium that the flux goes round may be as poor as it likes (1e-20 tried).
- `mk_xsec`'s `tol` is for every quadratic form of the matrix, so the worst combination of the nets sets the work: 4, 8
  and 12 bare wires in air took 0.4, 1.7 and 4.7 s at 0.1 %. Leave out what a shield hides. `MK_XSEC_WIDE` says that
  `max_nodes` ended it; the bounds hold all the same. The width falls as one over the nodes: a `tol` of 1e-6 would need
  about 1e7 of them.
- Mesh assembly uses piecewise-linear elements. Surface diffusion tensors use the local tangent frame.
  An obtuse triangle can give a negative edge weight, and an absolute surface reversal needs reference normals to detect.
- SBDF assumes a fixed step. Its explicit reaction can limit that step even with an accurate implicit solve.
- ETDRK4 requires a periodic grid and a fixed, Fourier-diagonal linear term. A changed step or symbol needs a new plan.
- `mk_speig` tests the true pair residual divided by `(||L||inf + |lambda| ||M||inf) ||x||2`. A zero stiffness gives
  zero residual. This backward-error tolerance can be much larger than the relative accuracy of a small positive value.
  Materially indefinite mass is invalid. The iterative call checks the mass on the trial space. A complete trial space
  uses dense Cholesky and the dense symmetric solver. The projected dimension is at most 46340. Extreme matrix scales
  can exceed the range of double products. A small spectral gap can require many block updates.
- `mk_turing_scan` searches a caller-specified finite interval. It refines detected extrema and crossings, including the
  determinant vertex for two species. Narrow peaks, gaps and neutral tangencies in general systems can require finer
  sampling. Bands meeting the search endpoints are clipped there. `mk_turing_spectrum` evaluates every supplied
  discrete mode. Each growth-rate evaluation costs O(n³) for n species.
- `mk_onset` sees only the score. A cough, a laugh or a door that holds it for `min_on` is an onset; a soft start under
  `on` is reported late by the score's rise; speech within `min_off` of other speech is never an onset, whoever speaks.
  Its MADE UP defaults have been run on synthetic audio only, not on recorded speech. An energy floor started below the
  real background reads that background as speech until the floor has risen to it.

- `mk_minmax.h` orders -0 below +0 on every machine. A NaN goes to the linked C library's function. glibc 2.44 orders zeros the
  same way; an older glibc or another C library may not, so only a zero's sign can differ from its own `fmax` and `fmin`.
- No sparse direct solver. The triangular solves of IC(0) and of `mk_ilu` are serial: a level of them (rows that do not
  depend on each other) held 13 to 300 rows on the systems measured, a microsecond of work or less, under one thread
  barrier.
- `mk_ilu` factors without pivoting. A matrix that needs row exchanges, such as one with zero diagonal entries that
  elimination does not fill, gets a factor that cannot serve: on two Harwell-Boeing matrices of that kind (gre_1107,
  west0479) every ILU(0) and ILU(1) factor, at each shift the rule tries, made |M^-1 A 1| 4e9 to 1e252 (1 for M = A),
  and no ILU(k) or ILUT factor brought GMRES or BiCGSTAB to 1e-8. The pivot rule's shifts keep the factor finite, not
  useful.
- The pivot rule's first stage is IC(0)'s sign rule with tiny pivots added: a pivot without its diagonal entry's sign,
  or within 1e-10 of its row's largest entry, is a breakdown, and the factor is made again with a shift, up to 0.256 of
  each row's largest entry, where IC(0) shifts by a share of a_ii and takes any positive pivot: a symmetric
  positive-definite matrix gets IC(0)'s shift and pivots only when each row's largest entry is its diagonal entry and no
  pivot falls within 1e-10 of it (Kershaw's matrix in other units, D K D with D = diag(8, 1, 1, 1), takes 0.064 against
  IC(0)'s 0.256). A symmetric positive-definite matrix whose factor needs more is factored in the second stage (only
  zero and tiny pivots refused), and that factor is indefinite: CG with it stops at once (-1) and GMRES converges slowly
  or not at all. A stiffness matrix of a soft body (66,000 unknowns) was such a case in its own order; in reverse
  Cuthill-McKee's order the first stage served at 0.256 and higher levels needed less (ILU(2) 0.001). Try `MK_ILU_RCM`
  and a higher level before giving up on a mesh's matrix.
- The two stages and their shifts can cost up to 12 factorizations: ILU(k) makes its pattern once and its values up to
  12 times, ILUT makes both each time.
- ILU(k)'s fill grows quickly with k on 3-D meshes (the soft body: 1.8, 3.1 and 4.8 times A's entries at k 1, 2 and 3;
  a 5-point grid 1.4 and 1.8) and ILUT's with its fill and droptol; neither is known before the factor is built.
- ILUT's dual threshold is relative to each row's own largest entry: a row scaled changes nothing, but a matrix whose
  columns differ by orders of magnitude within a row still drops by those magnitudes.
- The scale for a matrix past the doubles' range is one power of two for all of A: rows whose own scales lie more than
  the range apart (one near 2^1023, another under 2^-1023) are not brought into it together.
- ILUT's fill is a count of entries a row of L and of U, as in Saad's ILUT: rows longer than it keep fewer than A's
  own. On a 3-D elastic body (about 38 entries a row) fill 10 did not bring GMRES to 1e-8 in 2000 products, and fill 30
  (droptol 1e-3, reverse Cuthill-McKee) did in 81, at 1.5 times A's entries; raise fill to about a row's length for
  such meshes. The defaults (droptol 1e-3, fill 10) were the lighter of two settings measured and the faster in setup
  plus solve on the larger matrices; a heavier factor (1e-5, 24) took 2-4 times fewer products and pays when one factor
  serves many right-hand sides.
- `mk_gmres` takes only mk_sparse.h's preconditioners; GMRES with `mk_ilu` is `mk_gmres_op` with a product callback, as
  in the example above (it gives `mk_gmres`'s products bit for bit: both compute each row in its column order).
- `mk_gmres_op` forms b - A x after every cycle and returns 0 only on it: one product a cycle more than the
  recurrence alone, and `rep.res` is that true residual.
- `mk_amg` is built for symmetric positive-definite systems (elastic bodies, diffusion). R = P^T and a Chebyshev
  smoother on a real interval serve mildly nonsymmetric ones (upwind convection-diffusion on 128^2: GMRES(50) with the
  V-cycle in 14, 17 and 27 iterations at convection 0.1, 0.3 and 0.5 per unit diffusion), but strong convection can
  leave it useless: at 1.0 on a three-level hierarchy GMRES stalls at a relative residual of 0.12.
- The smoother's interval rests on a power-iteration estimate of the largest eigenvalue of D^-1 A: 30 iterations from
  the kit's start reached 0.98-0.995 of it on Laplacians and elastic bodies; `boost` (1.1) covers the shortfall. With
  15 iterations an elastic body's estimate fell to 0.90, near the 0.866 at which a degree-2 smoother amplifies the top
  modes. The estimate can also end above the largest eigenvalue when the diagonal varies (1.4 % for [[1, 0.1],
  [0.1, 100.75]]), or far under it when the top mode is faint in the start (1.53 for 1.99 at 30 iterations on a
  crafted 2000-unknown matrix): set `power_its` higher, `boost` larger, or `lmax` after `mk_cheb_init` (a Gershgorin
  bound of D^-1 A, say) when that matters.
- The coarsest level's dense factor (`dense_max`, 12,000 unknowns by default, 1.2 GB) is mk_linalg.h's serial Cholesky
  or LU: O(n^3) on one thread. A level stalls there only when its aggregation stops coarsening. A symmetric coarsest
  level is factored unshifted first, and again from a shift of 1e-6 up when a pivot falls under 1e-10 of its largest
  diagonal entry, so a singular one (a Neumann problem's) is factored twice. A nonsymmetric one starts at 1e-6, since a
  singular level can pass LU's own pivot test unshifted; there the shift can still cost iterations on a high-contrast
  level.
- Every matrix of a hierarchy has int row pointers: at most INT_MAX entries each (refused past it).
- On a singular operator with b outside its range GMRES's least-squares steps can grow in the null directions; when a
  cycle raises |b - A x|, x goes back to that cycle's start and the call returns 1. A column of A M v under 1e-14 of
  its own size ends a cycle, so on a nearly singular A the result can stop short of the least residual.
- A first-level node with no strong neighbour (a held unknown kept as an identity row, a decoupled one) and a node with
  no unknowns are in no aggregate: only the smoother reaches them. On coarser levels such a node, a piece the rest does
  not reach, keeps an aggregate of its own.
- `mk_bdf_step` is one step without error control: the caller chooses h.
- `mk_bdf` solves its Newton systems densely: n^2 doubles for each of the Jacobian and the iteration matrix, and
  n^3 / 3 operations for each LU (one when the step or the order changes). There is no banded or sparse Jacobian, no
  matrix-free Krylov solve and no M y' = f (DAE) form.
- It integrates forward only, and has no event location; `mk_bdf_dense` over the last step with `mk_root_brent` finds a
  crossing (the step is the one `mk_bdf_run` with t1 just past the integrator takes).
- The BDFs of orders 3 to 5 are not A-stable (stability angles 86, 73 and 51 degrees; the NDFs' 80, 66 and 51), so a
  lightly damped stiff oscillation can take steps shorter than its accuracy needs; `maxorder` 2 then helps.
- The step's floor is 16 ulps of t: Van der Pol's equation at mu 1e6 (eps 1e-12 in its scaled form, from (2, 0) to t 2)
  returns -1 at rtol 1e-13, whose jump would need shorter steps; at rtol 1e-3 to 1e-12 it returns 0 (the period within
  6e-8 of the asymptotic value at 1e-8).
- On a large clock f sees each time to half an ulp of t (t 1.7e9 s: 2^-23 s), and no step is shorter than 16 ulps of t:
  a problem whose fast phase needs steps under that fails with -1 (on a clock at 1.7e9 s five of the seven stiff
  test-set problems at every tolerance from 1e-4 to 1e-10, the other two at the tighter ones; integrate in elapsed time
  from t0 0 instead).
- An invariant whose terms are small beside the rounding of other terms keeps the rounding each step adds (the
  differences, rescaled when the step grows, carry it): E5's y2 - y3 - y4 = 0 leaves 2.4 to 2.9 correct digits in y2
  and y3 (about 9e-23) at 1e13 for rtol 1e-4 to 1e-10. The step's growth is held to rho^k <= 32 for this reason
  (tenfold growth at order 5 left none).
- The iteration matrix M is factored in error-weighted variables, D^-1 M D with D_i = atol_i + rtol |y_i|; where `mk_lu`
  refuses a pivot under 1e-13 of that matrix's largest entry, the factoring is tried again with its rows and columns
  scaled by powers of two, and if that fails too, the step falls by 0.3 and the run goes on. (Factored
  as it stands, M at Van der Pol's mu 1e6 had pivots 3e-19 of its largest entry with a determinant near 1, and the run
  stopped at rtol 1e-4 and 1e-7.)
- At a tolerance near the rounding of f (eps |J| |y| per unit time, against rtol |y|), the error estimate stands on
  that rounding and the steps shrink: of 300 random symmetric stiff linear systems (eigenvalues -1e6 to -1e-2, n 2
  to 12) at rtol 1e-10, three took 2,700 to 5,300 steps against a few hundred, ending 0.02 to 0.3 rtol off. None
  failed; at rtol 1e-4 to 1e-10 their end errors were at most 0.8, 1.6, 2.7 and 7.4 rtol.
- The defaults' tolerances are MADE UP; atol is in y's units and belongs to the problem (`atolv` for components of
  different sizes).
- atol_i 0 is relative error alone: a component at 0 that f moves at the start gives the first step no scale (-1 before
  it), and near 0 the steps shrink with |y_i|; give such a component a positive atol_i.
- `mk_winding_number` costs O(triangles) per point, and so does each node of an odd row in `mk_sdf_mesh`. A triangle of
  zero area adds 0 (outside the range where every coordinate is 0 or of magnitude 2^-480 to 2^500, a triangle whose
  products of coordinates underflow may be taken as flat).
  For each triangle it scales its vertex-to-point vectors by a power of two before forming the solid-angle products
  when their largest component magnitude is above 2^300 or below 2^-300.
- `mk_wind_at`'s bound is the worst case over a node's area, so it lies 300 to 700 times above the largest error met at
  beta 2 on the tests' closed and open meshes (6,000 times on a random soup) and about 1,000 times at beta 8;
  `mk_wind_inside` therefore walks at beta 3 first. Near a half level of an open mesh it doubles beta, and in a dense
  soup of triangles it needs beta 6 to 12 or the exact sum: there it costs about as much as `mk_winding_number` (1.04
  times on 50,000 random triangles).
- In a soup of triangles that overlap everywhere few nodes are far: beta 2 was only 23 times faster than the exact sum
  on 50,000 random triangles, against 150 to 10,000 times on closed and open meshes of 40,000 to 750,000 faces.
- `mk_wind` keeps 24 doubles a node; the traceless parts would fit in 20. Triangle meshes only: point clouds (the
  method's other half, an area and a normal a point) are not built. `mk_wind_build` is serial, at a twelfth to a
  twentieth of `mk_bvh_build`'s time.
- `mk_wind`'s moments grow as the fourth power of a node's size and its terms as the third power of the distance, so a
  mesh under 2^-200 across is taken scaled (Conventions): unscaled, a square 2^-270 across would get a bound of 0 under
  an error of 1.2e-3 and a cube 2^-370 across would read outside at every inside point. Within one mesh a node of radius
  under 2^-240 (in the scaled mesh) is never expanded, its triangles summed exactly, so the bound holds for a small part
  beside a large one (a cube 2^-300 across beside a unit cube: the error at most 4.4e-16 at 1,728 points round it). The
  exact terms scale their three displacement vectors together before taking their solid angle, as `mk_winding_number`
  does.
- `mk_gauss_legendre` is O(n^2): n 65536 takes about 23 s.
- `mk_dopri` and `mk_ode23s` stop with -1 when the step falls below 1e-14 of the span, so a fast start on a long span
  needs a call of its own. `hmax` is met to within half an ulp of t.
- `mk_lu` refuses a pivot at or below 1e-13 of the matrix's largest entry in magnitude, which turns away `mk_ode23s`
  steps past about 1e10 on Robertson's problem. `mk_solve3` takes a tiny nonzero pivot: a matrix singular to rounding
  can give 0 and a huge x. A zero or NaN pivot or a non-finite answer gives -1.
- `mk_tridiag_lu` does not pivot, as `mk_tridiag` does not: both refuse a pivot that is NaN or at most 2^-52 of its
  row's absolute sum in magnitude, and a larger pivot can still give an inaccurate answer (use `mk_lu` for a system
  that needs pivoting). There is no periodic (cyclic) tridiagonal form, and the tridiagonal calls are serial.
- `mk_cg` and `mk_bicgstab` return 1 when a restart does not lower the true residual, so a tol at the attainable
  accuracy can end with 1. On -1, `relres` is the iteration's last. They work in units of b's largest entry, or of the
  first residual's when that is over 2^256 times b's (a first x far from the answer); with b = 0 the units stay 1, so a
  first x whose residual's square passes the range there is not rescaled. With MK_PC_MEANFREE, relres is the true
  residual's, mean included: a b with a mean (no solution) ends with 1, not 0.
- An infinite value makes `mk_welford`'s mean NaN from the next value on.
- `mk_tri_rule` past degree 5 and `mk_tet_rule` past degree 3 return 0 points.
- `mk_hexq` has rules to degree 21; past that a product of `mk_gauss_legendre`'s points serves. A symmetric rule of
  degree p is exact for total degree p, a product of n points a direction for degree 2n - 1 in each variable: for
  integrands that are products of one-variable factors, as the shape functions of a hexahedral element are, the products
  need fewer points (a mass entry N_0 N_6 det J on a trilinear hexahedron: exact with 3^3 = 27 points, with the
  symmetric rules from degree 9, 58 points; on a parallelepiped 2^3 against degree 7's 34). A product of the same degree
  is exact for many more polynomials too, so on most integrands it is closer; the symmetric rules save points, not
  error. How many was measured on random smooth integrands (exponentials, waves, Gaussians, 1 / (1 + c n.x)), degree 9
  to 21: for a rule's error a product needed 1.2 to 2.5 times its points on the cube, and 0.9 to 1.6 times on trilinear
  hexahedra with their corners moved by up to 0.15 of an edge: there the products can be as good or better per point. On
  integrands with a kink or a jump inside the cell the products are better: 0.3 to 0.7 times the points on the cube for
  the same error, 0.4 to 0.8 on the hexahedra. Errors fall with degree but not at every step on one element. Every rule
  but the centre integrates a trilinear hexahedron's volume exactly.
- `mk_hex_map` takes trilinear (8-node) hexahedra only and gives places and weights, not the Jacobian's inverse for
  gradients. `mk_hex_rule` rebuilds a rule from its orbits at each call (about 12,000 comparisons for 495 points): call
  it once and keep the points.
- `mk_hex_map` checks det J at the points it is given, not over the whole cell. A trilinear map's det J is a polynomial
  of degree 2 in each variable, so a cell can fold between a rule's points: x = r, y = s, z = t (1 - (65537/262144)(1 + r)
  (1 + s)) has det J = 1 - (65537/262144)(1 + r)(1 + s), -1/65536 at its corners r = s = 1, and all 11 rules return 0 on it
  (their least det J 5.5e-5); its corners given as points return -1. No simple exact whole-cell test exists: det J's 27
  Bernstein coefficients on the cube prove a cell valid when all are positive, and a corner's (det J there) proves it
  invalid when not positive, but between those only subdivision decides. To check the whole cell, map the 8 corners too
  (a sure inversion there returns -1) or test det J's Bernstein coefficients.
- In mk_sdf.h a box one node thick gets no sweeps (its far nodes keep an upper bound). A crossing on a shared face
  diagonal counts once even where the row's offset rounds onto the edge: on a cube of half-width 2^40 h, all 125 inside
  nodes of a 5 x 5 x 5 test box have the inside sign.
- `mk_sdf_vox_box` gives the inside only: no distances, so no sampling, and `MK_SDF_FILL` is refused as in
  `mk_sdf_mesh_box`. It holds 5 bytes a node during the call (a float a node for the near nodes' distances, a byte a
  node for the result) and 1 after. A row odd on every ray still costs O(triangles) a node, as in `mk_sdf_mesh`. Its
  inside is `mk_sdf_mesh_box`'s distance below 0 at every node for h at least 2^-140 (about 7e-43). At a smaller h a
  node nearer the mesh than 2^-150 but farther than 1e-3 h has a float distance of zero there (-0 inside, not below 0)
  and its ray's sign here: 1 inside (a cube 4 h across at h 2^-141, nodes 1.1e-3 h inside its faces: 37 of 1,029 nodes
  differ, each -0 there and the cube's inside here; none at 2^-140). Past 2^49 h from 0 (any coordinate of the mesh or
  the box) a node more than two cells off the mesh can have a computed distance of zero there, -0 inside, and 1 here,
  and the counts can differ; up to 2^49 h the near nodes' distances are taken out to 2^-48 of the largest coordinate,
  so they agree (a sphere of 36 faces about 2^48.5 h from 0: every node; patched sweeps at 2^46 to 2^52 h: 0 of about
  42 million nodes differ).
- `mk_sepvol` cannot clear parts that cross with no vertex inside each other; it keeps them whole and says so
  (`MK_SEPVOL_STILL_CROSSES`, `MK_SEPVOL_CRUSHED`). It does not undo a part that crosses itself.
- In held mode a thin partner through a coarse mesh can stall `mk_sepvol`: the slot it cuts needs folds over 90
  degrees, which the fold guard refuses, so vertices stay inside (`MK_SEPVOL_STILL_INSIDE`; a muscle against a membrane
  kept 37 % of them) and the moved mesh can lose a fifth of its volume. `mk_sepvol_restore` gives volume back only where
  there is room.
- `mk_overlap_volume` can lose crossings on meshes spanning about 1e308.
- `mk_decimate` takes time quadratic in a vertex's valence.
- `mk_graft_stitch`: a rim vertex welded to one of S's vertices can move past `snap` by up to 1 % of an S rim edge.
  Where S's rim turns sharply by a patch rim vertex, the patch's fans can fold through S's rim triangles, and the stitch
  refuses with 5.
- `mk_mtet` keeps no solid or gap thinner than 2 h: a sheet that thin falls apart into pieces.
- `mk_refit` keeps a part thinner than 2 h only by adding to it, so a thin part can end with more volume than its source.
  A closed piece thinner than `thin` gets balls of 1.25 h in its thin places and comes out 1.8 to 2.5 h thick there
  (t_refit's rods, rings and plates); a neck shorter than about h between two thicker places can keep 1.4 h. Where the
  room takes no ball of 0.75 h the place is left as the source has it. An open piece comes back as a slab max(shell,
  shell_h h) thick on each side. Thin places are looked for every h / 2, so one much smaller than that can be missed.
- `mk_refit`'s second call gives the first one's bytes when `h` is given, `edge` is 0, the target volume is reached, a
  piece of the result is under `thin` + 2 h, the result is clear by max(`gap`, `gap_ok`) (with `snap` 0 and `gap_h` under about 0.3 it
  can come out nearer, down to `gap_ok`) and the first call settled within its 8 repeats (1 of 500 random parts in random
  rooms did not); a target edge or an unreached volume builds again each time. `legacy_shell` 1 moves the
  whole surface of a closed piece under `thin` out by h at every call, as 1.29.0 and before did.
- `mk_refit` with `h` 0 takes the spacing from the mesh it is given. A thin part that was thickened has more surface, so a
  second call takes a coarser spacing and can thicken it again (a plate 0.05 thick at a budget of 2000 nodes: volume 232,
  then 325). Give a result back with `h` set to the first report's `h`.
- `mk_refit`'s sign: under `MK_REFIT_PARITY` two pieces that overlap read hollow where they overlap (filled again when
  the hollow is closed off and voids are dropped); under `MK_REFIT_UNION` a cavity a piece encloses reads solid; a piece
  that folds through itself reads hollow where it covers a region twice under both.
- `mk_refit` builds the clearance into the field and only then checks it: a result still in contact after `tries`
  builds is returned with `MK_REFIT_CONTACT`. Its time goes mostly to `mk_decimate`, which is single-threaded, and to
  the tiles the band touches, not to the part's area alone.
- `mk_refit` refuses (-1) a lattice too fine for the part: over 2^20 tiles along an axis, or a node past 2^52 h from 0
  (past 2^53 nodes coincide in a double). Well before that the result's vertices lose their fractions of h: a box at
  1e10 h from 0 came back open (`MK_REFIT_BAD`), at 1e9 h clean.
- `mk_refit_check` counts no vertex inside an open mesh, and a closed mesh flagged open is read that way: a part lying
  inside it passes if it crosses none of its faces and keeps the gap. Whether a mesh is closed is the caller's flag.
- `mk_refit`'s target edge only coarsens what the build gives, so it is met only where the clearance allows: the
  decimated surface may come nearer a neighbour by up to its distance bound (the faces across a dent a neighbour made,
  its simplified crease), so a part cut by its neighbours is decimated at no more than `edge_margin` of the build's gap
  over `gap_ok`, and on a surface of radius R an edge there is at most about sqrt(8 R dist). On parts cut by their
  neighbours the result's equivalent edge came out at 0.2 to 0.9 of the target (`edge_out` / `edge`; about 0.4 the
  median on anatomical parts among their neighbours, with 1.3 to 3 times fewer faces than the build); free or flat
  parts at 0.96 to 1.00. An edge under the build's own leaves the build as it is (`MK_REFIT_EDGE_COARSE`).
- `mk_refit`'s target edge decimates without `mk_decimate`'s clean-up, whose second try at a needle waives the distance
  bound: a triangle of the build under the decimator's needle height (0.001 mm) stays unless a collapse under every
  refusal takes it. A build decimated on its own (`dec_h` above 0, the default) has had that clean-up already; a raw
  build (`dec_h` 0) in units where the needle height is a quarter of `h` had half its faces or more under it.
- At the part's own edge (2 V / A: a ball's diameter over 3, a rod's radius, a plate's thickness) a free round part has
  few faces and loses volume to them: a ball of radius 1 at E = 2/3 came back with 66 faces and 16 % less volume than
  the build. Flat parts lost under 1 %, and parts held to their neighbours' margin 0.04 to 0.65 %.
- One edge a part: a size that should change across a part (finer near a joint) needs the part cut first, or a smaller
  `edge` for the whole of it. `MK_REFIT_EDGE_PART` takes the thickness of the source's closed pieces: an open source
  has none and gets `edge_lo`.
- With a target edge the build's own decimation keeps every edge under `edge_long` E as well, so a large flat part
  asked for a small edge comes back with more faces than without one.
- The decimation is the part's own: a part and its mirror image reach the same count when the vertex target is met;
  where the distance bound stops it first, their counts can differ by up to about 20 %.
- Exact crossings (`mk_mtet_snap` with `snap` 0, `MK_REFIT_SNAP_EXACT` in a refit) are the setting for smooth sheets: in
  the tests on flat and curved sheets, snapping within 0.1 of an edge (`MK_MTET_SNAP_DEFAULT`) made both surfaces
  rougher, and failed the topology check on a tube packed against nearby surfaces. With `gap_h` 0 that tube came out in
  pieces; without its neighbours it did not, so their geometry caused the split.
- `mk_fftm_c` without the memory for a Bluestein length falls back to the direct sum, right but O(n^2).
- `mk_fftv` uses vector registers only when GCC 12 or later builds it for x86-64, at the width the build targets: four
  values a vector with AVX-512F (`-mavx512f`, or `-march=native` on such a machine), two with AVX (`-mavx2`), one with
  SSE2 alone (a plain `-O2`); `-DMK_FFTV_K=1`, `2` or `4` sets the count, but a count wider than the target runs 5 to
  12 times slower. FFTW chooses its AVX code at run time, so a plain `-O2` build of `mk_fftv` runs at 1.1 to 2.2 times
  FFTW 3.3.11's time where an AVX2 build runs at about 0.8 to 1.5 (one thread of an AVX2 desktop). Other compilers and
  targets get the plain-C form: the same bits at 1.1 to 1.6 times `mk_fftm_c`'s time as GCC builds it (other compilers
  not measured). The vector form is not enabled for Clang or AArch64: not yet run there. With a long double no wider
  than double (not x86-64) the twiddles are not correctly rounded.
- `mk_fftv_c` is one thread a call (one plan serves many threads: the call only reads it). It is not blocked for the
  cache: past the last-level cache each pass streams the whole array from memory (786432 and 2^20 on a desktop with
  9 MB of L3: about 1.25 to 1.5 times FFTW's time; a four-step route was tried and was slower where the cache holds the
  array). A factor 11 to 61 goes by its pairs through arrays in memory, and a short pass of one fills only part of a
  vector: lengths under about 200 with a factor 11 or 13 run at 1.5 to 3.3 times FFTW's time, whose 11 and 13 are
  written out (143 = 11 x 13: 1.8 to 2.0; 22 and 26 with four values a vector: 3.0 and 3.3, slower than `mk_fftm_c`),
  where 187 and longer products of such primes run at 0.3 to 1.45 times FFTW's time. A prime length goes by Bluestein
  even when p - 1 has only small factors (65537, which FFTW takes by Rader's convolution of 65536: about 1 times FFTW's
  time). A Bluestein length allocates 32 M bytes a call, as `mk_fftm_c`. Building a plan takes up to 16 n bytes beyond
  the plan (32 M for Bluestein): at n near 2^29 the plan and its build need 16 GiB or more, and under overcommit a
  shortage may end the program rather than return -1.
- `mk_vcache_order` rescores a vertex's remaining triangles on every step it stays in the cache, so a vertex used by
  n triangles costs O(n^2) in all: a fan of 80,000 triangles round one vertex took 3.6 s, and 1.77 M triangles of a body
  mesh 0.55 s. It counts a vertex with over 32 corners to come as having 32, and takes at most `MK_VCACHE_MAXT`
  (1,431,655,765) triangles. At a dead end it takes the lowest-numbered triangle left, not the best-scoring one.
- ACMR under a FIFO is a model: GPUs reuse vertex shader results in their own ways, and a GPU can run the shader well
  over once per ACMR miss, so the speedup an order brings is measured on the GPU.
- `mk_lod`'s error bounds can be loose, and a finer level's bound can be larger than a coarser one's: read each level's
  bound before choosing it. Checking a level against geometry needs the original mesh. The mapped reader needs a base
  aligned to 8 bytes on a 64-bit little-endian machine, and its views last only as long as the mapping.
- `mk_cut_loops` and `mk_cut_clip`: a loop with another loop of its plane inside it (a pocket, a hole) is refused,
  `MK_CUT_NESTED`: their caps have no holes (`mk_cut_loops_holes` and `mk_cut_clip_holes` cap such sections). Planes
  whose loops cross one triangle are refused, `MK_CUT_CROSS`: cut them one after another, each on the last result. A
  vertex within `snap` where the plane passes beside it twice (a saddle) is left in place, and a new vertex held
  at 0.001 of its edge lies off the plane by up to 0.001 of the edge's height across it.
- `mk_cut_loops`' and `mk_cut_clip`'s caps are ear clipped, the best-shaped ear first, with no Delaunay pass:
  a tube's 96-point loop gives a worst cap triangle of 0.0032 (twice its area over its squared edges; 0.29 for an
  equilateral), the first valid ear each time 0.0006; on a flat 8:1 ellipse of 128 points the first valid ear does
  better, 0.0006 against 0.0002. Ear clipping costs up to O(n^3) in a loop's n vertices, and each plane (each step
  of a moved plane) is traced over every triangle.
- `mk_cut` refuses rather than returns these, and moves no plane for them: a plane lying on a flat face with its normal
  into the solid (`MK_CUT_NOLOOP`), a loop through one vertex twice (`MK_CUT_CAP`; a saddle near a plane is the usual
  cause), two loops meeting at a snapped vertex (`MK_CUT_CROSS`), a loop's side holding two regions, a snap large against
  the edges near a cut, which can leave a piece open, and a cut's point within `shift` of the surface, which can leave
  a piece inside out (each `MK_CUT_SPLIT`). Every piece is checked closed and wound as the input before 0 is returned.
- `mk_cut_loops_holes` and `mk_cut_clip_holes` take simple contours with disjoint boundaries: touching, crossing or
  untriangulable boundaries give `MK_CUT_CAP`, as do projected coordinates that need over 500 bits on a common dyadic
  grid. A section that only touches, or a chosen boundary point with no shift that serves, gives `MK_CUT_NOLOOP`. A face
  in the plane belongs to the side at or below it. They keep every vertex where it is at any `snap`, and honour `rmax`,
  the shift search and the count of pieces asked. Cuts at once that share a triangle or a section vertex give
  `MK_CUT_CROSS`; open, inconsistently wound or crossing pieces `MK_CUT_SPLIT` (the double-precision crossing test
  `mk_bvh_crossings` can also report a nearly coplanar pair of disjoint triangles, and refuse for it). Their caps are
  constrained Delaunay triangulations (mk_poly2_mesh.h), the same on both pieces; where later cuts on two pieces use
  different planes, carry the finer subdivision of their shared face to both sides before joining them.
- `mk_rate_wlf_log10` describes a polymer from its glass temperature to about 100 K above it; under Tref - 0.99 C2 it is
  held, not a glass law. `mk_rate_walther` is for 2 mm^2/s and more, and knows nothing of the wax or polymer that thickens
  a cold oil. Subtracting 1/T and 1/Tref costs `mk_rate_arrhenius` up to theta (1/T + 1/Tref) times 2^-53 of its result.
  `mk_rate_q` and `mk_rate_wlf_log10` form T - Tref in double, and the WLF law C1 (T - Tref) and C2 + T - Tref: where
  one passes the largest double (T - Tref past 1e307 for C1 17.44) they give 0, inf or NaN, not the law's value.
  `mk_rate_walther_fit` also refuses nu up to 0.3 + 2e-16 (nu + 0.7 rounds to 1), an infinite nu, and temperatures so
  near that their log10 are equal.
- `mk_grav_normal` is the WGS 84 normal field: the ellipsoid's attraction and the centrifugal acceleration of uniform
  rotation, nothing else. Terrain, density anomalies, tides and changes in the rotation need data the kit does not
  have, and a height above sea level needs the geoid height added to be a height above the ellipsoid. Below the
  ellipsoid it continues the outside field into the ground, a formula, not the Earth; it refuses a point on or past the
  focal disk along the inward normal, the centre too, and its signed downward component can turn negative far above
  the equator. The errors given for `mk_grav_surface_fast` and `mk_grav_site` are the largest differences from the
  field on the points sampled (a 0.001-degree grid; 257 heights), not proved bounds.
- `mk_hhd_init` takes nx up to 2^28, ny up to 2^27 and at most INT_MAX corners, (nx + 1) (ny + 1): 46340 x 46340 is
  refused. A potential grows with the frame, so `mk_hhd_split` returns -1 sooner near the largest double on a larger
  frame: a random field splits up to about 4e307 at 2 x 2 and 4e304 at 1024 x 576. `mk_hhd_readout`'s energy shares are
  NaN where the field's energy overflows (values past about 1e154 / sqrt(nx ny)) or is 0 (every value under about
  2e-162).
- `mk_poisson_periodic` transforms a complex copy of rho (16 N bytes, twice the work of a real-input transform; 128^3
  takes 0.10 s on one thread of an x86-64 desktop, 0.033 s on 12). Both Poisson solves treat the constant-coefficient
  Laplacian on a whole box with one kind of boundary on every face: a mask, a dielectric or a variable coefficient needs
  an iterative solver, and there is no Neumann or mixed form. A periodic rho's mean is dropped without a word: a
  periodic problem has no solution otherwise. The stencil forms give rho back through the stencil only to about
  eps max |rho| times the ratio of their greatest mode to their least, which grows as n^2 (1.3e5 eps at n 1000 in
  1-D); phi itself is as accurate as the spectral form's bound says. Box lengths past 2^400 or under 2^-400 are solved
  on lengths scaled by a power of 2, so their squares stay in range; lengths too far apart to scale together are not.
- `mk_dct`: each type runs at the speed of `mk_fftm` at its own length: n for types II and III, n / 2 for IV (2 n for odd
  n), but 2 (n - 1) for DCT-I and 2 (n + 1) for DST-I, so those two are fast where n - 1 or n + 1 has small factors
  (DST-I at n = 2^k - 1, DCT-I at 2^k + 1). On one thread of an x86-64 desktop a pair of lines of n 1024 takes 4.1 us as
  DCT-II, 3.6 as DCT-III or DCT-IV, 18 as DCT-I or DST-I, against 2.5 us for one complex transform of 1024; DST-I of
  4096 (2 x 4097 has the prime 241) 158 us. A Bluestein length allocates on every line (`mk_fftm_c`); types IV take one
  line per transform.
- `mk_jac_fwd` and `mk_jac_cen` call f once (twice) per column: no grouping of columns for sparse Jacobians. The default
  step assumes x's components are of about typ and f's curvature and noise scale with its values. A central column
  whose two sides cannot both be taken (x_j within a step of overflow, or a step so small that a side rounds onto x_j)
  is NaN, with -1; a difference of f or a divisor past DBL_MAX is taken in halves; forward differences step back
  there instead. `mk_ode23s`, `mk_bdf_step` and `mk_lm` keep their own forward differences (they divide by the step
  asked for and step up whatever x's sign; floors 1e-5 and 1), so their results are not those of `mk_jac_fwd`.
- `mk_edt` takes each breakpoint's g + q^2 in double (in float it rounds past 2^24, which a later pass reaches once
  the grid's diagonal passes 4096: a wall of 1 x 4096 x 300 had 377 points one unit high), and a line longer than 4096
  takes its results in double too, each rounded to float once. Every result under 2^24 is exact; past that, each
  pass's result is the nearest float to that pass's exact value. There is no anisotropic spacing: the distance is in
  grid steps.
- `mk_edt`'s far value is a large finite number, `MK_EDT_FAR` (1e20); an infinity or a NaN is refused. A grid with no
  source keeps it everywhere (sides under 2^21). It is a convention, not a mark: a point's value is used whatever
  its size.
- `mk_edt3_label_f32`: where two sources are equally near, the label is one of theirs, chosen by the order of the
  passes, not the lowest. In a grid with no source the labels move among the far points. `mk_edt3_signed_f32` puts the
  surface halfway between point centres, so against a smooth solid it is off by -h/2 to (sqrt(3) - 1/2) h, and it
  needs memory for a second float grid.
- `mk_path_find`'s waypoints are cells of the grid path, pulled greedily (a waypoint at the first cell past which the
  view fails, not the farthest in view); any-angle searches such as Theta* can give shorter paths. A shortcut is taken
  only when it costs no more than the steps it replaces, so under the soft cost the waypoints keep off walls as the path
  does.
- Step costs are integers of 2^-24: on factors of 1 a diagonal costs sqrt 2 to 2.4e-8, so two paths whose true costs
  differ by less than that times their diagonal steps can be ranked either way. Factors whose total times 1.5 2^24
  could pass 2^62 are refused.
- Clearance is sqrt(d2) - 1/2 from the distance between cell centres: exact to a wall cell's side that faces the cell
  squarely, up to 0.21 cells generous to a wall cell's corner. A walker on the waypoints keeps at least r - 0.92 cells
  from every wall cell on kept cells (pass r + 1 for a strict r); the grid's edge is not a wall.
- Only cells: no test on a step itself (a rise refused one way and allowed the other, a one-way door).
- A start or a goal in the margin backs out along every branch of steepest ascent of the distance (from each cell to
  every neighbour of the greatest distance above its own), so a grid and its mirror image (x and y swapped) give the
  same return and cost. Only the steepest steps are taken: where every branch ends in a local maximum inside the margin
  (a corridor narrower than 2 r, or a ridge whose next cell is no higher), there is no way out to the kept cells even
  when a less steep rise would lead out (48 of 40,175 margin cells on 20 test grids of rooms and doors), and the search
  returns `MK_PATH_NONE` unless the two ends' branches meet (a path on their cells alone). The cells of every branch are
  walked in that search, so it leaves the margin by whichever of them costs least; a start inside a door too narrow for
  the walker, on the wall's line, branches into both rooms.
- One thread a search. On one core of a desktop under load (-O2), a 1024 x 1024 grid: a perfect maze's 91,305-cell
  path in 16 to 20 ms, walls at 25 % (350,000 cells expanded) in 43 to 46 ms, rooms with doors for a walker of radius 7
  under the soft cost (510,000 expanded) in 56 to 59 ms; the map in 19 to 36 ms.
- `mk_mom` on flat triangles inscribed in a conducting sphere encloses too little volume: at ka = 1 a mesh of 10.17
  elements a wavelength missed the Mie solution's scattering by 1.595 dB, and one of 19.34 elements a wavelength by
  0.398 dB. Resolve the shape as well as the wavelength. Its dense storage grows as the square of the interior edges.
- `mk_fdtd`'s update assumes isotropic material. `mk_rgrid`'s placement of a thin metal edge sqrt(2)/4 of a cell inside
  the metal rests on locally near-square cells. The skin-effect boundary stands for a locally planar conductor several
  skin depths thick over the band it was fitted on: raise the pole count and refine the grid to check its error over the
  band used. The material and wall states enlarge `mk_fdtd`'s struct, so the files that share it are rebuilt together.
- `mk_nf2ff` assumes a closed box with every source inside and a homogeneous, lossless world outside; its phase and
  power depend on the sample positions, the time reference and the amplitudes' normalization.
- The shielded circuit model (`mk_mom_layer`) uses planar grid cells and vertical via currents: refine the planar mesh
  and the transverse spectral limits each on its own. The strip solver gives quasi-static line parameters. Double-delay
  calibration assumes identical shunt launches on both standards: read its residual before applying the correction.
- Passivity from the largest singular value of S (`mk_net_passivity`, `mk_vfit_bands`) needs power waves with positive
  reference resistances: convert data in a complex pseudo-wave basis first. The Touchstone reader counts noise data and
  skips it.
- `mk_vfit_enforce` repairs residues only: it needs a zero proportional term and a passive feedthrough. On a grid
  sampled in part, `mk_vfit_adaptive`'s agreement of successive fits and one held-out measurement can miss a narrow
  feature between measurements.
- The static coupled-line fit of Kirschning and Jansen (`mk_tline_coupled`) can give the wrong sign of the mutual
  capacitance: for two equal strips of no thickness, 2.90 mm wide and 5 mm apart, over a substrate 1 mm thick of
  relative permittivity 17, it gives C12 = +2.42332 pF/m where a refined electrostatic solution gives -0.870699 pF/m
  (Brandão Faria 2009). Its modes are quasi-static.
- On Schneider's 30 GHz example (a conductor 3 in (76.2 mm) long, width and substrate height both 0.762 mm, metal 2 um
  thick, surface resistance 0.060 ohm/square) the geometry gives a loss of 0.425156 dB, where Schneider's Table V prints 0.423
  dB and Schneider's rounded intermediate factors give 0.42336 dB.
- Wells's formula (`mk_tline_microstrip_wells`) is for the dispersion of a single strip: on the 5h cover example of Wells's
  Appendix B it agrees to the printed precision at 2 of 20 frequencies, the permittivity at most 2.18 % apart (at
  30 GHz).
- The Kirschning–Jansen phase fit assumes an open strip of zero thickness, air above the substrate, 0.1 ≤ w/h ≤ 100,
  1 ≤ er ≤ 20 and 0 ≤ h f/c ≤ 0.13. The filling-factor loss is first order in the substrate loss tangent. At er = 1,
  the phase alone leaves the filling undetermined for positive loss and frequency. These calls return NaN for
  unsupported inputs.
- Two-length extraction assumes a reciprocal single-mode line and the same fixtures on each length. With low loss
  and a length difference near a multiple of half a wavelength, small measurement errors give large propagation
  errors. Unresolved roots and ambiguous hints give −1 and preserve the output. The result describes propagation
  between the fixtures. A fixed-width lumped port models a resistive aperture with uniform transverse conductance.
- `mk_red` is a reference for checking, not the fastest sum: its compensated lanes and two-sum tree cost several
  times a plain loop. A NaN result is NaN, its bits the machine's. A GPU form matches it only where the GPU compiler
  fuses nothing (no FMA contraction in the device code).
- `mk_ftz_begin` sets the calling thread's mode only, and flushes double precision as well as float. Expressions the
  compiler evaluates at build time are not flushed. Machines other than x86-64 and aarch64 get -1 and no flushing.
- Clang assumes the default floating-point mode outside `#pragma STDC FENV_ACCESS ON`: it may reuse a result computed
  before `mk_ftz_begin` from the same operands, or move an operation across `mk_ftz_begin` or `mk_ftz_end`, so under
  Clang a pass meant to be flushed is compiled with that pragma at the start of its function (or with
  `-ffp-model=strict`). `mk_recip_f32` carries the pragma itself under Clang, which then builds it one element at a
  time; GCC, which has no such pragma, keeps the operations between the two calls in the tests at -O0 to -O3.
- `mk_theil_sen` keeps every pairwise slope: n is at most `MK_THEIL_MAXN` (4096; 8,386,560 slopes, 64 MiB, about 0.1 s).
- `mk_theil_sen` scales x and y by the powers of two that put their largest values under 1: past the normal range its
  slopes lose bits, and a difference of 2^-60 beside a y of 2^1020 is lost entirely (its median moves only when enough
  slopes are lost); `mk_theil_slope` with every pair gives the median of the pairs' own slopes.
- `mk_theil_slope` and `mk_theil_slope_f32` give the slope alone: no intercept, and no interval (a subset of the pairs
  has no Sen's interval). Their selection is Hoare's with a middle pivot, as `mk_select`: O(N) on average in the N
  slopes taken, O(N^2) for an order built against that pivot; `maxpairs` bounds N. A cap takes the first pairs in pair
  order, the smallest i first, not a spread of them: on 64 points at a separation of 21, every second pair, 128 of the
  484 have i of 6 or less. The float form computes as written, nothing scaled: its slopes are float's roundings, and it
  refuses values of magnitude 2^127 or more, past which a difference could overflow. A pair is taken on |x[j] - x[i]| >
  dxmin, so x need not be sorted.
- `mk_ols` costs p + 1 least-squares solves (one of m x p for beta, one of m x (p - 1) for each column's residual on the
  others), so O(m p^3); its R^2 is the centred form, meant for a model with an intercept column.
- `mk_ols_line`'s standard errors treat the weights as relative (scaled by the residuals, n - 2 degrees of freedom with n
  the points of positive weight); for weights that are known inverse variances the slope's error is `1 / sqrt(sxx)`.
- `mk_hist` counts in `long`; bins narrower than the doubles' spacing at their place have equal edges and stay empty.
- `mk_perm_test` assumes the labels exchangeable within each stratum under the null hypothesis; the caller's statistic,
  in absolute value, sets the two-sided meaning. Centring and taking absolute residuals once before shuffling
  (`mk_perm_absdev`) is a different test from centring again on each shuffle. The spread helpers use ordinary ordered
  sums and refuse a sum that overflows even where a scaled mean would fit; they are no general test of variance and no
  correction for data that are not normal. p is (1 + extreme) / (1 + B), never 0, with the Monte Carlo error of B
  shuffles.
- `mk_mad` needs finite values and scratch storage apart from x; it applies no consistency factor and handles no
  missing values.
- The rejection tests of `mk_rvar_poisson` (mean 10 and up) and `mk_rvar_binomial` evaluate the log density to about
  1e-15, not exactly, so the draws are exact to that; the inversions stop where the cumulative sum stops growing (a
  uniform past it, probability under 1e-15, takes that count).
- `mk_rvar_gamma` with a shape under 1 underflows to 0 where the draw is under the smallest double (shape 0.001: about
  half the draws); `mk_rvar_gamma_log` gives their logs.
- `mk_sobol`'s table stops at 1111 dimensions (every primitive polynomial to degree 13); more come from a caller's
  table, rows from dimension 2 on (the layout of Joe and Kuo's published files without their first column), checked for
  their bounds but not for primitivity. The table's numbers minimize the t-values of two-dimensional projections, with
  weights and limits that are MADE UP (`test/gen_sobol.c` states them); the weights favor low dimensions, so put the
  variables that matter most first. Indices run below 2^64 - 1; a double keeps 53 bits, so past index 2^53 the
  unscrambled points are rounded down to a multiple of 2^-53. The balance properties hold for the first 2^m points
  counted from point 0 (the origin): a count that is not a power of 2, or a start past 0, keeps only the low discrepancy
  of the sequence. The scramble is Matousek's linear one with a digital shift, not Owen's nested uniform scramble; their
  spread measured the same (one integrand, 2000 scrambles each: 0.968 the ratio of their RMS errors), at no cost a
  point. A scrambled generator cannot be scrambled again: for another replicate, `mk_sobol_free`, `mk_sobol_init`, then
  `mk_sobol_scramble` with the new seed. `mk_sobol_init` writes the generator whole and never reads it (it may be
  uninitialized), so on a live generator it loses the old arrays, 66 words a dimension (586,608 bytes at 1111). Nothing
  runs on threads; `mk_sobol_point` only reads the generator, so threads can share one.
- On Genz's six families (random parameters, 8 instances and 8 seeds, 2^16 points), unscrambled Sobol was 11 to 443
  times more accurate than plain Monte Carlo on the five continuous families at every dimension from 2 to 32, and the
  scramble's error 2.3 to 6176 times smaller again; on the discontinuous family unscrambled Sobol was 16 to 50 times as
  accurate as plain Monte Carlo and the scrambled one 24 to 62 times. Unscrambled, the corner peak's relative error
  stayed between 1.4e-05 and 1.6e-05 at every dimension: point 0 sits on the peak. Halton's points' errors were 0.79 to
  20 times Sobol's from 2 to 8 dimensions and 1.3 to 38 times from 16 to 32. Points folded into a triangle (s + t > 1
  reflected) integrate better unscrambled: the fold's crease cost the scramble 12 to 49 times there.
- `mk_radinv` is correctly rounded while b^k, b the base and k the index's digit count, stays at or below 2^53 (every
  index below 2^32 for every base below 2^21); past that the index's leading digits that do not fit, together worth
  under b 2^-53, are left off before the rounding, so the result is within (b + 1/2) 2^-53 of the exact value but not
  always its rounding: `mk_radinv(2^53, 2)` is 0, not 2^-54. At b^k - 1, b^k and b^k + 1 for eight bases from 2 to
  2^32 - 5, all 440 within the limit were the correctly rounded value and 81 of the 112 past it were not (against MPFR).
- `mk_sym_eig` and `mk_svd` are normwise backward stable: small eigenvalues and singular values are accurate to a small
  multiple of n eps max|a| (max(m, n) for `mk_svd`), not relatively. Both are serial, take at most 46340 a side, and
  return -1 for a value not settled (30 QL steps a value, 30 k QR steps in all). At that QR limit `mk_svd` first
  splits the block where a coupling is within 2^-51 of the sum of its two values, which equal singular values can keep
  after their rounding, and refuses only if none is.
- On one core of an x86-64 desktop, against reference LAPACK 3.12.1: `mk_sym_eig` took 0.69 to 0.78 of `dsyev`'s time
  with vectors and 0.91 to 1.01 of it for values alone, at n 50 to 800 (at n 400 under a tenth of `mk_sym_jacobi`'s);
  `mk_svd` 0.79 to 0.87 of `dgesvd`'s on square matrices from 50 to 800, but 1.46 at 2000 x 200 and 1.36 at
  200 x 2000 (it reduces the whole matrix, with no QR step first), and 1.4 for values alone at 50 and 100 (LAPACK's
  dqds is faster there);
  `dgesdd`'s divide and conquer took 0.76 of `mk_svd`'s time at 800 x 800. A tuned LAPACK is faster still.
- `mk_svd` on a wide matrix (m < n) works on a transposed copy.
- `mk_band.h` is Cholesky only: no pivoting and no banded LU for a matrix that is not positive definite. After -1 the
  columns before the failing pivot are factored and the rest partly updated: factor again from the original. On one
  core of an x86-64 desktop the factor took 0.82 to 1.00 of reference LAPACK `dpbtrf`'s time and the solve 1.03 to 1.69
  of `dpbtrs`'s (the most at bandwidths 32 to 128), n 5000 to 100,000.
- `mk_zlstsq` on a matrix of deficient rank gives a basic solution, its free coordinates 0, not the least-norm one.
- `mk_real_eig` on a defective matrix can give right vectors that are collinear: it counts the columns that needed a
  pivot perturbation, and its residual can be small where the vectors are no well-conditioned basis.
- `mk_ozaki_dgemm` truncates each row of A and column of B to 53 bits below its largest entry, so a row holding 1 and
  2^-60 loses the latter: `[1, 2^-60]` times `[0, 2^60]^T` gives 0, where the dot product is 1. The loss is apart from
  the final rounding, and the exact reconstruction does not restore the bits dropped. Before the final rounding the
  absolute error is at most K (max |A_i| 2^e_b + max |B_j| 2^e_a); cancellation leaves no general relative bound.
  There is no mode with wider operands.
- `mk_ozaki_make_plan` takes K from 1 to 1,109,237 (14 channels through K 10, 15 through 2,052, 16 through 151,647, up
  to 24 through 1,109,237); a longer product is cut into slabs, whose exact sums give the same bits at any split. It
  needs IEEE binary64 and exact-width integer types; `-ffast-math` and denormal flushing are not supported. The INT32
  reference product relies on its stated bound on accumulation; a caller's own product (another device's) needs its
  own bound and its own check of the bits. Nothing here runs on a GPU, and the CPU path is a reference, not meant to be
  faster than a native double-precision product.
- `mk_nm_box` and `mk_cmaes_box` search y over all of R^n and evaluate f at x = T(y), T the linear-quadratic box
  transformation (identity more than a margin a = min((hi - lo) / 2, (1 + |bound|) / 20) inside each bound). A minimum on
  a bound is a smooth minimum in y, so x nears the bound as the square of y's distance: within a few units of rounding
  of it, not on it (`mk_lbfgsb` lands on the bound's value exactly). A search that goes nearer a bound than its margin
  is not the unbounded call's bit for bit there.
- `mk_cmaes_box` without `ftarget`: at a bound f stops changing (to rounding) for y within about 1e-8 of the minimum,
  where x is already within f's own resolution of the bound, and the default `xtol` of 1e-12 then waits for the step
  size to reach it by chance; give `xtol` about 1e-8 (or `ftarget`). `mk_cmaes` does the same at any minimum where f
  is not 0.
- `mk_lbfgsb` stops with status 1 when no lower f can be found along its direction even from an empty memory: f at its
  rounding, which leaves x resolved to about sqrt(eps |f| / lambda), lambda the curvature (convex bound QPs of n 60 with
  f about -5e4: within 2e-5 of the exact active-set answer). Its Cauchy point is the first minimum of the model along
  the projected path, not the lowest. Each iteration costs O(m^2 n) (the subspace step's products over the free
  variables), against `mk_lbfgs`'s O(m n): on one thread of an x86-64 desktop, m 8 and the chained Rosenbrock (a cheap
  f), 17, 119 and 1325 us an iteration at n 100, 1000 and 10000, against `mk_lbfgs`'s 2.4, 24 and 231. The memory m is
  at most 46340 when a bound is finite. With no finite bound on a free variable the call is `mk_lbfgs`, because the
  L-BFGS-B iteration does less well at the extremes there (|x|^4 reaches 2.5e-164 against `mk_lbfgs`'s 3e-301).
- `mk_bopt.h` takes no general linear constraints and solves no QP: only boxes. Every call evaluates the function
  serially, one point at a time.
- `mk_root_brent` finds a zero of f as rounded: |x - root| <= 2 tol holds for an f whose sign is right near the root.
  A multiple root is slow: (x - 1)^3 took 156 calls to 4 eps (64 with xtol 1e-6). The default `maxit` (200) is MADE UP.
- `mk_min_brent` finds a low place, not the lowest; where f is flat to rounding (f = 1 + (x - 0.3)^2 near 0.3) x is
  known only to about sqrt(eps) relative, which is the default `rtol`. With `xtol` 0 a minimum at 0 is approached only
  through ever smaller steps: give `xtol`.
- `mk_root_scan` finds sampled sign changes, not every root: two crossings between samples can cancel, and a tangency
  need not change sign. A non-finite sample breaks the pairs: the scan never bridges it, and an exact sampled zero with
  no finite neighbour is missed. Finite opposite signs do not prove continuity; a jump or a non-finite value inside the
  bracket can still defeat `mk_root_brent`.
- `mk_dist`'s accuracy, MEASURED against MPFR references at 1,821 points (test/data/dist_ref.txt) and by fuzzing:
  `mk_lgamma` within 4 eps from 1e-300 to 1e300 (3.43 measured; glibc's `lgamma` is closer, 0.4 eps there);
  `mk_norm_cdf` 1.1 eps from -38 to 8.5; `mk_norm_quantile` within 5 eps (4.1 measured) from the least subnormal to
  1 - 2^-30; the chi-square quantiles within 8 eps (7.5 measured) for k 1 to 1e5 and either tail down to 1e-100;
  `mk_t_quantile` within 25 eps for nu 1 to 100 (22 measured), under nu 1 and past 100 the cdf's loss over its condition
  number (100 eps at nu 886), nu under 1 near p = 1/2 only to about 1e-5 (3.7e-6 measured at nu 1.1e-9).
  `mk_norm_cdf` goes through the C library's `erfc`, so its results can differ between C libraries. The long-double
  steps assume x86-64's 64-bit significand; where long double is double, accuracy is as the double steps give.
- `mk_gamma_p` and `mk_gamma_q` are within 10 (1 + c) eps, c = x f(x) / P (or Q), the result's own condition number in
  x, over a 0.001 to 1e5 and results down to 1e-300: 27 eps at most for a 1 to 10, 18 eps for a under 1 (Q at a 0.01,
  x 3), 326 eps (7e-14) at a 1e4 and P 6e-103, where c is about 2,000. The most found against the bound is 8.18 (1 + c)
  eps, Q at a 1 just under x = 2, where the series hands over to the continued fraction (the chi-square tails at k 2
  the same: `mk_chi2_cdf` and `mk_chi2_upper` are within the same bound). Random a and tails (500,000 quantile round
  trips) reach 43 (1 + c) eps just past a = 10 with P under 1e-150, where the condition number in a (about a |log x|)
  is larger still. Each call costs O(sqrt(a)) terms near x = a (about 9 sqrt(a)); a and nu / 2 past 2^40 are refused,
  since there is no uniform asymptotic expansion (Temme's).
- `mk_t_cdf` is within 8 (1 + c) + 24 eps for nu up to 100 (30 eps at most at the reference points), up to 2.5 times
  that where the two continued fractions meet (2.03 times found by fuzzing, 113 eps at nu 19.2 and t -1.65). Past nu
  100, between |t| about 1.5 and 10 where the two fractions meet, it loses up to about 4 (nu + t^2) / t^2 eps: 125 eps
  at nu 1000, 2,900 at 1e4, 27,600 (6e-12) at 1e5 and t -1.8. A large-a expansion of the incomplete beta (DiDonato and
  Morris's BGRAT) would remove it; there is none.
- `mk_dist`'s quantiles solve by `mk_root_brent` to its default tolerance (4 eps), each step one cdf call: about 10 to
  20 calls a quantile.
- `mk_reg_horn` takes its rotation from the cross-covariance, which carries a set's thin directions only to rounding:
  for points within h of a line of length L the 4 x 4's gap is about (h / L)^2 and the turn about the line comes out to
  about 2^-53 / gap rad (1.8e-5 at h / L 3e-6). Under a gap of 1e-12 of its largest eigenvalue (`MK_REG_TIE`, h / L about
  1e-6) the turn is free and the least one is taken. A set offset by 1e8 with a spread of 1 gives R within 2e-10.
- `mk_icp`'s point to point is a local method: from 8.6 degrees off a smooth closed surface it slides about 2 % of the
  way a fit (R's largest entry 0.039 off after 50 fits, 0.15 at the start; 2,500 fits to rounding), and onto 800 or
  1,000 points of a cloud of that surface it can stop at a pairing that repeats, 0.034 off. Point to plane took 4 to 5
  fits there. There is no start search (principal axes, several starts) and no test of normals: the guess must be near.
- `mk_icp`'s stop on the relative change of the RMS can end on a plateau where pairs slide slowly, as can any test on
  the RMS alone; a smaller rtol, a trim or point to plane moves past it.
- `mk_icp`'s trim leaves out a share of the pairs by count, not by distance, and weights do not change which pairs are
  trimmed. `maxd` is squared: under about 1e-154 it keeps no pair.
- `MK_ICP_PLANE` is rigid only, linearises each step, and from far off can wander before it converges (a start 3.7
  across a shape 2 across took 146 fits).
- `mk_orient2`, and so `mk_hull2` and the side `mk_hull2_dist` reports, is exact for coordinates that are 0 or of
  magnitude 2^-480 to 2^500. `mk_hull2` refuses larger ones; smaller ones are taken, and where two of a triple's
  nonzero coordinates multiply to under 2^-969 the exact branch can round. `mk_orient2` called directly checks
  nothing: a NaN coordinate gives 0, and past 2^500 its products can overflow. `mk_hull2_dist` looks at every edge,
  O(corners) a query, with nothing built for many queries against a large hull.
- `mk_poly2_offset` rounds the points it builds to the caller's grid, so growing a set and shrinking it again can close
  a narrow gap for good. The rational area reports overflow where an intermediate passes its 1,536 bits. Meshing
  rational contours directly takes reduced components up to 500 bits, which covers the crossings of signed 64-bit
  segments. The seed triangulation takes cubic time at worst.
- Dijkstra on a mesh's edge graph measures paths along edges, not across faces: on icospheres its distances ran
  8.4 to 8.6 % long on average and up to 23 % at every resolution from 642 to 163,842 vertices, and 10.4 % on
  cylinders, so refining the mesh does not help. `mk_fastmarch` is first order: on the same spheres 2.1 % on
  average at 642 vertices, 0.94 % at 10,242 and 0.36 % at 163,842 (most near the source; at most 11 % and 3.0 %),
  0.95 to 1.4 % with a quarter of the triangles obtuse, and 1.9 to 0.74 % on cylinders. It does not unfold obtuse
  angles, gives no paths (no predecessors) and builds its vertex-to-triangle lists at each call. There is no exact
  polyhedral geodesic (Mitchell, Mount and Papadimitriou) and no heat method.
- `mk_dijkstra` and `mk_fastmarch` are serial and take one set of sources a call; distances from many separate sources
  are separate calls, which may run on the caller's threads at once (no state is shared). Each `mk_dijkstra` call sets
  all n distances; `mk_dijkstra_near` makes many limited searches cost what each reaches, on a workspace per thread.
  Sizes are `int`: up to INT_MAX vertices and graph entries.
- `mk_dijkstra_near` checks only the rows, columns and lengths it reads: on a graph with a bad entry where the search
  never goes it returns its result, where `mk_dijkstra` refuses the whole graph. Its `v` needs room for every vertex a
  call can reach (n at most). It gives no predecessors or labels. On a small search most of its time is its heap: on two
  meshes of 35,000 vertices, a regular tube and an irregular body surface, with about 380 vertices a search, a first-in
  first-out label-correcting search found the same distances in 0.19 and 0.60 of its time, but in no order and with no
  bound like Dijkstra's on the work (a vertex can be queued again each time it improves); sorting that search's list by
  distance then cost more than the heap on the irregular mesh.
- `mk_dsp.h`'s lowpass forms 1 - cos w0, which costs it about 2 eps / w0^2 of its gain: 2.5e4 eps (5.6e-12) at
  f = fs / 1000. Past 0.45 fs the highpass forms 1 + cos w0 likewise (about 2 eps / (pi - w0)^2), and w0's own rounding
  moves every design's sin w0 and tan(w0 / 2) by about eps / (pi - w0) relative: 335 times the stated bound for the
  highpass at 0.4995 fs, 474 times for the bandpass at 0.499995 fs.
  For 0.45 fs < f < 0.4995 fs the near-Nyquist test uses the larger of 1e-11 relative and the condition-scaled bound.
  A low shelf that cuts deeply loses more (its terms cancel to about 2A): within the bound to a cut of 60 dB,
  6 times past it at 240 dB. The run of a section in transposed direct form II loses about eps times G, the sum of |g|
  over the impulse response of 1 / A(z), times the signal's size: G grows as the poles near z = 1 (3.6e4 for a low
  shelf at fs / 1000). `mk_onepole_a` is 1 - exp(x), not expm1: within 2 eps absolute, so 2 eps / a relative for
  small a.
- A-weighting is bilinear, so it departs from the analog weighting near fs/2: at 48 kHz, +0.6 dB at 6.3 and 10 kHz,
  -2.9 dB at 16 kHz and -11.6 dB at 20 kHz against IEC 61672-1's table (at 3 MHz within 0.05 dB). Its norm is a
  measurement over half a second, within 2e-4 of the chain's exact gain at 1 kHz, and `mk_aweight_init` runs fs/2
  samples to make it (24,000 at 48 kHz). It refuses fs at and below 24,388 Hz, where its 12,194 Hz poles pass fs/2.
- `mk_fir_lowpass` has the Kaiser window only, symmetric; its Bessel series has 29 terms, so beta is refused above 16.
  It refuses fc / fs under 2^-1022, a ratio in the subnormals, whose taps came out up to 1.9e12 times their bound off.
- `mk_delay_read` reads n from 2 to len - 1 samples back; `mk_allpass` delays from 1 to its ring's length.
- `mk_dd.h`: its bounds need no underflow or overflow: results over 2^-969, and over 2^-916 for `mk_dd_mul`, whose
  x.lo y.lo is subnormal below that (4.998 u^2 found just over 2^-969 against its 4 u^2), and not within an ulp of the
  largest double; `mk_two_sum` with an operand within an ulp of the largest double can give e NaN. Sums that underflow
  are exact, so the additions keep their bounds at any size. The divisions first scale a dividend under 2^-969 (with a
  divisor under 2^900) and the divisor by 2^106, exactly: the quotient is the same and the remainder stays out of the
  subnormals. Inputs must be normalized pairs.
- `mk_dd_sum` and `mk_dd_dot`: hi is faithful (one of the two doubles next to the exact sum) where the pair's bound is
  under half an ulp, and the nearest unless the exact sum lies within the bound of a midpoint (`mk_dd_sum` of 2^106,
  2^53, 3 and -3 gives 2^106 + 2^54, where the exact 2^106 + 2^53 rounds to 2^106). Serial; `mk_red`'s pairwise tree
  is as accurate or more on long shuffled sums that cancel, but returns a double. On one core of an x86-64 desktop
  (-O2), 2.97 ns a term (`mk_sum` 1.04, `mk_red_sum` 3.35); `mk_dd_dot` 6.1 ns (Ogita, Rump and Oishi's Dot2 2.3,
  `mk_red_dot` 3.6).
- `mk_sg_*`: p is refused past 6 sqrt(w) (p^2 > 36 w), where the Gram polynomials' recurrence loses the weights (from
  6.6 sqrt(w) on at w 51 to 1001; garbage past about 10 sqrt(w)); up to w 37 every p < w is taken. A weight that is 0
  exactly can come out near 2^-100 of the largest, so a NaN sample reaches every output whose window holds it.
  MK_SM_INSIDE keeps m rows of w weights (w^2 / 2 doubles) and takes about 40 w^2 p floating-point operations to plan
  (w 1001, p 4: 0.034 s); it needs n >= w. Applying costs a multiply-add a weight (on one core of an x86-64 desktop,
  2.8 ns a sample at w 11, 57 at w 201).
- `mk_median_filter`: NaN is missing (left out), never a value; an even count gives the mean of the two middle values
  (`mk_median`'s rule), so -inf and inf give NaN; 21-32 ns a sample at w 3 to 113-161 at w 10001 (n 1e6, two
  runs on one core of a busy x86-64 desktop).
- `mk_gauss_*`: the sampled Gaussian, normalized to sum 1, not the discrete one (Lindeberg's Bessel kernel); its
  variance falls short of sigma^2 by the truncation (sigma 1 to 5: trunc 3 0.4 % to 2 %, trunc 4 under 0.07 %, trunc 5
  under 0.001 %) and under sigma 1 by the sampling (14 % at 0.5). A direct sum: O(r) a sample (3.2 ns at sigma 1, 42 at
  sigma 16, on the same desktop); repeated box passes or a recursive Gaussian, O(1) a sample, are not in the kit. r is
  at most (MK_SM_WMAX - 1) / 2. There is no edge rule of zeros without rescaling: a caller pads the line.
- Neither `mk_smooth.h` nor `mk_dd.h` threads; a caller's parallel loop over a grid's lines gives the same bytes at any
  thread count.

- `mk_fdtd`'s row table holds up to eight runs of one material (MADE UP bound) for each component and interior row. Rows
  with more changes, grids with fewer than eight cells along z, and a grid whose table could not be allocated use the
  full coefficient arrays. Absorbing layers and loads keep their own work. The speed depends on the grid's shape, the
  materials, the thread count and the memory's bandwidth. On one machine, one thread, 8 million cells: 109 million cell
  updates a CPU-second for a patch antenna with absorbing faces (43.5 in 1.30.0), 200 for an empty box (54.3).
- `mk_trace_line` and `mk_trace_carry` look at the mask and the box at the end of each step only: a step longer than a
  solid is thick can pass it. The nearest node decides, so a wall stands half a spacing in front of its first closed
  node. Near a stagnation point a line of equal steps can go back and forth across it: give a `min_speed` above the
  speed one step from it. The field is the one given, at one time: a steady flow, or a frozen instant of one that
  changes.
- `mk_mna` requires finite positive R, C and L. Coupled coils need a positive definite inductance matrix, and a coupling
  coefficient within 5e-11 of 1 is refused (MADE UP bound): an ideal transformer is a pair of controlled sources. The
  dense solve refuses a pivot at or below 1e-13 of its matrix, scaled by rows and columns, and a matrix whose solution
  for fixed pseudorandom numbers passes 1e14 (MADE UP bound), which also turns away some poorly scaled circuits. A part
  that only blocking junctions hold, such as a rectifier bridge and its floating source between two charging pulses, has
  no potential a double can find and is refused as singular: give it a leakage resistor, for example 1e9 ohm from one of
  its nodes to ground. AC refuses a circuit whose scaled equations have a condition estimate of 1e14 or more. The sparse
  solve tests a matrix with a right side of fixed pseudorandom signs before its first use, and after a switch moves;
  GMRES can still fail to converge on a regular one. The caller supplies the times of discontinuities and consistent
  initial conditions. An impulse at an ideal constraint's change is spread over the event step. The error estimate is
  local and covers capacitor voltages and coil currents, not the algebraic unknowns. The energy defect includes the time
  step's and the quadrature's error.
- `mk_sens`: the indices assume independent inputs and a finite, nonzero output variance. The built-in Sobol design
  takes up to 555 inputs. A base output that is constant, or varies by no more than 16 epsilons of its size (MADE UP
  bound: the model's own rounding), is refused, and so is a bootstrap resample without variance. Finite samples can give
  indices outside [0, 1]. The percentile intervals are approximate and marginal; few scrambles (nominal 90 % intervals
  covered 86 % at 32), or rare scrambles with large errors, can make them too narrow. With an unbounded input law the
  Morris grid covers the probabilities 1/(2L) to 1 - 1/(2L) for L levels, and its effects describe that inner range.
- `mk_conv3` assumes systematic refinement and one dominant power of the spacing, and three points leave nothing over to
  test that. Roache's original safety factor is 3; 1.25 needs evidence of a smooth, reliable fit. Its status tells apart
  a reversal, no positive order, values at their rounding (the fitted error under 16 steps of the finer values: MADE
  UP), invalid data and a result out of range. The band estimates the discretization error, with no probability.
- `mk_change.h`: the chart assumes Gaussian errors, a valid reference, and sampling times that don't depend on the
  errors. A short excursion can disappear within a block. A reference or correlation time estimated from data, and
  coarsely rounded readings, make the stated rate approximate. Equal readings are ordinary when the noise is much
  smaller than the step. A reading that its own process holds at a set value (a chip that throttles at its temperature
  limit, a thermostat) gives long runs of equal readings on a healthy sensor, and the stuck and last-digit checks of
  `mk_change_sensor.h` alarm on them. The set value isn't a rail, since readings can go slightly above it. Leave those
  checks off while the process is at its set value (`sigma` 0), or learn the longest such run from healthy records and
  give a smaller `sigma`, which lets longer runs pass. Nothing here can tell a sensor that makes up plausible readings.
  Repeating blocks are found up to 32 readings long. `mk_change_segment` takes time in proportion to the square of the
  number of readings, and its bounds assume independent errors; a cut between two fitted lines can be a change of level,
  of slope or of both.
- `mk_ubudget_gum` uses central differences. The caller can adjust their scale with `mk_jac_opts`.
  The expanded interval assumes a normal or Student approximation. It uses the lower whole number of
  effective degrees of freedom. For an active finite-df input correlated with another active input, provide
  the joint covariance df when known. With unknown joint df the standard uncertainty and rankings are available
  and the expanded interval is NaN. The quantile and all reported terms must be representable. Finite coverage
  df above the range of `mk_t_quantile` return `MK_UB_RANGE`.
- `mk_ubudget_mc` takes a fixed trial count. Sampling error, distribution shape and model curvature can
  each shift the endpoints. Judge sampling precision separately when validating a result. Built-in draws cover
  Gaussian, rectangular, symmetric triangular and arc-sine inputs. Non-Gaussian dependence needs a caller-supplied
  joint draw. Dense correlation matrices use the factor solvers' limit of 46,340 inputs. Singular matrices are
  allowed to factorization accuracy. The empirical interval requires `1 <= round(coverage*trials) < trials`.
- `mk_vrd.h` uses one constant tensor, capacity and reaction per region and P1 elements. The volume and surface
  are those of the mesh, so curved boundaries converge at second order through the mesh alone. Michaelis-Menten
  uptake is explicit in time runs: a step longer than `(4/3) cap km / vmax` can go unstable (SBDF2's limit for the
  uptake linearized at `u = 0`; a well-mixed run at `0.8 km / vmax`, cap 1, did not settle). The uptake uses `max(u, 0)`;
  zero-order uptake lets `u` fall below zero. The outer surface has one outside value. One scalar a run: binding
  (buffers, a carrier protein) needs an effective capacity or a second run. `mk_vrd.h` takes a mesh and does not
  make one. A membrane pair must not also be joined by a chain of continuous interfaces.
  `mk_vrd_tau_run` is exact only for a linear system; with Michaelis-Menten uptake its error is of second order in
  the step. Its window needs the run to fall to 1e-6 of its largest deviation from the steady mean.
- Default and graded stuffing omit cells below 1e-15 S^3 and stop a crossing's root search at a field value under
  1e-7 S, S half the largest side of the box rounded down to a power of two; binary cleaving omits cells below
  1e-16 T^3, T the largest extent of the mesh rounded down to a power of two; interface smoothing and sliver
  repair skip move directions under 1e-9 T. A shape scaled by a power of two therefore meshes and repairs to the same
  cells, scaled exactly. The default minimum-index diagonals and the graded and binary procedures
  have mesh-specific angles. On a closed wavy box the default minimum was 8.0034 degrees. Use
  `mk_tet_stuff_bounded` for the uniform angle guarantee. Features between lattice samples can disappear.
- Simultaneous materials use up to 24 child tetrahedra per background tetrahedron. The shared edge,
  face and cell points follow affine score equalities where feasible. A chosen minimum barycentric
  weight of one eighth moves near-boundary points inward. The analytic angle interval is
  `asin(1/2048)` to `pi - asin(1/2048)` radians. Each nonempty output is also checked numerically.
  On one compiler with floating-point contraction off, vertex numbering and connectivity are independent
  of thread count for deterministic, thread-safe callbacks. On the default path, first-use numbering
  can differ between compilers.
- The surfaces of `mk_tet_materials`, the outer one and each interface between two kept materials, approach the
  field's in position (nodes within 3h/8) and in enclosed volume but not in area: the one-eighth weight floor tilts
  their faces, by about 24 degrees on average on a sphere. On a unit sphere with the outside omitted, the area of its
  outer faces was 10.71, 10.58, 10.68 and 10.71 % above 4 pi at spacings 0.2, 0.1, 0.05 and 0.025, where default
  stuffing gave -0.54, -0.14, -0.03 and -0.01 % and one binary cleave of a stuffed cube -0.47, -0.12, -0.03 and
  -0.01 %; an interface between two kept materials is as far off. For surface integrals (exchange or flux through a
  boundary or between materials) mesh with stuffing and one `mk_tet_cleave` per inner material.
- Dictionary-dependent frames need the same dictionary used by the writer. A format without a dictionary identifier
  or content checksum can leave a wrong dictionary undetected. The writers accept independent frame sizes from
  1 byte through 16 MiB. Random access starts at a known frame boundary. Streaming holds one compressed frame
  and its restored bytes in memory. Its caller-supplied limits also apply to a single large frame from another writer.
  The Zstandard reader accepts RFC 8878 frames. Experimental predecessors with other magic numbers need their historical decoders.

## What the tests check

- t_sha checks the FIPS 180-4 examples for SHA-256 and SHA-1 on the default and the portable rounds, which rounds
  a state takes, both rounds against a plain copy of each algorithm on every length 0-1100 fed whole and in random
  pieces, the LOD pack's hash calls, and eight threads at once. On a processor without the SHA instructions it prints
  a SKIP row for them.
- t_text writes and reads back every scalar value, decodes every one-, two- and three-byte sequence and a sample of
  four-byte ones exactly as RFC 3629 allows, refuses sequences cut by the buffer's end, and checks RFC 4648's base64
  vectors, all 256 byte values and the strict decoder's refusals.
- t_zlib checks the constant tables against their making, CRC-32 and Adler-32 values, and decodes streams the
  system's zlib and gzip wrote (fixed and dynamic blocks, raw, and a gzip file with a name). It refuses wrong headers,
  checksums, trailers, block types, code sets and distances, every prefix of a valid stream, and limits and outputs
  one byte short. Thousands of changed streams stay inside fixed outputs. Eight inputs from 0 bytes to 1 MiB make the
  round trip in every wrapper, the encoder's output matches recorded lengths and CRC-32s, and four threads at once
  give one thread's bytes.
- `t_flat` checks exact developments of cut cylinders and cones, analytic conformal and rigid minima on a faceted
  hemisphere, smooth hemisphere refinement, signed area, angular distortion, seam stretch, scale and rigid motions.
  `t_flat_topo` exercises the disk test, orientation repair and recovery from allocation failures. `test/bench_flat.c`
  measures the entire map call on 100,000 triangles of a cut cylinder, twisted ribbon or wide saddle.

- t_nfp translates the original parts and checks their exact intersection or difference area and their edge contacts
  against the map. The cases include holes in both parts, interlocking contours, fits along a line or at a single
  point, rational crossings, rotated inputs, signed coordinate limits and preservation of an existing map on refusal.
- t_sigwave, t_sigorder and t_sigstats compare rational rate changes to exact tones and zero insertion,
  measure the prototype filters, check both quadratures, solve the end states independently, reconstruct
  a known accelerating shaft, recover H1 and H2 in the presence of noise, and reproduce the worked
  IEEE 1139 example and the noise slopes of two seeded records per noise type.
- The Earth, UTM and CAN headers contain 20 planted faults. The tests compare Earth positions, local frames,
  distances and bearings with reference values, project published UTM points and compare with a longer series.
  CAN tests exercise both byte orders across payload boundaries and preserve unused bits through a multiplexed
  message round trip.
- t_vec: known turns, composition, matrix round trips, inverse transforms, slerp, constant-rate integration, `mk_lerp`.
  Also lengths of 2^600 and 2^-600; a half turn of a vector of 2^1023.
- t_minmax: `mk_fmax`, `mk_fmin`, `mk_fmaxf` and `mk_fminf` bit for bit against the C library on every pair of special
  values and 4 million random pairs, the mixed zeros apart; -0 below +0 both ways round, in double and float, on its own;
  a NaN; whether the C library orders zeros the same; and `MK_MINMAX_LIBM` with `<math.h>` included after the header.
- t_vcache: the scores against their formulas; a shuffled grid and a shuffled sphere reordered (ACMR at caches 16, 32
  and 64 under the bounds in Stability and below the input's, a permutation with each triangle's indices in order, the
  same bytes from two runs and the bytes recorded for this version); equal scores to the lowest index; triangles listed
  three times and triangles that repeat a vertex; refusals with the list untouched; `mk_vcache_acmr` on orders counted
  by hand (a FIFO of exactly k, not an LRU).
- t_rate: each law exactly 1 (WLF: 0) at its reference, and against its closed form in long double within the bound of
  its own roundings; a Q10 over 10 K; the activation energy that doubles a rate from 298.15 to 308.15 K; the equivalent
  time of a history of constant pieces, and back; the universal WLF pair moved 50 K, and its hold before the pole;
  Walther through its two points and between them; each refusal.
- t_grav: standard gravity as 980.665 cm/s^2; the field at the equator and the poles against the published WGS 84
  values, and its surface potential and area mean against an independent quadrature; growth with latitude and equal
  hemispheres; 100 points at height and five below the ellipsoid against the derivative of the potential; the surface
  gradient against differentiation in height at 37 latitudes; the surface quadratic on 36,000 latitudes off its grid,
  and the site constant at both ends of its band and on 4001 heights; each refusal, the output untouched. check.sh also
  regenerates the quadratic and both measured errors from the field (`test/grav_generated.sh`; with `--write` it
  updates the header after a change to the field) and fails if the header's copy differs: the quadratic's largest
  error on the 0.001-degree grid from -90 to +90 degrees is 6.02e-8 m/s^2, and a constant at 45 degrees and 100 m
  over 0 to 200 m is within 3.09e-4 m/s^2 at its 257 heights. `test/gen_grav.c --site LAT H LOW HIGH` prints a site's
  constant and its error.
- t_fft: a cosine's two bins, Parseval, round trips, a direct DFT in 1-D, 2-D and 3-D, split equal to complex, real
  input; `mk_fftm` against a long-double DFT within its stated bound, both directions, at every length to 520 and at
  13 lengths to 2^20 (Bluestein's included), its stored twiddles and chirps correctly rounded, and its direct-sum
  fallback.
  Also mk_fftm's radix 3 on values whose sums pass the range.
- t_fftv: `mk_fftv` against a long-double DFT within its stated bound, both directions, at every length to 520 and at
  22 lengths to 2^20 (powers of 2, 2^a 3^b 5^c 7^d, a radix-2 pass, 11, 13, 17 and 19 by their pairs, odd lengths,
  Bluestein's); its stored twiddles and chirps correctly rounded (580,445 values in 8 plans); refusals and an empty
  plan; its own scratch giving the bits of the caller's; round trips; agreement with `mk_fftm`. It is built with four
  values a vector, so every path runs on any x86-64 machine; check.sh builds it again with two and one a vector, as
  plain C and with `-march=native`, and each must print the same BITS lines (a hash of 25 lengths' results); planted
  fault 717 (plain C's sums in another order, within the bound) must make them differ.
  Also the same values for mk_fftv.
- t_linalg: solve residuals, determinants, singular and indefinite refusals, least squares with dependent columns
  (two stored cases in test/data), a 6 x 6 symmetric matrix with known values, 3x3 paths, the tridiagonal solve's
  backward error on random systems, refusals; `mk_tridiag_lu` and `mk_tridiag_lu_solve` on 4 right-hand sides of 200
  random diagonally dominant systems (n 1 to 1000) give `mk_tridiag`'s answers bit for bit with a, b and c unchanged;
  one factoring of the 9-node -1, 2, -1 system gives both known answers (d = 1 and d = e0) to rounding; their refusals
  (a zero pivot, a pivot 1e-17 of its row that needs pivoting, a NaN in b, n 0, a NaN right side); the pivot test's
  edge for both: a pivot of exactly 2^-52 of its row refused, one just over taken.
  Also mk_lstsq's refusals of a NaN b and of an answer past the range; x = 2^1023; a residual of 1e200.
- t_speig: two random sparse pencils against dense Cholesky reduction, consistent-mass 1-D and repeated 2-D Neumann
  modes, both stiffness signs, deflation, true residuals, mass orthogonality, seeded bits, callback and input failures.
- t_turing: two-species Schnakenberg and Gierer–Meinhardt bands and peaks against their closed forms, complex growth,
  cross diffusion, disjoint bands, discrete modes, clipped intervals, boundary cases and failure returns.
- t_symeig: random matrices of 3 to 150 (residual and orthogonality within 4 n eps max|a|, values ascending, at most
  3 n steps), values alone the same bits, a NaN below the diagonal not read (the same bits), the matrix times 2^900 and
  2^-1000 (values scaled exactly, vectors the same bits), the values within 8 n eps max|value| of `mk_sym_jacobi`'s;
  tridiag(-1, 2, -1) against 2 - 2 cos(k pi / 51), Wilkinson's W21+ and its close pair, values 1, 1, 1, 2, 2, 3,
  diagonal and zero matrices, n 0, 1 and 2; refusals.
  Also a value past the range refused.
- t_svd: random matrices from 2 x 2 to 150 x 60, tall and wide, 1 x 7 and 7 x 1 (the reconstruction and the
  orthogonality of U and V within 4 max(m, n) eps max|a|, values descending), values alone the same bits, the matrix
  times 2^900 and 2^-1000 (values scaled exactly, vectors the same bits), the largest value against the square root of
  the Gram matrix's largest eigenvalue; known values 3, 2, 2, 1e-4, 1e-8, 1e-12 within 1e-14, a rank-2 7 x 5, the shift
  matrix and a bidiagonal with a 0 on its diagonal (the zero-chasing paths), the zero matrix; a 4 x 2 of orthogonal
  columns of equal norm, a case that can exhaust the QR iteration limit; refusals.
  Also a value past the range refused, tall and wide; u alone and vt alone the same as both.
- t_band: x and L against `mk_chol`'s dense ones for n 1 to 200 and bandwidths 0 to 20 (past n among them), within
  8 (bw + 1) eps; a partial factor's trailing block against the dense Schur complement, and forward, a dense Schur solve
  and back against A's solution; bandwidth 0 exactly; n 0; refusals (indefinite, an infinite pivot, a NaN, nstop past n,
  bw -1, n -1).
  Also a column of bandwidth INT_MAX (its stride in size_t; an int would overflow, which -fsanitize=undefined shows).
- t_zlin: pivoted PA = LU entry by entry, direct and adjoint solves of two right-hand sides, the inverse (A X - I), the
  determinant's sign under a swap, the 1-norm and conjugate dot products, a subnormal Householder tail, Hermitian
  Cholesky, deficient rank in least squares, and the estimated inverse norm against a long-double inverse; backward
  errors through order 400.
- t_eig: companion matrices of x^n - 1 (n 7, 31, 300), root by root, real Schur residuals and orthogonality on dense and
  companion matrices to n 300, right vectors against the original A, conjugate columns, binary balancing at exponents
  far apart (a spread of 1600, Schur at +-900), defective matrices, Hermitian eigenpairs and singular values against
  known spectra or an independent Gram matrix; empty, scalar, misshapen and non-finite inputs refused.
- t_ozaki: every bit of every result against an independent base-65536 exact-product oracle; the phases called apart;
  normal and subnormal ties, sticky bits, the full exponent range, zero rows and columns, padded strides, the plan's
  boundaries, different slab lengths and orders of the caller's sums, and 1, 2 and all OpenMP threads. Its planted
  faults reach coprimality, the INT32 cap, the residues' balance, the reconstruction's constants, double rounding, the
  scale exponents, early rounding of slabs, ties, sticky bits, signed recovery, negative zero and the exponent arrays'
  size refusals. `test/bench_ozaki.c` times it apart, outside `make check`.
- t_rng: xoshiro256** against its authors' reference output, uniform ranges, Gaussian moments, chi-squared of
  `mk_rng_below`, the sum 1 + 1e100 + 1 - 1e100 = 2; with `RIBBON_RNG_H`, seeded streams against an independent
  implementation bit for bit.
  Also the uniforms' ends.
- t_stats: known medians, random arrays with ties against sorting, quantiles of 1..10, Welford against a direct sum,
  at an offset of 1e9, and merged.
  Also the mean of 2^1023 and -2^1023, added and merged.
- t_corr: covariance and Pearson's r against long-double sums, an exact line (r 1 and -1), a constant series (NaN;
  constants such as 0.1 too, the line refused), x = 1e8 + u with the offsets taken off exactly for the reference (r and
  the covariance within 1e-15 and 1e-14 of it, where the one-pass sums give r 2), the data times 2^600 and 2^-600 (r the
  same bits) and 2^1000; ranks with ties, -0 and +0, infinities; Spearman's rho of ties worked by hand, of 50
  permutations against 1 - 6 sum d^2 / (n (n^2 - 1)), of a monotone transform (exactly 1); the line through five
  hand-worked points (slope, intercept, sse, both errors, R^2 and covariance exact or within an ulp) and the same moved
  by 1e12, whole-number weights against repeated points, weights of 1 against none and a zero weight against the point
  dropped (bit for bit), two points, x = 1e8 + u (slope within 1e-16 of the reference); the p-column form on an exact
  quadratic, on two nearly equal columns against s^2 (X^T X)^-1 in long double (errors and the whole covariance), on
  columns 1 and x against the line, and refused for a column in the others' span; Theil-Sen on 21 sets with equal x
  against every slope sorted and Sen's interval written out (bit for bit), on a line with a quarter of its points far
  off (slope and intercept exact), the interval's coverage over 1000 sets (947, within 920 to 980) and n
  `MK_THEIL_MAXN`; the weighted Welford sums with weights 1 against `mk_welford` (bit for bit, added and merged),
  whole-number weights against repeated values near 1e9, a hand-worked case of the three variances, empty merges;
  histogram bins against their edges at every edge and either neighbour of it and 20,000 values, the counts' total, two
  calls against one, given edges with infinite ends; Theil-Sen's slope on the caller's work: on every pair with the
  middle median against `mk_theil_sen` bit for bit (72 sets, n 2 to 300: random, many equal x, equal y, x repeating
  five values, values to the largest double, whose differences overflow unscaled, and a subnormal y); in double on
  subsets (n to 70, separations 0, 1, 2, n/3 and n - 1, strides 1 to 5, at most 7, 50 or all, dxmin 0 and 0.3) against
  the pairs a filter over every pair finds, the middle median equal and the upper one bit for bit (5,724 sets, 589 of
  them zero); in float at a separation of n/3, every second pair, dx over 1e-4 and the upper median, at most 128 slopes
  and with no cap, on 2 to 64 points 1/120 apart with noise and outliers (1,512 sets, the cap binding in 396), and with
  ties (a clock stopped for a third to two thirds of the points, times stamped twice, values held, times near 1e5, 528
  sets) against a stable sort's element N / 2 bit for bit; -0 and +0 slopes in both forms, the upper median's zero the
  stable order's (3,000 sets, 1,147 of them where the selection alone gives the other zero); the float middle median
  against sorting (598 sets); `mk_theil_work` against the pairs enumerated for 64,752 subsets; x 0, 1, 2 and y 0, 2^-60,
  2^1020 (the first pair: 2^-60; every pair: 2^1019) and x 0, 2^-60, 2^1020 (the first pair: 2^60); 600 sets of values
  (1 + u) 2^k with k from -1074 to 1000, every pair and the first 1 to 3, both medians, against the pairs' slopes
  unscaled; dxmin worked by hand; 19 refusals in both forms; the time a call (printed, not checked); every refusal, with
  the outputs untouched.
  Also the line whose intercept is -1.5 2^1023; a weight of -2^-1074 among DBL_MAX ones refused; the weighted Welford
  sums with weights of 2^600 and 2^-600 and with values of +-2^1023, added and merged.
- t_rvar: each variate against its distribution over 10^6 draws, by Kolmogorov-Smirnov against the CDF (exponential at
  two rates; gamma at shapes 0.01 (its log), 0.3, 0.999, 1, 1.5, 3, 10, 10^4 and with a scale; beta at six pairs; both
  of a Dirichlet's marginals at two alpha sets) and by chi-square over bins of expected count 5 or more (Poisson at means
  0.5 to 10^12 either side of 10; binomial at eleven pairs, both methods and p over 1/2, n to 2^53), each at p > 1e-4,
  and their means; a Dirichlet's sum and covariance; Poisson at 1e15 by mean and variance; the log densities against
  lgammal to 1e5 and by neighbours' ratios to 4e15; the words each draw takes (exactly one for the exponential and the
  inversions; even counts for the two-word tries); gamma and its log on the same words; the bytes of one mixed stream
  twice and as recorded for this version; refusals taking no word.
- t_sobol: the first 8 points of the first two dimensions as worked by hand; the table's 15,443 numbers in 1110 rows and
  their hash, its polynomials every primitive one of degree 1 to 13 (each register stepped round its period); a hash of
  points in all 1111 dimensions, the same on every machine; every point by index, in all 1111 dimensions at 300 indices
  up to 2^64 - 2, bit for bit against an independent form (the recurrence on the m_k, the points by their Gray codes);
  steps against points by index, from 0 for 4096 points and after seeks near 2^40, 2^53, 2^63 and 2^64; the last index;
  each coordinate of all 1111 one point in each of the 4096 intervals of the first 2^12 points, every value k 2^-12; the
  first two dimensions a (0, 12, 2)-net; the t-value of a pair against counted boxes, and the sum and the worst of the
  t-values of all pairs of the first 10 and 50 dimensions at 2^8, 2^12 and 2^16 points, of 250 at 2^8 and 2^16 and of
  1111 at 2^12, against those `test/gen_sobol.c` finds by another method; property A in every dimension count to 1111; a
  caller's table (the kit's rows and nine more, of degree 14: the first 1111 the table's bits, the rest one point an
  interval; and 100 dimensions of other numbers, taken in place of the kit's); the scramble the same bits for a seed and
  for fewer dimensions, the intervals, t-values and (0, 10, 2)-net kept, seek and point agreeing, unbiased over 64
  scrambles and under plain Monte Carlo's error; Genz's six families at d 4 against plain Monte Carlo; `mk_radinv` the
  32-bit reversal in base 2, small exact values in base 3, correctly rounded in 11 bases to 1048573 (128-bit integers),
  past 2^53, and at b^k - 1, b^k and b^k + 1 to 2^64 for 8 bases to 2^32 - 5 (correctly rounded at the 440 within the
  limit, within (b + 1/2) 2^-53 at the 112 past it, `mk_radinv(2^53, 2)` 0); a second scrambled replicate in 1111
  dimensions by free, init and scramble the same bits as a fresh generator's, and init on a live one making new arrays
  and leaving the old; every refusal (degree 0 and 32, an a too large for its degree, an even m_k, an m_k too large, a
  short table, too many dimensions, a second scramble, no generator). Also scrambled next and point the same at 65
  dimensions, and every dimension scrambled by a draw of its own. check.sh also searches dimensions 14 to 19 and 300 of
  the table again and compares (`test/sobol_generated.sh`; `gen_sobol --check-all` searches 2 to 13 as well, about 6 CPU
  minutes). The whole search takes about 3.4 CPU hours: `gen_sobol --search STATE`, then `test/sobol_generated.sh
  --write STATE`.
- t_interp: PCHIP bit for bit against a reference implementation written out in the test (22000 queries),
  monotonicity, a natural spline on sin, straight lines, one-point tables, tiny secants, tables of 2^30 nodes.
  Also PCHIP on a line of slope 2^-1030; mk_locate between -2^1023 and 2^1023.
- t_opt: Rosenbrock for every method, a coupled quadratic, an exponential fit, golden section, a rotated 10-D
  ellipsoid of condition 1e6, Rastrigin with restarts, and Brown-Dennis and Penalty I at their published minima;
  Nelder-Mead's shrink step, every point it asks for, exactly.
  Also mk_golden on [-2^1023, 2^1023]; CMA-ES within its budget of calls; the line search's report on a minimum
  narrower than the doubles.
- t_bopt: each of the three on Rosenbrock (Moré, Garbow and Hillstrom's problem 1) in four boxes (no bound binding, an
  upper bound, a lower bound, a corner), Hock and Schittkowski's problems 2, 4, 5, 38 (Wood), 45 and 110, Penalty I in
  [0, 0.2]^4 (a corner) and a chained Rosenbrock with a fixed variable, against answers solved apart (closed forms,
  KKT corners, Newton in long double); no point outside the box; a corner's bounds exactly (L-BFGS-B); CMA-ES's step size
  ending on xtol at a corner; a fixed variable giving the bytes of the problem without it; infinite bounds and NULL
  giving `mk_nm`'s, `mk_cmaes`'s and `mk_lbfgs`'s bytes; bounds never approached giving the unbounded bytes; the
  transformation inside the box, without a jump and of slope at most 1 over three periods, and over boxes near the range
  of doubles; L-BFGS-B's compact model against its secant equation, its Cauchy point against a dense search of the
  path (and at a tied breakpoint, whichever variable comes first), its subspace step against a dense solve; convex bound
  QPs against every active set, and one whose projected subspace point is no better than the Cauchy point; a held
  variable coupled strongly to the free ones, and one pushed by a gradient of 1e300; a gradient of 1e160; a NaN gradient;
  1000 separable variables; a linear f (the box's edge in one search); a line-search step doubling past the largest
  double (no NaN made from a held coordinate); with no bounds a NaN coordinate kept as `mk_nm` keeps it; every refusal;
  the bytes recorded for this version.
- t_root: Brent's zero on x^2 - 2, a function flat about its root (x^9), a jump, a steep exponential and a triple root
  (the answer and the bracket against the tolerance, the calls counted by the test); to adjacent doubles, the same as a
  bisection run to the end; f(a) or f(b) 0; every refusal, a NaN met inside, the step cap; Brent's minimum on a
  parabola, one flat to rounding, a kink, a minimum at an end and cos (the interval against the tolerance, every call
  inside it); the bracket search's last doubling, up and down.
- t_dist: each family against references computed apart in MPFR (test/data/dist_ref.txt, 1,821 points), the largest
  relative error against its bound; closed forms (P(1, x), chi-square with 2 degrees, t with 1 and 2, log n!); P + Q =
  1; symmetries bit for bit; nu INFINITY the normal bit for bit; the ends; every refusal; quantiles that underflow;
  the printed tables' 0.975 and 0.95 points; `signgam` untouched; the three points where fuzzing found the largest
  errors against the stated bounds, each against an MPFR reference.
  Also the chi-square family at k = 2^-1074, its ends, tail and upper quantile.
- t_fem: local stiffness and mass, a tensor plane, the surface spectrum of a refined sphere, Dirichlet and Neumann
  modes of a tetrahedral cube, winding, degeneracy and repeated assembly on moved vertices; a winding fault before an
  out-of-range index reported as the first bad element.
- t_onset: the example above at 10 ms frames (onsets at 0.0 and 35.0 s), the array call against the stream; bursts
  under `min_on`, one exactly at it and a 0.15 s cough; pauses inside speech and pauses of 0.9 and 1.1 s against
  `min_off`; scores dithering around `on`; a short burst just before speech; the energy score on synthetic 16 kHz audio
  over a steady and a rising noise floor with a one-frame dropout (the same two onsets, the floor within 3 dB of the
  noise); a full-scale sine at -3.01 dBFS; refusals leave the detector unchanged, and the floor too when its first level
  is infinite.
- t_sbdf: temporal orders on a split linear system and on periodic Gray–Scott and Gierer–Meinhardt fields, with
  sparse linear solves, separate and coupled species, startup, refusals and retry.
- t_etdrk4: periodic modes in one through three dimensions, fourth-order convergence, the published contour
  coefficient digits and the Kuramoto–Sivashinsky convergence curve, callback failures and reuse.
- t_ode: RK4's order 4, Dormand-Prince against its tolerance and backward, Verlet's order 2 and bounded energy,
  Robertson's kinetics against Hairer and Wanner's reference values, Van der Pol at mu 1000 against its asymptotic
  period, BDF orders 1 and 2, an infinite first step, atol 0 with a component that stays exactly 0 (all three
  solvers integrate it), a NaN in one component that f does not read (no step is taken), refusals.
  Also the work sizes at n = 2^29; an RK4 step whose weighted sum passes the range.
- t_bdf: a stiff scalar (Prothero and Robinson's, lambda -1e6) and a stiff linear pair (eigenvalues -1 and -1000)
  against their exact solutions at rtol 1e-4 to 1e-10, and the pair's dense output inside every step against its error
  at the steps' ends; Robertson's kinetics, Van der Pol at mu 1e3, HIRES, the Oregonator, E5 and the pollution model
  against the IVP test set's reference values (Mazzia and Magherini) at rtol 1e-6 and 1e-8 (E5 at 1e-6 and 1e-10);
  Robertson's y1 + y2 + y3 kept to 5e-15; Van der Pol at mu 1e6 against its asymptotic period; the error estimate's
  constant on a first step (0.95 of the step where it reaches the tolerance passes, 1.05 fails, for NDF1 and BDF1); the
  first step from y''; h0 and hmax; 1000 pieces stopping at each end against one call, and stepping past each end bit
  for bit the one call's state; past mode before and inside the last step; a reset against a new integrator bit for
  bit; per-component atol; order 5 reached; the calls of f counted (exact and differenced Jacobians); a Jacobian that
  moves by 1e6 while the solution stays smooth; against `mk_ode23s` on Robertson's problem; NDF against BDF with the
  order held to 2; Van der Pol at mu 1e6 to t 2 at rtol 1e-4 and 1e-7 against a run at 1e-12; y' = 1 on a clock at
  1.7e9 s over 2100 ulps in steps of 21.4 ulps, stopping at the end and stepping past it, to y's own rounding (1e-13 of
  the span), steps of 21 ulps exactly, 2^-10 in steps of 21 ulps landing, and from t0 0; hmax at the landing (two steps
  of 0.53125 to 1.0625 with hmax 1); 100 pieces of 8 hmax (0.1 and 0.7) each in 8 steps after the first, at most 40 LUs;
  on -1 a refused t1 (NaN, behind, before the last step with past) leaving y untouched and maxsteps giving the state;
  atol 0 on a component at 0 refused before the first step; f NaN past a point, f NaN at the start, maxsteps; every
  refusal.
  Also the landing on 1 + 5e-13 within hmax and on the clock.
- t_sparse: a Laplacian against a known solution, CG within its sqrt(kappa) iteration bound, IC(0) against the known
  solution and block-Jacobi against a dense LU, a singular periodic Laplacian, BiCGSTAB on upwind convection-diffusion,
  b scaled by 2^600 giving x scaled bit for bit, extreme scales, size refusals. Also CG and BiCGSTAB from a first x of
  1e160 and with b 1e-300; a residual whose square underflows not taken as 0; a mean-free b with no solution not
  certified.
- t_krylov: GMRES(10) against a reference written out in the test (the textbook steps with serial dots), bit for bit,
  without and with Jacobi; its products counted; matrix-free (a stencil) against mk_csr bit for bit; the caller's work
  array; b scaled by 2^600 and 2^-600 (the same iterations, x scaled exactly); five distinct eigenvalues in five
  iterations; a singular operator (1, x no worse than its start, no zero column read as converged); maxit, b = 0, atol
  alone; IC(0) and block-Jacobi; A scaled by 1e-15 in the iterations A takes; b's largest entry at 2^-1030 and 2^-1060;
  diag(1, 0, 1) with no huge null part; every refusal and callback failure; the Chebyshev smoother against its
  polynomial on a 1-D Laplacian's eigenvectors, from zero and from x, at degrees 1 to 5; its power iterations rising to
  the largest eigenvalue, and 15 of them within 5 % on a 256 x 256 Laplacian; mk_cg_pc, mk_bicgstab_pc and mk_gmres_op
  with it; refusals.
  Also GMRES from a first x of 2^-600 on b = 0; the smoother's refusals of an inverse diagonal past the range and of a
  NaN.
- t_amg: a chain's aggregates counted by hand, a coupling dropped as weak in one row and met by the next, an anisotropic
  grid's aggregates each in one row; an elastic beam of tetrahedra (its stiffness checked against its rigid-body modes):
  the tentative prolongator orthonormal with T Bc = B, CG with the V-cycle with the 6 rigid-body modes against the 3
  translations and against scalar unknowns, the V-cycle symmetric; the coarse operator against R A P formed column by
  column, R = P^T, columns sorted; held unknowns as identity rows left out of the aggregates, and a piece the rest does
  not reach kept on the coarser levels; 2-D Poisson at 64^2, 128^2 and 256^2 (the same iterations), 3-D Poisson with CG
  and BiCGSTAB; a Neumann problem's shifted coarse factor, and a high-contrast chain's unshifted one (CG in one
  iteration); strength from another matrix; one level factored; GMRES with the V-cycle on convection-diffusion (the
  coarsest by LU); refusals.
  Also the strength graph at 2^-1060; the tentative prolongator of near-null columns at 2^+-600; a build with one; the
  coarse factor's last shift; the smoother's estimate with no positive diagonal; a NaN matrix refused.
- t_ilu: ILU(0), ILU(1) and ILU(2) of a random nonsymmetric matrix against the level-of-fill rule written out in the
  test (the same pattern and bits); ILUT at three thresholds against its rule written out the same way (the same bits,
  at most fill entries a row); ILU(k) past n and ILUT with droptol 0 the complete LU, in either order; a tridiagonal
  matrix and a shuffled path (reverse Cuthill-McKee's band of width 1) factored exactly; ILU(1)'s fill on a 5-point
  grid, 2 (k - 1)^2; reverse Cuthill-McKee's order of a 3 x 3 grid against one worked by hand; every row scaled by its
  own power of two giving the factor scaled exactly (ILU(1) and ILUT); ILUT with all dropped equal to Jacobi bit for
  bit; ILU(0) of a symmetric positive-definite matrix applying as IC(0) does, and on Kershaw's matrix, where IC(0)
  breaks down, with IC(0)'s shift, but in other units (D K D, D = diag(8, 1, 1, 1)) with its own (0.064 against 0.256),
  and [[1, 1], [1, 1 + 1e-11]] shifted where IC(0) is not; an indefinite 2 x 2 taken by the second stage unshifted; a
  zero and a tiny pivot shifted by 1e-3; A times 2^600 and 2^-600 giving the same shift and the factor scaled exactly;
  S [[1, 1], [-1, 1]] at S 2^1023 and 2^-1060 solved exactly in both kinds and orders, the factors' scales 2^-1024 and
  2^1023, and at S 1 the factor as before with scale 1; a zero matrix, NaN and infinite entries and every bad option
  refused; n 0; BiCGSTAB and GMRES with ILU(0) on convection-diffusion against Jacobi.
- t_quad: Gauss-Legendre exact to degree 2n - 1 and not past it (n 1..20), Kronrod 15 exact to degree 22 and its error
  estimate, endpoint singularities, an oscillatory integral, triangle and tetrahedron rules exact to their degree.
  Also mk_gk15 of the constant 2^1023; mk_quad_adapt's finite stop on x^-0.99.
- t_hexq: each rule's count by degree; every monomial x^a y^b z^c up to each rule's degree within its rounding bound in
  long double sums, and one of the next degree off by at least 1e-9 (so the degree is not higher); weights positive and
  summing to 8, points strictly inside, distinct, +0 never -0, the 48 symmetries kept; degree 5 against its closed form;
  the order of an orbit's points; fewer points than the products of the same degree; exp(x + y/2 - 0.7 z) and cos(2 x +
  y + 1.5 z) on the cube against their closed forms, each degree closer than the one below, from 7 five times, down to
  rounding; `mk_hex_map` on the reference cube, on 20 parallelepipeds (polynomials of each rule's degree against Gauss's
  11^3) and on 200 trilinear hexahedra (the volume against Gauss's 2^3 by every rule but the centre); a smooth integrand
  converging to 1e-12 at degree 21; in place; refusals (mirrored, flat, a NaN corner, a corner pushed through the
  centre, n -1); the unit cube moved by 11 offsets to 2^52 and a warped cell by 4 (every rule's weights the unmoved
  cell's bit for bit, the cube's places moved by the offset, each one rounding); a fold between the points (det J
  -1/65536 at two corners) that every rule passes and its corners given as points refuse. check.sh also makes the table
  again from the starting values in `test/gen_hexq_starts.h` (`test/hexq_generated.sh`; with `--write` it updates the
  header after a change to them) and fails if the header's differs: `test/gen_hexq.c` solves the moment equations by
  Newton's method in `mk_dd.h`'s arithmetic, to 1e-30, and checks each rule's monomials, weights and points before it
  prints them. `test/search_hexq.c DEGREE SECONDS SEED` is the search the starting values came from.
- t_spec: I0 against tabulated values, Parseval for each window, a sine's amplitude, white-noise level 2 s^2 / fs,
  coherence and transfer function of a known noisy linear system, the Blackman-Harris -92 dB sidelobe, STFT padding.
  Also a frame at LONG_MAX; an overlap of INT_MIN; the coherence at 2^+-600; the Kaiser window at beta 1000; a NaN beta
  refused.
- t_dsp: each cookbook design against the formulas in long double at 825 to 4,875 points (magnitude and phase as one
  complex ratio, within 32 eps times the response's condition, the lowpass's 1 - cos w0 included), and its closed forms
  at its own frequency (lowpass and highpass Q at -90 and +90 degrees, bandpass 1, peak and shelf their gains); the
  section's run against the difference equation in long double, within 4 eps (1 + G) (1 + max |y|); the real-pole
  sections against their analog prototypes at the warped frequency; A-weighting against IEC 61672-1's table at 3 MHz
  within 0.07 dB at 34 frequencies, its norm within 2e-4 of the exact gain and the bytes recorded for this version, a
  1 kHz sine through it at 0 dB; the one-pole coefficient against 1 - exp in long double; the two-pole rms against the
  impulse response's energy and against 4e6 samples of white noise, and at a 2 - 2^-29, 2 - 2^-52, 1.999, 2^-57, 2^-1000
  and 2^-53 within 8 eps / a relative of its closed form in long double; the FIR design's symmetry bit for bit, its sum,
  its taps against the design in long double, its passband and stopband against Kaiser's estimates, its bytes recorded
  for this version; fc / fs under 2^-1022 refused and 2^-1022 within the bound (16 and 101 taps, beta 0 and 16); the
  delay exact on cubics between samples, a quartic missing by the stencil's error, whole n bit for bit; the allpass's
  energy and transform (magnitude 1); every refusal, with the object untouched.
  Also a whole delay read beside an infinite older sample; the one-pole coefficient at fc / fs = 2 with both past
  2^1022; the two-pole rms at a = 2^-1074.
- t_smooth: the Savitzky-Golay weights of 330 windows against exact rationals (test/data/sg_ref.txt: the least-squares
  normal equations solved apart in GMP integers; w to 201, p to 85 = 6 sqrt(w), d to 3, the fit at the centre, an end
  and between): each weight over 2^-20 of the largest exact-rounded, the rest within 2^-70; the refusal past p^2 = 36 w;
  polynomials of degree p (values and first to third derivatives, spacings 0.25 and 0.3) kept within the stated bound
  by 580 filters, MK_SM_INSIDE's ends included, lines at w 101 p 60 and w 201 p 85; NEAREST, REFLECT and WRAP the same
  bytes as a padded sum written in the test (n 1 to 37, windows longer than the line); strides of -3 and in place the
  same bytes; a NaN's reach; the running median the same bytes as sorting each window by value and position in 360
  runs (n 1 to 300, w 1 to 201, every edge rule, ties, -0 and +0, inf, NaN); the Gaussian's radius, weights (bit for bit
  their formula), sums, a constant line at every edge rule, its variance, an impulse, underflowing weights dropped, a
  sigma whose square underflows; every refusal of each call.
  Also the caller's work of exactly the size asked for, nothing written past it.
- t_geom_segment checks crossings, skew and parallel segments, point segments, the numeric range and invalid inputs.
- t_geom_refit checks every node against its descendant faces, compares rays, nearest points, inside tests and
  crossings with a fresh build after vertex moves, and checks stable tree storage and thread-independent node bytes.
- t_geom: closest point against an independent method (200000 cases), ray-triangle against Möller-Trumbore, rays
  aimed at every edge and vertex of a closed sphere (none slips through), tree queries against brute force, inside
  tests against analytic solids, and edge cases (NaN and 1e308 vertices, deep trees, ties, slivers); zero-area triangles
  (corners on a line through an inward cube, a corner twice, a point) adding 0, the cube's winding number bit for bit at
  31 points 1e-9 off the line, and a sliver 2^-40 off it adding its formula's value bit for bit.
  Also closest points and rays at scales 2^-500 to 2^500; a ray of direction 2^-1074; the winding number at 2^350;
  segment crossings at 2^+-400.
- t_wind: the exact sum to rounding (every leaf walked, against `mk_winding_number` at 2,100 points of 7 meshes; beta
  INFINITY its bits); a square's solid angle on its axis against 4 asin(a^2 / (a^2 + h^2)) from h 0.01 to 200; a sphere
  either way round, a torus, a box and two overlapping spheres at beta 2 within 1e-2 of 1, -1, 1, 1, 2 and 0 at 7,292
  points; the error never above the bound at 10,500 points of 7 meshes at beta 1 to 8, and with the mesh times 2^-30
  and 2^30 (the same bits); one node's expansion falling 29 to 35 times a doubling of the distance (second order: 32)
  on a cap and a triangle, a closed mesh's within 1e-16 of 0; every node's radius holding its triangles and its
  centroid the area-weighted one; the inside test against the exact sum's decision 1e-7 off a hole's half level (its
  first estimate alone wrong at half of them) and at 1,400 points of 7 meshes; the batches and the first hits against
  the single calls bit for bit; zero-area faces, points at 1e300; a zero-area triangle on a line through an inward cube
  (the exact sum the cube's bit for bit, beta 2 within 3.3e-16 of it, inside at 31 points 1e-9 off the line); tiny
  meshes taken scaled (a cube either way round and the open sphere times 2^-370 giving the unscaled mesh's w, bound,
  exact sum and inside bit for bit, a square 2^-270 across the unit square's, a cube 2^-1060 across with subnormal
  corners right at 2,000 points, a point 1e300 away 0); a cube 2^-300 across beside a unit cube, the bound holding at
  1,728 points round it; every refusal; a triangle 2.5e77 across, whose moments pass DBL_MAX only times the kernel's
  factors, refused; with `-fopenmp` the same bytes at 1, 2 and 12 threads.
- t_sdf: a sphere and a torus against their analytic distance, the sign at every node of nested shells, a random closed
  mesh against brute force, an open mesh, overlapping spheres with and without `MK_SDF_FILL`, refusals, sampling;
  `mk_sdf_mesh_box` against the whole grid; `mk_sdf_vox_box` against `mk_sdf_mesh_box` at every node of 19 grids of 9
  meshes (two cubes, one with its corners on nodes and one with its faces 3e-5 h inside the nodes' planes, a sphere, a
  torus, nested shells with an inward one, a sphere with a face missing, one triangle, a region covered twice, a prism
  with nodes 2.1e-6 inside its faces; plain, on the lattice and with `MK_SDF_EXACT`), its counts the same, and inside,
  on-the-mesh and near nodes, odd and re-cast rows all met; its refusals, the grid left empty; at the edge of float's
  range (a cube 4 h across, nodes 1.1e-3 h inside its faces) the two the same at every node for h 2^-138 and 2^-140, and
  at 2^-141 differing only where the full grid holds -0 and this call the cube's inside.
  Also a sample beside an infinite node.
- t_snet: a ball raw and relaxed (closed, Euler 2, each vertex in its dual cell), a ball from its distance field, two
  labels sharing their interface, a torus, two voxels meeting at an edge, refusals; writes OBJ files for meshcheck.
- t_vpflow: div u, a ball's volume carried through the flow, the map's Jacobian, a rigid rotation against its exact
  answer (order 4), a periodic axis, refusals.
  Also a velocity at x 1e308, zero off the grid.
- t_hhd: a pinhole camera's flow (Longuet-Higgins and Prazdny 1980) over a wall, a tilted plane and a room against the
  formulas for focus, expansion and roll, and the focus fit's residual; the parts' orthogonality, divergence and curl;
  known potentials split back along either axis and through Bluestein's transform; the sum within 4 ulps and |cos|
  within 1e-10 at sizes from 2 x 2 to 3840 x 2160.
  Also a uniform field of 2^1023's translation.
- t_sepvol: balls and cubes sunk into each other, a ball out of a held one (the held mesh unchanged byte for byte),
  crossed bars, nested shells; inside judged independently by each part's winding number; inside vertices plus
  crossing pairs never above the input's, and bit 128 when the pairs alone are; in held mode the moves smoothed in
  space and no new fold over 90 degrees; several held meshes in one call; the volume given back; writes OBJ for
  meshcheck.
- t_dec: a sphere and a torus within the distance bound (by brute force both ways) and the sphere's volume change within `dist` times
  its input area, topology kept, close walls without crossings, no new folds, held vertices, regions, an open rim, a face
  map over two groups (and `mk_decimate`'s faces equal to `mk_decimate_map`'s), a tent over a sliver with no low
  triangle made, the neighbour list after the marks pass 2^31 and 2^32, refusals; writes OBJ for meshcheck.
  Also a triangle 2e12 cells across entered in every cell before its cell numbers are converted.
- t_ovl: two spheres' lens against its analytic volume on each axis, whole volumes with `MK_OVL_ALL` within 0.05 % of
  the meshes' own, a box pair on the lattice (exact), disjoint and nested pairs, an open mesh's odd lines, refusals.
  Also a box at 2^53 with itself, exactly 1000; a shared edge crossed once in 1000 bends.
- t_graft: marching tetrahedra on a sphere and a torus (closed, Euler, the volume against its law, no zero-area
  triangle), then a dent carved into a sphere and stitched back closed, against the analytic volume, with the untouched
  triangles kept; the patch unthinned, on a fine sphere and a coarse one; each return code over 0 on an input made to
  give it, in their order, and the refusals with their reasons; writes OBJ for meshcheck.
  Also mk_mtet refusing a lattice whose fractions of h a coordinate cannot hold. The new extractor tests flat and
  tilted planes, a sphere, a capped cylinder, all incident edge directions, collapsed faces and invalid input.
- t_refit: the checker on pairs with known answers (two balls 0.03 apart against the gap by brute force, one inside
  another, crossing balls, an open sheet through a ball read with and without an inside, a needle through a plate either
  way round, a pair past reach, an edge over a plate with no vertex near); edge uses; refits of a ball against a ball it
  overlaps, an open sheet and a thin closed slab (their shells against the swept volumes), two balls as one source, two
  overlapping balls (one solid piece under `MK_REFIT_UNION`, the overlap hollow under `MK_REFIT_PARITY`), a hollow ball
  with its void dropped and kept, a ball over 2 x 2 x 2 tiles, a ball cut in two by an open sheet; a first try in
  contact and the wider gap after it; a target volume reached from below and never passed; the budget's h against its
  formula; refusals, an obstacle refused for a NaN left empty, and a lattice past 2^52 h from 0 refused (h 1e-20, and a
  ball at x 1e18 with h 0.5); with `-fopenmp`, the same bytes at 1, 2 and 12 threads; the target edge after every row
  above, whose output it leaves as it was: its defaults; a ball alone at the part's own edge (2 V / A) and at a given
  one, against its equivalent edge, longest edge and volume; the vertex count alone with `edge_long` 4 (2 A / (sqrt 3
  E^2) + 2 vertices); the part's edge within its bounds and an open sheet's at `edge_lo`, with the build's own edges
  bounded too; the distance bound by brute force; a ball cut clear of another (clear by brute force, at the second
  decimation's bound), and the build itself, byte for byte, when the decimated surface is in contact; an edge under the
  build's own; `edge` 0 as before whatever the other fields hold; a build in contact left alone; a ring and its mirror
  image; a target volume too; the target fields' refusals; the bound by brute force in long double on a tetrahedron's
  raw build in units of which a millimetre is 20 and 50 (4 to 61 % of its faces needles to the decimator), at five
  placements and two bounds: never `MK_REFIT_EDGE_MET` past its bound, and met within it without the clean-up; the
  bound's own check on sheets (within, past, exactly at the bound, no bound, the direction, one vertex past it); with
  `-fopenmp`, the same bytes at 1, 2 and 12 threads; writes OBJ for meshcheck. Also an unused vertex of a shared pool
  not in contact; hmin of 2^-1074 and DBL_MAX refused at once; grown builds never past their target.
  Exact and snapped refits check face-to-face clearance and a thin tube crossing a tile boundary beside a wall.
  Thin places: rods, rings and plates from 0.1 to 3 h, a taper, a rod on a wall, two overlapping rods, one folded through
  itself, and rods a block cuts to a segment (a rod, a plate and the rod on a wall with exact crossings too), each measured
  by the largest inside ball along its middle and called again for the same bytes (the held ones once more with
  `legacy_shell`, which must grow them); a box five cells thick returned as it is, and what prevents that (`vmin`, a target
  volume, a wall nearer than `gap`, a box inside the box); a thin plate beside a thick one; a plate squeezed between two walls; a strip in units of 2^-330 to 2^270; the same bytes
  at 1, 2 and 12 threads. Results called again: a plate given twice, two over one another in a plane and two face on face
  come out as one piece; under `MK_REFIT_PARITY` a ring round a plate and a hollow ball with its cavity kept; bars with a
  coarse snap fraction and decimation; a box that two leaning walls cut to a plate, with a given h and with the budget's,
  and no memory while that is settled; a wedge 2^27 h from 0; a cube that its rounded corners take under `vmin`.
- t_cut: a U tube cut three times, only each plane's loop round its point (the left leg's plane crosses the right leg
  too), the pieces closed, wound one way and outward, the volumes summing to the whole, each cap in its two pieces wound
  opposite, each cap vertex on its plane, every new vertex from its source edge bit for bit, the caps' worst triangle; a
  cut 2 um off a ring of vertices, which snaps onto it; a cone whose plane moves one step to pass rmax; a ball clipped
  by one plane and by three in one call, and wound inward (the pieces wound so too); a torus clipped through its axis
  (two loops, two halves) and through its equator (nested, refused); a plane beside a saddle vertex, which keeps its
  place, and one a dimple short of a vertex, not cut; the probe on a tube inside a tube; each refusal; writes OBJ for
  meshcheck.
  Also the probe's refusal of a corner index out of range and of a NaN coordinate. Holed sections include a hollow
  cylinder, a box with two bores, concentric rings, a separate cavity wall and cuts on either side of a coplanar
  shoulder, and a cavity with a row of vertices 2^-60 off the plane. The tests check cap coverage, shared triangles, winding, closed edges, crossing counts, signed volumes
  and repeat cuts through a shared face.
- t_lod: a layer with two parts encoded, the mapped payload encoded again byte for byte, a truncated, corrupt or falsely
  bounded pack refused, cluster sizes, local indices, spheres and cones covering every decoded triangle, a curved grid
  simplified, one triangle and a quantization axis of zero width, and the check against the original geometry catching
  error fields that agree with each other but are false (synthetic geometry only).
- t_reg: known turns from 0 to 180 degrees about six axes, with and without a scale, to 1e-15; 180-degree turns of a
  box's corners (where the identity is an eigenvector of the 4 x 4); noisy sets against an independent polar
  decomposition and every small turn raising the cost; Umeyama's scale against its formula and its optimality; weights
  against repeated points and scaled by 2^+-700; a mirror image (a rotation, no worse than 20,000 random ones); planar,
  near-planar, collinear (the least turn), a reversed line, near-collinear (error times gap), one point, every y at one
  point, a cube onto its point reflection (free 2); sets times 2^+-600 bit for bit, 1e150 against 1e-150, an offset of
  1e8, a far point of weight 0; refusals. mk_icp onto a bumpy closed mesh point to point and point to plane (also 25
  from the origin, and at every coordinate times 2^+-40 bit for bit), onto a 40,000-point cloud (to rounding), with a
  scale and with a scale held, a fifth of the points out (trimmed, cut by maxd, weighted 0), weights against repeated
  points and at 2^1000 and 1e-315, trimming's ties, the stop rules and report, too few pairs, a point cloud under point
  to plane, a free turn kept from the guess, refusals; with -fopenmp the same bytes at 1, 2 and 12 threads.
  Also the header's own macros undefined after it; a weight lost in the scaling refused.
- t_hull2: the orientation test on 65,536 triples within 256 units in the last place of a line (Kettner et al.'s
  grid) and 177,000 random triples rounded onto a line, against exact integer determinants, in every order and
  scaled by 2^400 and 2^-420 (the rounded determinant's sign is wrong in 12,000 and 55,000 of them); hulls of
  random sets of 1 to 20,000 points, a circle of 5,000, a 30 x 30 grid, 500 points on a line, repeated points and
  402 points within 64 units in the last place of a line, each checked by an exact oracle (every corner a strict
  turn, every point inside or on the hull, the first corner the lowest leftmost, the lower chain's end the highest
  rightmost, each corner the smallest index at its place); the same set in another order; the input untouched;
  perimeters; signed distances inside, outside past a corner, on an edge and at a corner, for one- and two-corner
  hulls, and at 12,000 points against a long-double reference within 8 eps of the largest coordinate with every
  side right; points a few units in the last place off an edge, each distance positive outside and negative inside;
  the refusals.
  Also a query past 2^500; a point count past INT_MAX / 2 (refused before 2 n is formed).
- t_poly2_exact: twice the signed area and the orientation over the full int64 square, a unit determinant under
  translation, a point on an edge, at a shared ray height and past an edge, winding one and two under both fills, the
  nearest grid point at signed half ties and int64's ends, a rational area (236/385), and an area needing over 1600
  bits of denominator refused.
- t_poly2: the identities union + intersection = A + B, xor + intersection = union and difference + intersection = A,
  each exactly; shared edges, touching vertices, collinear runs, repeated vertices and spikes, a polygon against itself
  (four operations, both fills), nested, coincident and reversed contours, a hole touching its shell.
- t_poly2_offset: miter, round and square joins (outer and inner areas, one chord a quarter), out-and-back areas against
  the grid's error, nested outward areas, an eroded square hole, an annulus past collapse, two components merging, and
  a zero offset keeping a half-grid crossing.
- t_poly2_mesh: a nested hole and island (twice the area summed, no centroid outside the fill), boundary chains, the
  empty circle of every edge, reversed or nonmanifold triangles, and with refinement the same plus the longest edge
  within four grid units.
- t_geod: edge graphs of a tetrahedron's faces and of the tetrahedron itself, an edge list with repeats and a
  loop, a lattice's triangles in another order and turned (the same graph bit for bit); Dijkstra on known graphs,
  ties to the smallest index and their labels, a 30 x 30 lattice from three sources with starts bit for bit
  against Bellman-Ford, the sources in another order, a limit, repeated sources, a zero-length edge; fast marching
  exact to rounding for a plane wave on a lattice of 60-degree triangles (Dijkstra 15.5 % long), within 6 % (mean
  2 %) of the plane distance from a point and below Dijkstra everywhere, within 12 % (mean 2 %) of the great
  circle on a sphere of 10,242 vertices and within 6 % (mean 2 %) of the unrolled distance on a cylinder, each a
  quarter of Dijkstra's mean error or less; starts and a limit; the refusals of all three calls. Limited searches on one
  workspace against Dijkstra with the same limit: from every vertex of a 30 x 30 lattice within two limits and from
  every fifth with none, from 854 vertices of a 2,562-vertex sphere, from every vertex of a 1,920-vertex cylinder twice
  over and from 259 vertices of a box of 41,154 tetrahedra, the same vertices and the same distances bit for bit in
  (distance, index) order, the workspace clean after each call; starts (one past the limit, one negative, a source
  listed twice), limits of 0, at a vertex's distance and none, a part never reached; the settle order through a zero
  length worked by hand, and on 3,000 random graphs with lengths of whole quarters, zeros among them, against an O(n^2)
  settle order written out in the test; with `-fopenmp`, four threads with a workspace each giving one thread's results;
  every refusal before the search (v and d untouched) and while it searches (the workspace clean after); a bad length
  the search never reads; and the time against Dijkstra on a 96,000-vertex tube (printed, not checked).
  Also a graph with an edge but no col or val refused; edge lengths of 2^+-600 and 1e+-200; a plane wave at 2^400 and
  2^-400.
- t_dct: every type against its definition in long double at every n to 160 and at 13 lengths to 4096 (primes and
  Bluestein lengths among them), two lines through one transform and one alone, a line at stride 3 the same bytes with
  the values between untouched, round trips over each factor, a sampled sine series, every line along each axis of a 3-D
  and a 2-D grid, refusals; with `-fopenmp`, a grid's bytes the same at 1, 2 and 12 threads and as without OpenMP.
  A grid pair of a line of 1e-20 beside one of 1 within the small line's own bound; a zero line beside it 0.
  Also one value 2^1023 under a scale of 1/4; a line past the range beside an ordinary one in a grid.
- t_poisson: periodic and Dirichlet in 1-D to 3-D, prime sizes among them: modes inside the band (a Nyquist cosine
  among them) solved within the problem's own amplification of rounding, the stencil giving rho back, phi of mean 0, in
  place the same bytes, 2-D the same bytes as one plane of 3-D, a Gaussian charge with its images against its series in
  long double, the stencil's h^2 convergence on it and on a quartic, exact on a product of quadratics, refusals (a point
  count past 2^40 whose product would wrap among them); with `-fopenmp`, the bytes the same at 1, 2 and 12 threads and
  as without OpenMP.
  Box lengths of 1e155, 1e160, 1e-155 and 1e-160 against -rho / lam.
  Also lengths too far apart refused; lengths 2^520 and 2^100; a source of 2^-1074 on a length of 2^500.
- t_jac: forward and central differences of a 4 x 3 function at points from 1e-12 to 1e3 against its exact Jacobian
  within truncation plus rounding, the identity exactly I (at 200000 random points from 1e-40 to 1e40 too), a central
  column within a step of overflow refused, typ unread beside typv, fx given or not, the calls counted, typ per
  component, steps that underflow (a NaN column and -1) and a subnormal step that does not, a step away from zero and
  one back from overflow, a value of f not finite, refusals.
  A central side rounding onto x refused at x = -1 as at +1; sides, and values of f, whose difference passes DBL_MAX.
- t_edt: every point against brute force on grids of one, two and three dimensions, from no source to all sources, at
  sides of 4096 and past them (4500 x 30, a line of 10000), walls of 1 x 4096 x 300 and x 600 and two sources in 1 x
  4096 x 130 (sides under 4096, diagonal past it), a line of 5000 whose results pass 2^24; a sourceless grid keeping
  `MK_EDT_FAR`; the bytes against the method written out in the test, on real-valued sources, a real field and values to
  3e37; one line in place; the labels (each one a nearest source's, the unique nearest where there is one, the same
  choices at 1, 2, 4 and 8 bytes); the signed distance of a ball against |x - c| - R (sign, bound, mean error each
  side), twice the step, a mask all inside and all outside; refusals. Also a line 8000 long with exact distances and
  nearest labels; the float scratch not deciding; two sources past 2^24 on a line.
- t_path: the least cost against Dijkstra written in the test (every cell scanned for the least, the same integer costs
  of 2^-24 summed exactly) on 27 random grids from 19 x 37 to 37 x 19, walls 2 % to 40 %, with corners cut, cost
  factors, radii 0.7 to 2.2 and the soft cost (810 queries, 748 paths, every status and cost equal), each path checked
  step by step (walked cells, the corner rule, its cost again); the clearance, walked cells and factors against brute
  force; a door of 5 cells refused at radius 2.6 and passed at 2.4 through its middle cell, a blocked door, a squeeze
  between two walls, a corner past one with and without corners cut, corridors 1 x 40 and 40 x 1; the tie rule on a case
  worked by hand and the same path at 24 orders of the neighbours (60 queries); every waypoint segment against an exact
  test of each cell it meets, their length and cost against the path's, their cost against sampling; a segment through a
  wall's corner point and one across a cell entered on the minor axis refused; a corridor's middle under the soft cost;
  a start and a goal in the margin, a narrow door's mouth the backing out must not pass, and a corridor narrower than
  the walker; in a corridor one cell wide at radius 1, every cell a local maximum, a start and a goal side by side whose
  branches meet (a path of two cells) and two cells apart whose branches do not; the back-out along every branch of
  equal distance: a goal whose two tied branches swap order in the mirror image (a path in both, cost 2), a start freed
  by a diagonal branch where the orthogonal one of equal distance ends in a local maximum, a cone of 25 cells along a
  long wall that lets the walker leave diagonally (cost 1 + 13 diagonal steps, against 9 + 9 for one branch), a start
  inside a door too narrow for the walker reaching both rooms, and a corridor with no rising way out at all; every wall
  pattern of every grid of at most 12 cells at radii 1 to 2.5, corners cut and not, against its mirror image (4,823,132
  searches with an end in the margin, each the same return and cost); 24 random grids and rooms at radii 0.9 to 3.3 with
  an end in the margin (720 searches) against the back-out written out in the test and a heap Dijkstra over its cells
  (every status and cost, each path and its waypoints on those cells) and against their mirror images; a soft band of
  2^-1074 radii, which underflows to no soft cost (every factor 1); the refusals; the bytes recorded for this version;
  the time on three 1024 x 1024 grids, each cost a heap Dijkstra's; and the time of the back-out on the grid of rooms
  there (2000 margin cells, each one's walked cells those of the rule written out in the test).
- t_rgrid: the ratio of neighbouring cells and the widest cell within their bounds, a thin metal edge's fraction in
  both orientations (and the automatic one) against refined electrostatic solutions, each line's reason, lines through
  two close metal edges, three equal cells at a unit ratio, rounded cells past the ratio refused, buffer sizes.
- t_fdtd: a closed cavity's discrete modes (relative error under 5e-4) and its energy over 100,000 steps, reflections
  at interfaces, absorbing layers at normal and oblique incidence (under -40 dB), and a matched line load (under
  -30 dB), each port's voltage and current against independent calculations.
- t_fdtd_disp: a 64-pole wideband dielectric against its permittivity and loss, refused fits, pulse reflection, phase
  velocity and attenuation in dispersive media against analytic solutions, a lossless cavity's energy, bulk and surface
  loading of one edge and its port in either order, and the ownership of a load rolled back.
- t_fdtd_auto, with its parts: the phase bound and the index bounds of Debye, Drude and Lorentz media, a layered scene
  built twice to the same bytes, sheet edges at their place in the cell, ports and probes on the grid, each refused scene
  (_auto); samples taken by rows against the point test, the edges a box, an extrusion and a mesh conductor hold, one wall
  for both fields and one permittivity on the free edges round wires, the impedance of the grid's own cross-section on
  three grids, the impedance of square lines, strips and bars with and without their edges' cells scaled, from the
  solver's coefficients and from a pulse, where no cell is to be scaled, and a turned thin shell that lets no field out
  (_solid); the axes of a shielded line with a 25 um tape, its refinements, its place and scale, thin parts missed or
  refused, wedges, contacts and gaps, metals by their conductivity, the count against the grid, limits and refusals, faces
  that give way to a plane beside them and gaps of 5 um, both also 100 m from 0, port ends, refinement between whole
  numbers, a bar beside a conducting wall and a magnetic one (_size); 20,000 pairs of solids on a small lattice against the exact answer, faces, edges and corners shared;
  shapes, holes, priorities, sheets and closed meshes of either winding against counted tags, overlaps down to one unit in
  the last place (_geom); a loaded cavity's two modes on five grids against the exact roots, its order and its cell count
  against uniform grids (_cavity); a microstrip's impedance and permittivity on four grids against Hammerstad and Jensen,
  Kirschning and Jansen and the shielded moment solution (_line); the derived air margin and the absorbing layer's
  reflection (_boundary); ring-down, a capacitor's S11 against its static value, the refinement loop's own change
  recomputed, reciprocity of two unequal ports (_time); a patch antenna's port and spectrum arithmetic (_patch; with
  `--study` its full refinement).
- t_nf2ff: the line weights on monomials, signed Fourier moments of six monomials against independent integration,
  each face orientation against Cartesian fields, both complex polarizations in the intensity, unequal solid-angle
  weights, the phase, polarization, power and directivity of analytic dipoles (a displaced Hertzian source within
  0.039 dB at ten samples a wavelength; a half-wave source's peak directivity 1.640925), and refusals.
- t_mom: static triangle potentials and moments against independent values, the solid angle's normal derivative,
  RWG edges, a mesh refused with its old state kept, far fields of one edge's current, the sphere against `mk_mie`
  at angles, a dipole's impedance, and the response at an interior resonance. Run t_mom with the argument `full`
  for its refined meshes and its sweep of frequencies.
- t_mie: amplitudes against a reference computed apart to 150 digits (within 5e-13), the optical theorem, the Rayleigh
  limits of the electric and magnetic dipoles, bistatic cross sections in square metres, the static limit, an
  unrepresentable cross section refused.
- t_mqs: K and E against Gamma(1/4), Legendre's relation and a periodic trapezoid (within 4e-15); polygons' Biot-Savart
  fields and Neumann sums, extrapolated over two sizes, against the ring on its axis (7.6e-10) and off it (3.4e-9) and
  against Maxwell's coaxial rings (1.4e-9 to 1.6e-7); a 10 km segment against mu0 I / (2 pi d), an oblique one against
  quadrature; the dipole against a small ring; parallel filaments against their closed form; a wire ring's inductance
  from its pieces (9.3e-5; plain filaments 1.8e-2); the mesh solver against the two-circuit formula with and without a
  conducting plane; layered ground against images, an insulating ground, its own recursion and a thin conducting sheet;
  refusals.
- t_mom_layer: the FFT matrix against a direct modal sum, sheet-to-via reactions against direct projections, sheet
  impedance, connected rooftops and vias, cell-average current densities, three polarization laws and DC conduction,
  wall-port Z's reciprocity with a grounded via, the lossless S's Hermitian product, a calibrated stripline's
  impedance, conservation of power; an invalid layer and a short mesh refused.
- t_mom_layer_mode: TE and TM poles of an empty box, a uniform dielectric and two layers against their exact values,
  each pole seen in a sheet's or a via's response, sheet fields against forced shooting, and the coupling of sheets and
  vias.
- t_mom_layer_line: two off-centre pulses, filled and empty, against a direct sine sum, five layers, a homogeneous
  dielectric's scaling on a prime grid, TEM permittivity 4, and contact with a grounded wall or too few Fourier terms
  refused.
- t_mom_layer_port: the double-delay admittance and its pure-shunt identity, distinct shunts removed from a device's Z
  and S, the residual of a series contact, a singular standard refused.
- t_net: the chart equations on independently driven terminals, S renormalized to unequal complex power and pseudo
  references, both wave conventions on one port, an open load refused with its destination kept, power waves at a
  negative resistance, paired-mode conversion both ways through 16 ports (2,808 round trips within 4.91e-15), a
  balanced line's modes and leakage, unequal fixtures removed, passivity, reciprocity and group delay.
- t_touchstone: rectangular pairs at the largest and smallest finite magnitudes bit for bit, legacy response and
  stimulus order with inline comments and per-port references, the writer's records, 2.0's explicit orders, magnitude
  and angle and decibel records (within 6.66e-16), triangular and mixed-mode matrices, noise rows counted and skipped,
  normalization across versions, five-port rows wrapped after four pairs, malformed records refused with nothing
  replaced.
- t_tline: each formula against TEM identities, electrostatic charge panels (24 to 48 panels) and worked examples
  (Cohn's stripline, Schneider's microstrip and loss, Wells's dispersion, Kirschning and Jansen's coupled modes);
  invalid physical inputs refused.
- t_vfit_fit: common poles and residues of generated partial fractions recovered exactly (each matched to its own pole,
  scored in long double) over several bands and response counts, classical and relaxed, direct and slope terms, a
  noisy two-port against its clean response at unseen midpoints, one relocation against an independently solved
  2 x 2 system, seeds, and refusals of invalid data, capacity, dimensions and rank.
- t_vfit_model: a rectangular transfer with real and paired modes, D and E, against direct evaluation; the real
  state-space realization at both signs of frequency; a slope it cannot realize refused; a wrong conjugate residue,
  a right-half-plane pole and malformed dimensions refused; a feedthrough-only and an empty model.
- t_vfit_passive: violation bands of a scattering model against their analytic ends (within 3e-12 rad/s), the
  Hamiltonian's crossings, unit feedthrough approached from above, an all-pass with no band, lossless directions beside
  an active mode, polynomial scattering, residue repair of near-unit feedthrough and a lossless bypass, a limited
  correction that keeps the model, two all-pass sections on conjugate poles below, at and above unit gain, refusals.
- t_vfit: `mk_vfit_adaptive` on resonant responses sampled on request: no frequency asked twice, the first sample at
  the largest disagreement, fewer calls than the best uniform grid for the same error, a sampled two-port fitted to its
  continuous violation band and repaired to a peak gain of 1 with its poles and D kept, refinement of the candidate
  grid, a held-out measurement that catches an underfit resonance, data used up above the tolerance, a failing
  measurement that keeps the model, and a duplicate frequency refused before any is asked.
- t_red: sums, dot products (double and float), extrema and the mean and variance against the tree written out in
  the test, bit for bit, at lengths from 0 to 3,000,017 and on cancelling heads where the merge order shows; the group
  count; the sum against `mk_sum`; an exact integer sum; the variance against `mk_welford`; infinities, NaN, -0;
  refusals.
  Also the mean of 2^1023 and -2^1023.
- t_f32: a denormal product flushed and a denormal input read as zero while flushing, double precision too, the mode
  back after `mk_ftz_end`, nesting, the refusal; reciprocals within 2^-24 + 2^-52 of 1 / x, exact powers of two,
  special values, flushing of a reciprocal under `FLT_MIN`.
- t_dd: the error-free transforms exact in 128-bit integers (100,000 pairs each way of size, b within 2^60 of a;
  products over 2^-400); each operation against references computed apart in MPFR at 2400 bits (test/data/dd_ref.txt,
  708 cases: the papers' hard cases and random pairs over 2^-300 to 2^300 of both signs, a third of the sums near
  cancellation), the largest relative error under the proved bound and every result normalized; each hard case's error
  the papers' (the algorithms as printed: 2.25, 3.00, 3.997, 3.936, 8.465, 2.00, 1.984, 2.9516 u^2); `mk_dd_sub` equal
  to the sum with -y bit for bit; zeros keeping IEEE's sign; infinities, NaN, overflow and division by zero;
  `mk_dd_div` and `mk_dd_div_d` on dividends near 2^-1000 and 2^-1040, one just under 2^-969 and -2^-1074, by about
  1.6 2^-100, within twice their bounds of the same divisions with both operands times 2^200; sums and
  dot products of 60 integer sets (n 100 to 20,000, condition numbers to 3e17) against exact 128-bit sums: the error
  within c u^2 sum_k |S_k|, hi faithful and the nearest away from a midpoint, rounded right on every set where `mk_sum`
  is not; the midpoint case 2^106 + 2^53.
- t_fdtd_rows: every field, history, port current and Fourier plane against the per-site update, bit for bit and step by
  step, on uniform and graded grids with mixed materials, thin sheets, absorbing faces, loads and ports; rows with up to
  and over eight runs; the uniform row in the header is the one `test/gen_fdtd_rows.awk` makes from the per-site body.
- t_trace: several fields sampled at once against `mk_sdf_sample` bit for bit, at nodes, outside and at NaN; a line in a
  uniform field straight to 5e-15 of its length; one turn of a rotation, its radius and its order (4) at three step
  sizes; a line traced back to its start; stops at closed nodes, the box, a stagnation point, a point at rest, a length,
  a number of points and a NaN velocity, at the point and a step ahead; particles in a rotation and a saddle against
  their exact paths, early ends with the time they took; refusals with nothing written.
- t_mna: each element's sign and gain against hand solutions; RC, RL, RLC and coupled-coil responses, a diode rectifier
  and a buck converter against closed forms or bracketed roots; the steppers' order, also with unequal steps; switch
  events; charge, current and energy balances; step control and retries; junction currents down to 1e-18 A and
  junctions floating at 100 kV; floating islands, loops of voltage sources, sources that set each other, islands only a
  control terminal sees and complete coupling refused, each with its reason; the sparse solve against the dense one.
- t_xsec: exact lines inside their brackets: coaxes of regular polygons (their own conformal radii), two wires in a
  round shield (by line charges and images) and in open air (acosh), two dielectric layers, a tube that floats or is
  grounded, strips between planes (single, even and odd, by elliptic integrals), microstrips beside the fits; symmetry,
  positive definiteness, rows that sum to zero, L C0 = mu0 eps0, superposition on another mesh, floating nets by the Schur
  complement; tiles with gaps of rounding size, priorities, places and sizes from 1e-9 to 1e40; a wire behind a shell of
  permittivity down to 1e-20 with a window; each triangle's share positive and their sum the distance between the bounds;
  the order observed at corners; a strip drawn as 80 tiles of one body, with zeros watched behind each array; permittivities
  of 10 to 1e6 beside 1 in a drawing of narrow parts; films of 1e-3 to 1e-5 of a bar against their own capacitance; two nets
  1e6 times nearer to each other than to a third; every refusal, a wire whose corners snap would make one among them; memory
  refused at each place it is asked for.
- t_ubudget: the JCGM end gauge and impedance examples, signed correlated contributions, finite degrees
  of freedom, exact linear and curved models, seeded draws, empirical coverage and refusal atomicity.
- t_sens: the Ishigami and Sobol g functions' exact indices, additive and pure-interaction models, groups, several
  outputs, four input laws, quantile bands, intervals equal to a bootstrap over whole scrambles done in the test, the
  seeds' effects; Morris screening of 64 inputs; failed and non-finite runs, constant outputs and outputs that vary by
  rounding alone refused.
- t_conv: orders 1, 2 and 4 with unequal ratios and both signs, a mixed series, spacings and values at the ends of the
  double range; the band holds the limit for rounded series down to changes of a few steps (23,760 series); oscillation,
  divergence, rounding, range and bad input told apart with the output untouched.
- t_change: the chart's three statistics and their probabilities worked by hand, a correlated case at uneven gaps, a
  missing reading, the robust scale, refusals. t_change_batch: cuts and bounds worked by hand; every partition of 72 small
  records enumerated; a fitted line's cost with two readings down to 1e-15 s apart against a direct sum. t_change_sensor:
  each kind of fault and its probability, quiet and noisy codes, rails, gaps, scan against stream, refusals.
- t_regr: exact inputs that once gave wrong results, hangs or overflows in mk_ovl, mk_dec, mk_graft, mk_geom and mk_sdf;
  calls that could hang run in a child process under a CPU limit.
- t_hooks: rows that replace a library call for the headers they include: malloc failing at each of `mk_fft3_c`'s
  allocations (refused, the data untouched), malloc(0) NULL for the empty integrators and solvers, malloc's memory
  filled with 0xA5 under a negative crush threshold (`mk_sepvol` hands back its input), memcpy ending a child at
  `mk_snet_build`'s first pass with INT_MAX iterations, and `mk_rvar`'s draws fixed for beta, Dirichlet and gamma at
  shapes and scales past the range.
- t_par: with `-fopenmp`, the threaded calls listed in t_par.c at 1, 2 and 12 threads (distance transforms, GMRES, the
  AMG build and reductions among them), batches against single calls, and BITS hashes.

No test reaches the NaN guard in `mk_bdf_step`'s error norm with a finite value after the NaN (its Newton change
spreads a NaN to every component, so no input shows it), the rule in `mk_graft_init` that puts a vertex just
off the seam on its neighbours' side (planted fault 372, which changes results only on large meshes), or `mk_refit`'s
margin on carrying a node's inside state (planted fault 423: without it, a node within rounding of a face on a tile's
face can take one sign in one tile and the other in its neighbour, and the surface opens there; seen once in a
30,000-triangle part at h 0.1 mm). `mk_cut`'s `MK_CUT_SPLIT` is reached by large snaps,
points at the surface and a loop's side holding two regions (rows in t_cut and the fuzz harness).

## References

The rules of degree 9, 11, 13, 17 and 19 in `mk_hexq.h` equal those published by Witherden and Vincent and by Diallo and
Worku (references below); they were found independently by the search in `test/search_hexq.c`, and those of degree 7, 15
and 21 are new.

- Rational sampling and quadrature. Crochiere & Rabiner (1981), pp. 310–311. Rabiner & Schafer
  (1974), pp. 364–365. Boashash (1992), part 2, p. 542.
- Endpoint matching and angle resampling. Gustafsson (1996), pp. 988–992. Munck & Fyfe (1991),
  pp. 57–58. For H1 and H2 see Herlufsen (1984), *Dual Channel FFT Analysis (Part I)*, p. 27.
- Frequency stability. IEEE Std 1139-2022, pp. 22–25, 35 and 40–44. Riley (2008), *Handbook of
  Frequency Stability Analysis*, NIST SP 1065, pp. 15–17 and 43–44.
- WGS 84 axes and station coordinates are in NGA.STND.0036 (2014), Tables 2.2, 2.3 and 3.1. Torge and Müller,
  *Geodesy*, fourth edition (2012), pp. 97–99, give the Cartesian coordinates and the local ellipsoidal frame.
- T. Vincenty, *Direct and inverse solutions of geodesics on the ellipsoid with application of nested equations*
  (1975), pp. 88–90. C. F. F. Karney, *Algorithms for geodesics* (2013), Tables 2–4, gives reference paths.
- C. F. F. Karney, *Transverse Mercator with an accuracy of a few nanometers* (2011), equations 29, 35 and 36.
  NGA.STND.0037 (2014), pp. 2-2–2-6, defines UTM. NGA's *UTM and UPS Coordinates*, pp. 4–5, and J. R. Clynch,
  *UTM and UPS* (2003), p. 6, give worked coordinates.
- CSS Electronics, *CAN Bus — The Ultimate Guide* (2023), pp. 94–95 and 98, illustrates DBC message and
  signal grammar, byte order, scaling and multiplexing.
- mk_speig.h: A. V. Knyazev (2001), “Toward the optimal preconditioned eigensolver,” Algorithm 5.1, p. 527.
  [SIAM Journal on Scientific Computing](https://doi.org/10.1137/S1064827500366124)
- mk_turing.h: A. M. Turing (1952), “The chemical basis of morphogenesis,” pp. 47–51. J. D. Murray (2003),
  Mathematical Biology II, 3rd ed., pp. 76–77 and 83–87. A. Gierer and H. Meinhardt (1972), “A theory of biological
  pattern formation,” p. 33. P. K. Maini, D. L. Benson and J. A. Sherratt (1992), “Pattern formation in
  reaction-diffusion models with spatially inhomogeneous diffusion coefficients,” p. 203.
- mk_vec.h: Shepperd 1978, "Quaternion from rotation matrix".
- mk_rng.h: Blackman and Vigna 2021, "Scrambled linear pseudorandom number generators" (xoshiro256**). Steele, Lea and
  Flood 2014, "Fast splittable pseudorandom number generators" (splitmix64). Box and Muller 1958, "A note on the
  generation of random normal deviates". Neumaier 1974, "Rundungsfehleranalyse einiger Verfahren zur Summation endlicher
  Summen".
- mk_stats.h: Hoare 1961, "Algorithm 65: Find". Hyndman and Fan 1996, "Sample quantiles in statistical packages".
  Welford 1962, "Note on a method for calculating corrected sums of squares and products". Chan, Golub and LeVeque 1983,
  "Algorithms for computing the sample variance: analysis and recommendations" (shifted data, pairwise merge).
- mk_corr.h: Pearson 1896, "Mathematical contributions to the theory of evolution. III. Regression, heredity, and
  panmixia". Spearman 1904, "The proof and measurement of association between two things". Theil 1950, "A
  rank-invariant method of linear and polynomial regression analysis". Sen 1968, "Estimates of the regression
  coefficient based on Kendall's tau" (JASA 63). West 1979, "Updating mean and variance estimates: an improved method"
  (CACM 22). Chan, Golub and LeVeque 1983 (the centred sums' correction); Neumaier 1974 (the sums, through mk_rng.h).
  Frisch and Waugh 1933, "Partial time regressions as compared with individual trends", and Lovell 1963, "Seasonal
  adjustment of economic time series and multiple regression analysis" (a coefficient's variance from its column's
  residual on the others).
- mk_rvar.h: Marsaglia and Tsang 2000, "A simple method for generating gamma variables" (ACM TOMS 26). Hörmann 1993,
  "The transformed rejection method for generating Poisson random variables" (Insurance: Mathematics and Economics 12;
  PTRS). Hörmann 1993, "The generation of binomial random variates" (J. Statist. Comput. Simul. 46; BTRS). Loader 2000,
  "Fast and accurate computation of binomial probabilities" (the log densities). Devroye 1986, "Non-Uniform Random
  Variate Generation" (inversion; beta and Dirichlet from gamma).
- mk_sobol.h: Sobol 1967, "On the distribution of points in a cube and the approximate evaluation of integrals", USSR
  Computational Mathematics and Mathematical Physics 7(4). Sobol 1976, "Uniformly distributed sequences with an
  additional uniform property" (property A). Antonov and Saleev 1979, "An economic method of computing
  LP-tau-sequences" (the Gray-code order). Bratley and Fox 1988, "Algorithm 659: implementing Sobol's quasirandom
  sequence generator" (the recurrence). Joe and Kuo 2003, "Remark on Algorithm 659", and 2008, "Constructing Sobol
  sequences with better two-dimensional projections", SIAM Journal on Scientific Computing 30(5) (the idea of choosing
  direction numbers by the t-values of two-dimensional projections; the numbers, the measure and the search here are the
  kit's own). Matousek 1998, "On the L2-discrepancy for anchored
  boxes", Journal of Complexity 14(4) (the random linear scramble). Owen 1995, "Randomly permuted (t, m, s)-nets and
  (t, s)-sequences", and Owen 2003, "Variance with alternative scramblings of digital nets". Halton 1960, "On the
  efficiency of certain quasi-random sequences of points in evaluating multi-dimensional integrals", Numerische
  Mathematik 2. Genz 1984, "Testing multidimensional integration routines" (the test integrands).
- mk_interp.h: Fritsch and Butland 1984, "A method for constructing local monotone piecewise cubic interpolants".
- mk_symeig.h: Golub and Van Loan 2013, "Matrix Computations", fourth edition, section 8.3 (Householder
  tridiagonalization, the symmetric QR step); the implicit QL step as in EISPACK's tql2 (Smith et al. 1976, "Matrix
  Eigensystem Routines: EISPACK Guide").
- mk_svd.h: Golub and Kahan 1965, "Calculating the singular values and pseudo-inverse of a matrix". Golub and Reinsch
  1970, "Singular value decomposition and least squares solutions". Golub and Van Loan 2013, section 8.6.
- mk_band.h: Golub and Van Loan 2013, section 4.3 (banded systems).
- mk_zlin.h: Higham 1988, "FORTRAN codes for estimating the one-norm of a real or complex matrix, with applications to
  condition estimation" (the inverse-norm estimate). Golub and Van Loan 2013, "Matrix Computations", fourth edition
  (pivoted LU, Cholesky, column-pivoted QR).
- mk_eig.h: Francis 1962, "The QR transformation, a unitary analogue to the LR transformation", part 2. Golub and Van
  Loan 2013, section 7.5 (the Hessenberg QR iteration). Demmel and Veselić 1992, "Jacobi's method is more accurate than
  QR" (one-sided Jacobi, here with complex rotations).
- mk_ozaki.h: Ozaki, Uchino and Imamura 2025, "Ozaki scheme II: a GEMM-oriented emulation of floating-point matrix
  multiplication using an integer modular technique", arXiv:2504.08009. Mazumder, Calotoiu and Hoefler 2026, "FP64 is
  all you want, INT8 is all you need, FP4/6/8 is all you have", arXiv:2609.37693, sections III-C, III-E and IV-C (the
  window P > K 2^107 the channel table meets).
- mk_fft.h: Cooley and Tukey 1965, "An algorithm for the machine calculation of complex Fourier series". `mk_fftm` uses
  Stockham's self-sorting form, and for a large prime factor Bluestein 1970, "A linear filtering approach to the
  computation of discrete Fourier transform" (the chirp z).
- mk_fftv.h: the passes are `mk_fftm`'s (Stockham's self-sorting form, as described by Cochran et al. 1967, "What is the
  fast Fourier transform?", Proc. IEEE 55(10); Bluestein 1970 for a large prime factor), with a radix-8 pass and vector lanes along the
  batch and along the transforms. Frigo and Johnson 2005, "The design and implementation of FFTW3" (Proc. IEEE 93(2)), for FFTW, the
  comparison.
- mk_spec.h: Welch 1967, "The use of fast Fourier transform for the estimation of power spectra: a method based on time
  averaging over short, modified periodograms". Harris 1978, "On the use of windows for harmonic analysis with the
  discrete Fourier transform" (Blackman-Harris).
- mk_dsp.h: Bristow-Johnson, "Cookbook formulae for audio EQ biquad filter coefficients" (the Audio EQ Cookbook; the
  lowpass, highpass, bandpass of 0 dB peak gain, peaking and low shelf with its slope S). IEC 61672-1:2013,
  "Electroacoustics - Sound level meters - Part 1: Specifications", Annex E (the A-weighting's poles) and Table 3 (its
  values; the test's are quoted from memory, unchecked against the standard's text, and agree with Annex E's formula
  within 0.05 dB). Kaiser 1974, "Nonrecursive digital filter design using the I0-sinh window function" (the window,
  and Kaiser's estimates of ripple and transition width). Schroeder and Logan 1961, "Colorless artificial reverberation"
  (the comb allpass). Laakso, Valimaki, Karjalainen and Laine 1996, "Splitting the unit delay" (Lagrange interpolation
  for fractional delay).
- mk_smooth.h: Savitzky and Golay 1964, "Smoothing and differentiation of data by simplified least squares procedures",
  Analytical Chemistry 36(8); Gorry 1990, "General least-squares smoothing and differentiation by the convolution
  (Savitzky-Golay) method", Analytical Chemistry 62(6) (the Gram-polynomial weights at any place in the window).
- mk_quad.h: Piessens, de Doncker-Kapenga, Überhuber and Kahaner 1983, "QUADPACK: a subroutine package for automatic
  integration" (the Gauss-Kronrod 7-15 constants). Radon 1948, "Zur mechanischen Kubatur" (7-point triangle rule).
  Keast 1986, "Moderate-degree tetrahedral quadrature formulas".
- mk_hexq.h: Hammer and Stroud 1958, "Numerical evaluation of multiple integrals II", Mathematical Tables and Other Aids
  to Computation 12(64) (the 14-point rule of degree 5). The rules of degree 7 to 21 are this kit's own solutions of the
  moment equations (`test/search_hexq.c`, `test/gen_hexq.c`); no published table is used. Earlier symmetric rules on the
  hexahedron: Witherden and Vincent 2015, "On the identification of symmetric quadrature rules for finite element
  methods", Computers & Mathematics with Applications 69(10); Diallo and Worku 2026, "High-order symmetric positive
  interior quadrature rules on two and three dimensional domains", arXiv:2601.14488. Marquardt 1963, "An algorithm for
  least-squares estimation of nonlinear parameters", Journal of the Society for Industrial and Applied Mathematics
  11(2).
- mk_fem.h: Meyer, Desbrun, Schröder and Barr (2003), “Discrete Differential-Geometry Operators for Triangulated
  2-Manifolds,” §3. Chen, “Programming of Finite Element Methods in MATLAB,” §§3–4.
- mk_sbdf.h: Ascher, Ruuth and Wetton (1995), “Implicit-Explicit Methods for Time-Dependent Partial Differential
  Equations,” pp. 801 and 803, equations (13) and (17).
- mk_etdrk4.h: Cox and Matthews (2002), “Exponential Time Differencing for Stiff Systems.”
  Kassam and Trefethen (2005), “Fourth-Order Time-Stepping for Stiff PDEs,” pp. 1219–1221 and 1224.
- mk_ode.h: Dormand and Prince 1980, "A family of embedded Runge-Kutta formulae". Shampine and Reichelt 1997, "The
  MATLAB ODE suite" (ode23s). Hairer and Wanner 1996, "Solving Ordinary Differential Equations II" (the Robertson
  reference in the tests).
- mk_bdf.h: Shampine and Reichelt 1997, "The MATLAB ODE suite" (the NDFs and BDFs in backward differences on a
  quasi-constant step, the interpolation of the differences, the first step). Klopfenstein 1971, "Numerical
  differentiation formulas for stiff systems of ordinary differential equations" (the NDFs). Hindmarsh 1983, "ODEPACK,
  a systematized collection of ODE solvers" (LSODE's Newton test, 0.5 / (k + 2)). The tests' problems: Prothero and
  Robinson 1974, "On the stability and accuracy of one-step methods for solving stiff systems of ordinary differential
  equations"; Mazzia and Magherini 2008, "Test set for initial value problem solvers", release 2.4 (the reference
  values); Robertson 1966, "The solution of a set of reaction rate equations"; Schäfer 1975, "A new approach to explain
  the 'high irradiance responses' of photomorphogenesis on the basis of phytochrome" (HIRES); Field and Noyes 1974,
  "Oscillations in chemical systems. IV. Limit cycle behavior in a model of a real chemical reaction" (the Oregonator);
  Enright, Hull and Lindberg 1975, "Comparing numerical methods for stiff systems of O.D.E:s" (E5); Verwer 1994,
  "Gauss-Seidel iteration for stiff ODEs from chemical kinetics" (the pollution model); Hairer and Wanner 1996,
  "Solving Ordinary Differential Equations II" (Van der Pol's scaled form).
- mk_opt.h: Nelder and Mead 1965, "A simplex method for function minimization". Lagarias, Reeds, Wright and Wright 1998,
  "Convergence properties of the Nelder-Mead simplex method in low dimensions". Levenberg 1944, "A method for the
  solution of certain non-linear problems in least squares". Marquardt 1963, "An algorithm for least-squares estimation
  of nonlinear parameters". Moré 1978, "The Levenberg-Marquardt algorithm: implementation and theory" (the scaling).
  Nocedal 1980, "Updating quasi-Newton matrices with limited storage". Nocedal and Wright 2006, "Numerical
  Optimization", Algorithms 3.5 and 3.6 (the strong-Wolfe line search). Hansen 2016, "The CMA evolution strategy: a
  tutorial". Moré, Garbow and Hillstrom 1981, "Testing unconstrained optimization software" (test problems).
- mk_bopt.h: Byrd, Lu, Nocedal and Zhu 1995, "A limited memory algorithm for bound constrained optimization" (the
  generalized Cauchy point, the compact limited-memory form and the direct primal subspace step). Zhu, Byrd, Lu and
  Nocedal 1997, "Algorithm 778: L-BFGS-B". Morales and Nocedal 2011, "Remark on Algorithm 778" (the projected subspace
  step). Hansen, the cma package for Python, BoxConstraintsLinQuadTransformation (the box transformation and its
  margin). Hock and Schittkowski 1981, "Test Examples for Nonlinear Programming Codes" (problems 2, 4, 5, 38, 45, 110).
  Moré, Garbow and Hillstrom 1981 (Rosenbrock, Wood, Penalty I).
- mk_root.h: Brent 1973, "Algorithms for Minimization without Derivatives", chapters 4 (zero) and 5 (localmin); the
  ALGOL procedures as translated in netlib's zeroin.f and fmin.f. Dekker 1969, "Finding a zero by means of successive
  linear interpolation".
- mk_dist.h: Wichura 1988, "Algorithm AS 241: The percentage points of the normal distribution", Applied Statistics 37,
  477-484 (PPND16). DLMF 5.7.3 (the series of log Gamma(1 + z) in zeta(k) - 1), 5.11 (Stirling's series), 8.9.2 (the
  incomplete gamma's continued fraction, here in its even contraction), 8.17.22 (the incomplete beta's continued
  fraction, and 8.17.4 for the switch to I_{1-x}(b, a)). Lentz 1976, "Generating Bessel functions in Mie scattering
  calculations using continued fractions"; Thompson and Barnett 1986, "Coulomb and Bessel functions of complex arguments
  and order" (the modified Lentz algorithm). Wilson and Hilferty 1931, "The distribution of chi-square" (the quantiles'
  start). Abramowitz and Stegun 1964, 26.7.5 (Cornish-Fisher for t, the start) and 26.7.3-4 (the closed forms the
  tests' references use).
- mk_sparse.h: Hestenes and Stiefel 1952, "Methods of conjugate gradients for solving linear systems". Meijerink and
  van der Vorst 1977, "An iterative solution method for linear systems of which the coefficient matrix is a symmetric
  M-matrix" (IC(0)). Manteuffel 1980, "An incomplete factorization technique for positive definite linear systems" (the
  diagonal shift). van der Vorst 1992, "Bi-CGSTAB: a fast and smoothly converging variant of Bi-CG for the solution of
  nonsymmetric linear systems".
- mk_krylov.h: Saad and Schultz 1986, "GMRES: a generalized minimal residual algorithm for solving nonsymmetric linear
  systems". Saad 2003, "Iterative Methods for Sparse Linear Systems", second edition (Chebyshev acceleration).
- mk_amg.h: Vanek, Mandel and Brezina 1996, "Algebraic multigrid by smoothed aggregation for second and fourth order
  elliptic problems". Adams, Brezina, Hu and Tuminaro 2003, "Parallel multigrid smoothing: polynomial versus
  Gauss-Seidel" (the Chebyshev smoother).
- mk_ilu.h: Meijerink and van der Vorst 1977, "An iterative solution method for linear systems of which the coefficient
  matrix is a symmetric M-matrix" (incomplete factorization, its existence for M-matrices). Watts 1981, "A conjugate
  gradient-truncated direct method for the iterative solution of the reservoir simulation pressure equation" (levels of
  fill). Saad 2003, "Iterative Methods for Sparse Linear Systems", second edition, section 10.3 (Algorithm 10.4, ILU(0)
  in the IKJ order; Definition 10.5 and Algorithm 10.5, ILU(p)). Saad 1994, "ILUT: a dual threshold incomplete LU
  factorization". Manteuffel 1980, "An incomplete factorization technique for positive definite linear systems" (the
  shift). Kershaw 1978, "The incomplete Cholesky-conjugate gradient method for the iterative solution of systems of
  linear equations" (a matrix on which IC(0) breaks down). Cuthill and McKee 1969, "Reducing the bandwidth of sparse
  symmetric matrices"; George 1971, "Computer implementation of the finite element method" (the order reversed); George
  and Liu 1979, "An implementation of a pseudoperipheral node finder". Chow and Saad 1997, "Experimental study of ILU
  preconditioners for indefinite matrices" (|(L U)^-1 e| as the measure of an unstable factor).
- mk_geom.h: Ericson 2005, "Real-Time Collision Detection", section 5.1.5 (closest point on a triangle) and section 5.1.9, pp. 148–151 (two segments). Woop, Benthin
  and Wald 2013, "Watertight ray/triangle intersection". Jeannerod, Louvet and Muller 2013, "Further analysis of Kahan's
  algorithm for the accurate computation of 2 x 2 determinants" (a*b - c*d). Möller and Trumbore 1997, "Fast, minimum
  storage ray-triangle intersection" (the strict edge test). Wald 2007, "On fast construction of SAH-based bounding
  volume hierarchies" (binned SAH). Van Oosterom and Strackee 1983, "The solid angle of a plane triangle" (winding
  number).
- mk_wind.h: Barill, Dickson, Schmidt, Levin and Jacobson 2018, "Fast winding numbers for soups and clouds", ACM
  Transactions on Graphics 37(4), 10.1145/3197517.3201337 (the expansions about the area-weighted centroid, the far
  rule and beta 2). Jacobson, Kavan and Sorkine-Hornung 2013, "Robust inside-outside segmentation using generalized
  winding numbers", ACM Transactions on Graphics 32(4), 10.1145/2461912.2461916 (the winding number of open and
  overlapping meshes as an inside test). Van Oosterom and Strackee 1983, "The solid angle of a plane triangle", IEEE
  Transactions on Biomedical Engineering BME-30(2), 125-126, 10.1109/TBME.1983.325207. The error bound is derived in
  the header's top comment from Legendre's expansion of 1/|x - y|.
- mk_sdf.h: Batty 2007, SDFGen (exact distances in a band, then sweeps; sign by ray parity). The winding number is
  mk_geom.h's.
- mk_snet.h: Gibson 1998, "Constrained elastic surface nets: generating smooth surfaces from binary segmented data".
  Taubin 1995, "A signal processing approach to fair surface design".
- mk_hhd.h: Bhatia, Norgard, Pascucci and Bremer 2013, "The Helmholtz-Hodge decomposition: a survey".
  Longuet-Higgins and Prazdny 1980, "The interpretation of a moving retinal image" (the tests' camera flow).
- mk_dec.h: Garland and Heckbert 1997, "Surface simplification using quadric error metrics". Dey, Edelsbrunner, Guha
  and Nekhayev 1999, "Topology preserving edge contraction" (the link condition).
- mk_graft.h: Freudenthal 1942, "Simplizialzerlegungen von beschränkter Flachheit" (six tetrahedra a cube).
- mk_vcache.h: Forsyth 2006, "Linear-speed vertex cache optimisation" (the scores and their constants). Hoppe 1999,
  "Optimization of mesh locality for transparent vertex caching" (ACMR under a FIFO cache).
- mk_lod.h, mk_lod_mesh.h, mk_lod_pack.h: Garland and Heckbert 1997, "Surface simplification using quadric error
  metrics" (the quadrics, through mk_dec.h). Johnson and Cohen 2001, "Spatialized normal cone hierarchies" (each
  cluster's sphere and cone). Meyer, Süßmuth, Sußner, Stamminger and Greiner 2010, "On floating-point normal vectors"
  (the octahedral encoding of normals). The pack's format is in LOD_FORMAT.md.
- mk_lod_sha256.h: NIST 2015, FIPS 180-4, "Secure Hash Standard", sections 4 to 6.
- mk_sha.h: NIST 2015, FIPS 180-4, "Secure Hash Standard". Gulley et al. (2013), "Intel SHA Extensions: New
  Instructions Supporting the Secure Hash Algorithm on Intel Architecture Processors".
- mk_text.h: Yergeau (2003), RFC 3629, "UTF-8, a transformation format of ISO 10646". Josefsson (2006), RFC 4648,
  "The Base16, Base32, and Base64 Data Encodings".
- mk_zlib.h: Deutsch & Gailly (1996), RFC 1950, "ZLIB Compressed Data Format Specification version 3.3".
  Deutsch (1996), RFC 1951, "DEFLATE Compressed Data Format Specification version 1.3". Deutsch (1996), RFC 1952,
  "GZIP file format specification version 4.3". Kounavis & Berry (2005), "A Systematic Approach to Building High
  Performance Software-Based CRC Generators" (CRC-32 eight bytes at a time).
- mk_reg.h: Horn 1987, "Closed-form solution of absolute orientation using unit quaternions". Kabsch 1976, "A solution
  for the best rotation to relate two sets of vectors". Umeyama 1991, "Least-squares estimation of transformation
  parameters between two point patterns". Besl and McKay 1992, "A method for registration of 3-D shapes". Chen and
  Medioni 1992, "Object modelling by registration of multiple range images" (point to plane). Chetverikov, Svirko,
  Stepanov and Krsek 2002, "The trimmed iterative closest point algorithm".
- mk_hull2.h: Andrew 1979, "Another efficient algorithm for convex hulls in two dimensions". Shewchuk 1997,
  "Adaptive precision floating-point arithmetic and fast robust geometric predicates" (the filter's error bound,
  Grow-Expansion). Kettner, Mehlhorn, Pion, Schirra and Yap 2008, "Classroom examples of robustness problems in
  geometric computations" (the near-degenerate test inputs).
- mk_poly2.h: Martínez, Rueda and Feito 2009, "A new algorithm for computing Boolean operations on polygons" (the
  subdivision and selection of edges). The predicates, areas and the triangulation's tests are exact integer and
  rational determinants.
- mk_geod.h: Dijkstra 1959, "A note on two problems in connexion with graphs". Kimmel and Sethian 1998, "Computing
  geodesic paths on manifolds" (fast marching on triangulated surfaces).
- mk_rate.h: Arrhenius 1889, "Über die Reaktionsgeschwindigkeit bei der Inversion von Rohrzucker durch Säuren". Andrade
  1930, "The viscosity of liquids". Williams, Landel and Ferry 1955, "The temperature dependence of relaxation mechanisms
  in amorphous polymers and other glass-forming liquids". Walther 1928, "The variation of viscosity with temperature";
  ASTM D341, "Viscosity-temperature equations and charts for liquid petroleum or hydrocarbon products".
- mk_grav.h: 3rd CGPM 1901, Declaration 2 (standard gravity), as in the BIPM SI Brochure, 9th edition, Appendix 1.
  NIMA 2000, "Department of Defense World Geodetic System 1984", TR8350.2, 3rd edition, Amendment 1 (the defining
  constants, the normal potential and the normal gravity formula).
- mk_dct.h: Makhoul 1980, "A fast cosine transform in one and two dimensions" (types II and III). Frigo and Johnson
  2005, "The design and implementation of FFTW3" (the definitions and their factors).
- mk_poisson.h: Hockney 1965, "A fast direct solution of Poisson's equation using Fourier analysis".
- mk_jac.h: Dennis and Schnabel 1983, "Numerical Methods for Unconstrained Optimization and Nonlinear Equations",
  section 5.4 (the step, and dividing by the step the arithmetic takes).
- mk_edt.h: Felzenszwalb and Huttenlocher 2012, "Distance transforms of sampled functions" (Theory of Computing 8,
  the lower envelope of parabolas).
- mk_path.h: Hart, Nilsson and Raphael 1968, "A formal basis for the heuristic determination of minimum cost paths"
  (A*). Dijkstra 1959, "A note on two problems in connexion with graphs". Sturtevant 2012, "Benchmarks for grid-based
  pathfinding" (the octile distance). Daniel, Nash, Koenig and Felner 2010, "Theta*: any-angle path planning on grids"
  (A* with post-smoothing). Amanatides and Woo 1987, "A fast voxel traversal algorithm for ray tracing" (the traversal;
  here in integers, corner points exact). Felzenszwalb and Huttenlocher 2012 (the clearance, through mk_edt.h).
- mk_fdtd.h: Yee 1966, "Numerical solution of initial boundary value problems involving Maxwell's equations in
  isotropic media". Roden and Gedney 2000, "Convolution PML (CPML): an efficient FDTD implementation of the CFS-PML for
  arbitrary media" (the absorbing layers). Piket-May, Taflove and Baron 1994, "FD-TD modeling of digital signal
  propagation in 3-D circuits with passive and active loads" (loads in the field update).
- mk_fdtd_disp.h, mk_fdtd_ade.h, mk_fdtd_sibc.h: Joseph, Hagness and Taflove 1991, "Direct integration of Maxwell's
  equations in linear dispersive media with absorption for scattering and propagation of femtosecond electromagnetic
  pulses". Djordjević, Biljić, Likar-Smiljanić and Sarkar 2001, "Wideband frequency-domain characterization of FR-4
  and time-domain causality" (the wideband dielectric). Leontovich 1948 (the surface impedance of a good conductor).
- mk_fdtd_auto.h and its parts: Yee 1966 (the phase of the staggered grid); Roden and Gedney 2000 (the absorbing layers'
  grading); Farjadpour et al. 2006, "Improving accuracy by subpixel smoothing in the finite-difference time domain"
  (the tangential permittivity at an interface); Barill et al. 2018, "Fast winding numbers for soups and clouds" (inside
  a mesh, through mk_wind.h). Its tests: Hammerstad and Jensen 1980, "Accurate models for microstrip computer-aided
  design"; Kirschning and Jansen 1982, "Accurate model for effective dielectric constant of microstrip with validity up
  to millimetre-wave frequencies".
- mk_nf2ff.h: Love 1901, "The integration of the equations of propagation of electric waves" (the closed-surface
  equivalence).
- mk_mom.h: Rao, Wilton and Glisson 1982, "Electromagnetic scattering by surfaces of arbitrary shape" (the two-triangle
  current basis). Wilton et al. 2020 (the singular static potentials of a triangle). Mautz and Harrington 1977 (the
  combined field's uniqueness).
- mk_mie.h: Mie 1908, "Beiträge zur Optik trüber Medien, speziell kolloidaler Metallösungen".
- mk_mqs.h: the NIST Digital Library of Mathematical Functions, chapter 19 (K and E by the arithmetic-geometric mean:
  19.8.1, 19.8.5, 19.8.6). Simpson, Lane, Immer and Youngquist, NASA/TM-2013-217919, "Simple analytic expressions for
  the magnetic field of a circular current loop" (eqs. 12-14). Rosa and Grover 1912, "Formulas and tables for the
  calculation of mutual and self-inductance", p. 6 (Maxwell's coaxial rings). Rosa 1908, "The self and mutual
  inductances of linear conductors", pp. 305-306 (straight wires). Ruehli 1974, "Equivalent circuit models for
  three-dimensional multiconductor systems" (partial inductances in a network). Carson 1926, "Wave propagation in
  overhead wires with ground return", eqs. 27-31 (a wire over conducting ground, the uniform case of the form here).
- mk_mom_layer.h and its parts: Rautio and Harrington 1987, "An electromagnetic time-harmonic analysis of shielded
  microstrip circuits". Itoh 1980, "Spectral domain immitance approach for dispersion characteristics of generalized
  printed transmission lines" (the layers' response). Rautio 1991, "A de-embedding algorithm for electromagnetics"
  (double-delay calibration).
- mk_net.h: Kurokawa 1965, "Power waves and the scattering matrix". Marks and Williams 1992, "A general waveguide
  circuit theory" (pseudo-waves). Bockelman and Eisenstadt 1995, "Combined differential and common-mode scattering
  parameters: theory and simulation".
  Marks 1991, "A multiline method of network analyzer calibration", pp. 1206–1209, for two lengths.
- mk_touchstone.h: IBIS Open Forum, "Touchstone File Format Specification", version 2.0, and the version 1.1 rules in
  version 2.1.
- mk_tline.h: Cohn 1954, "Characteristic impedance of the shielded-strip transmission line". Schneider 1969, "Microstrip
  lines for microwave integrated circuits". Wells 1996, "Modeling of shielded microstrip transmission lines". Kirschning
  and Jansen 1984, "Accurate wide-range design equations for the frequency-dependent characteristic of parallel coupled
  microstrip lines" (equations 3, 4, 8 and 9, the static modes). Brandão Faria 2009 (the sign of their fit's mutual
  capacitance).
  Kirschning and Jansen 1982, "Accurate model for effective dielectric constant of microstrip with validity up to
  millimetre-wave frequencies", pp. 272–273. Hammerstad and Jensen 1980, "Accurate models for microstrip
  computer-aided design", p. 408, Eq. (33), for the mixed-dielectric loss.
- mk_xsec.h: Bertrand and Boffi 2019, "The Prager-Synge theorem in reconstruction based a posteriori error estimation",
  arXiv 1907.00440, pp. 3-6 (the two bounds and the distance between the two fields, theorems 2.1 and 2.2, after Prager
  and Synge 1947). Simpson and Rivara 2006, "Geometrical mesh improvement properties of Delaunay terminal edge refinement",
  University of Waterloo CS-2006-16, and Bedregal and Rivara 2015, "New results on LEPP-Delaunay algorithm for quality
  triangulations", p. 2 (the path of longer edges, the insertion of its last edge's middle).
- mk_vfit.h and its parts: Gustavsen and Semlyen 1999, "Rational approximation of frequency domain responses by vector
  fitting". Gustavsen 2006, "Improving the pole relocating properties of vector fitting" (relaxed relocation).
  Grivet-Talocia 2004, "Passivity enforcement via perturbation of Hamiltonian matrices".
- mk_flow.h uses the Moody chart in White, reproduced in Clifford et al., An Introduction to Mechanical Engineering,
  Part 2, pp. 26–30, and Crane TP-410, corrected Example 7-3. Gas flow follows NACA Report 1135, pp. 616 and 633.
  Liquid vapor onset follows SAMSON, Cavitation in Control Valves, pp. 15–16. The water-hammer reference is the USDA
  National Engineering Handbook, Part 623, ch. 11, pp. 11-109–110.
- mk_mna.h: Ho, Ruehli and Brennan 1975, "The modified nodal approach to network analysis". Jahn, Margraf, Habchi and
  Jacob, "Qucs technical papers" (sources, Newton tangents, charge and flux companions). Li and Liao 2022, "Stability of
  variable-step BDF2 and BDF3 methods", arXiv:2201.00527. Shampine and Reichelt 1997, "The MATLAB ODE suite" (the scaled
  error). Ferreira et al. 2015, "Comparative solutions of numerical oscillations in the trapezoidal method used by
  EMTP-based programs" (two backward-Euler half steps at a switch). Its test: Rogers 1999, "Understanding buck power
  stages in switchmode power supplies".
- mk_ubudget.h: JCGM 100:2008, sections 5.1–5.2 and G.4.1 and examples H.1–H.2.
  JCGM 101:2008, sections 6.4, 7.3–7.7 and 8.1 (input distributions, sampled moments, interval and comparison).
- mk_sens.h: Jansen 1999, "Analysis of variance designs for model output" (total effects). Saltelli et al. 2010,
  "Variance based sensitivity analysis of model output" (the design and the first-order estimator). L'Ecuyer, Nakayama,
  Owen and Tuffin 2023, "Confidence intervals for randomized quasi-Monte Carlo estimators" (whole scrambles resampled).
  Morris 1991, "Factorial sampling plans for preliminary computational experiments". Campolongo, Cariboni and Saltelli
  2007, "An effective screening design for sensitivity analysis of large models" (the mean of the effects' sizes).
- mk_conv.h: Roache 1994, "Perspective: a method for uniform reporting of grid refinement studies". Eça and Hoekstra
  2014, "A procedure for the estimation of the numerical uncertainty of CFD calculations based on grid refinement
  studies".
- mk_change.h: Shewhart 1926, "Quality control charts". Kelly, Bechtold and Siemiginowska 2009, arXiv:0903.5315 (a
  Gaussian process with an exponential correlation at uneven times). mk_change_sensor.h: Rapp, Dawson and Goyal 2019,
  arXiv:1811.06856 (a rounded Gaussian reading's probability). mk_change_batch.h: Jackson et al. 2005, "An algorithm for
  optimal partitioning of data on an interval"; Killick, Fearnhead and Eckley 2012, "Optimal detection of changepoints
  with a linear computational cost".
- mk_red.h: Neumaier 1974 (each lane's sum, through mk_rng.h); Knuth 1997, "The Art of Computer Programming", vol. 2,
  section 4.2.2 (the two-sum of the merges); Chan, Golub and LeVeque 1983 (the pairwise merge of means and variances).
- mk_dd.h: Knuth 1997, "The Art of Computer Programming", vol. 2 (two-sum); Dekker 1971, "A floating-point technique for
  extending the available precision", Numerische Mathematik 18 (fast two-sum, the product's error); Joldes, Muller and
  Popescu 2017, "Tight and rigorous error bounds for basic building blocks of double-word arithmetic", ACM Transactions
  on Mathematical Software 44(2), 10.1145/3121432 (Algorithms 4, 6, 7, 9, 12, 15, 17 and their bounds); Muller and
  Rideau 2022, "Formalization of double-word arithmetic, and comments on 'Tight and rigorous error bounds for basic
  building blocks of double-word arithmetic'", ACM TOMS 48(1), 10.1145/3484514 (the product's 4 u^2, Theorem 2.8; the
  sum's bound attained, Property 2.1); Lefèvre, Louvet, Muller, Picot and Rideau 2023, "Accurate calculation of
  Euclidean norms using double-word arithmetic", ACM TOMS 49(1), 10.1145/3568672 (SQRTDWtoDW, Algorithm 8, Theorem
  3.6); Ogita, Rump and Oishi 2005, "Accurate sum and dot product", SIAM Journal on Scientific Computing 26(6) (Dot2,
  compared).

## Licence

mathkit is licensed under the Mozilla Public License 2.0. The full text is in [LICENSE](LICENSE).
The rules of degree 9, 11, 13, 17 and 19 in `mk_hexq.h` equal those published by Witherden and Vincent and by Diallo and
Worku (references above); they were found independently by the search in `test/search_hexq.c`, and those of degree 7, 15
and 21 are new.

## Changes

1.35.0:
- `mk_zlib.h`, new: zlib, raw DEFLATE and gzip streams decoded and encoded, with Adler-32 and CRC-32, into fixed
  outputs or ones grown by the caller's own call, with no other allocation.
- `mk_sha.h`, new: SHA-256 and SHA-1, on the processor's SHA instructions when it has them. `mk_lod_sha256.h`'s calls
  now use it; every digest is the same. Rebuild every file that holds an `mk_lod_writer`: its hash state grew.
- `mk_text.h`, new: UTF-8 decoding and encoding that refuse every ill-formed sequence, and base64.
- Author references in README name the author.

1.34.0:
- `mk_vrd.h`, new: reaction-diffusion in a closed tetrahedral volume with outer exchange and inner membranes,
  per-region tensors, capacities and zero-order, first-order or Michaelis-Menten reactions; steady state, slowest
  decay rates, time runs and the time constant of a run's approach.
- `mk_tet.h`, new: tetrahedral volume meshes of a signed field or grid (uniform, graded, or with the published angle
  bounds), binary and simultaneous material interfaces, and angle and volume reports.
- `mk_tline.h`, `mk_net.h`, `mk_fdtd_auto*.h`: microstrip lines gain Kirschning–Jansen phase dispersion, substrate loss
  from the effective permittivity at frequency, propagation from two measured lengths (`mk_net_two_line`) and an
  optional fixed physical width for a lumped FDTD port (`port_widths`). Rebuild every file that shares an
  `mk_fdtd_auto_scene` or `mk_fdtd_auto`: both structs grew. Earlier calls give the same results.
- `mk_pack.h` and its parts `mk_pack_*.h`, new: lossless LZ4 and Zstandard frames (fast, fast optimal, balanced and
  archive levels) that standard readers decode, independently readable frames with random access, bounded
  streaming, dictionaries on reading, and an optional byte shuffle for arrays of 4- or 8-byte elements.
- `mk_raster2.h`, new: 2-D paths of lines and quadratic and cubic Bezier curves filled by the nonzero or even-odd rule
  or stroked (joins, caps, miter limit, dashes) to anti-aliased coverage from the exact area in each pixel.
- `test/t_sepvol.c` run away from the repository root prints a FAIL row naming the mesh file it cannot open and exits
  nonzero; it crashed there before. Its rows are otherwise unchanged.

1.33.1:
- Words only: the hexahedron rules' credit to the earlier published rules is a plain sentence instead of their
  licence notices; no number changed.

1.33.0:
- `mk_fdtd_run.h`, new: `mk_fdtd_run` advances many steps in one call, several per pass through memory, with each port's
  voltages in and currents out and any field components recorded. Fields agree with `mk_fdtd_step_ports` to rounding.
  Dispersive materials, loaded walls, ports along x or y and grids under 47 cells in y (48 rows of nodes) take the plain
  steps. `amps` may be `volts` itself.
- `mk_hexq.h`: the rules of degree 7 to 21 are found by `test/search_hexq.c` from the moment equations and made by
  `test/gen_hexq.c`. Those of degree 9, 11, 13, 17 and 19 came out equal to the published rules used before, every
  orbit within 1e-13 (one orbit of degree 9 differs in its last bits); degrees 7, 15 and 21 are other rules of the same
  counts, with new points and weights, so an integral's last digits (an inexact one's error) differ at those degrees.
  The calls, the degrees, the counts and the order of the points are as before; `MK_HEXQ_MAXPTS` stays 495. t_hexq's
  smooth integrand is checked to 1e-12 at degree 21 (was 1e-14) and one monomial of the next degree to be off by at
  least 1e-9 (was 1e-6).
  `mk_hex_map` on a cell folded to det J -1/256 at its corners r = s = 1 (the earlier fold example) now returns -1 at
  degree 15, whose points reach det J < 0 there, where it returned 0; the other rules still return 0.
- `mk_mmeas.h`, new: mass properties of closed triangle meshes (volume, area, center of mass, inertia and principal
  axes), nearest points and signed vertex distances, and bounded one-sided and symmetric Hausdorff distances with
  area-weighted mean and RMS distances.
- `mk_mrepair.h`, new: repair of triangle soups and indexed meshes (weld, clean, split fans, orient, fill holes,
  remove crossings by an exact union or a distance field), each repair call alone too, with a report of what changed
  and how far vertices moved.
- `mk_remesh.h`, new: isotropic remeshing to a uniform or per-vertex edge length (split, collapse, flip, tangential
  relaxation), creases and open boundaries kept. `mk_dec.h` and `mk_graft.h` share their collapse and face-split code
  with it; their calls give the same bytes.
- `mk_nfp.h`, new: exact no-fit and inner-fit maps of straight-sided parts and sheets with holes, on the signed 64-bit
  grid. `mk_poly2_bool.h` shares its arrangement code with it; its calls give the same bytes.
- `mk_fpack.h`, new: lossless and error-bounded storage of gridded fields (absolute or relative bounds), each block
  readable alone, with a replaceable byte coder.
- `mk_flat.h` and `mk_flat_topo.h`, new: `mk_flatten` makes a planar pattern of a triangle disk (conformal, then optional
  rigid steps), with each face's signed area ratio and angle change and each seam edge's length ratio, and says why a
  surface is not a disk.
- `mk_lod_pack.h`, with `mk_lod_precision.h`, new: a pack can hold an original-order indexed mesh at level 0, exact in
  binary32 or binary64 or quantized to 16-32 bits an axis with its measured largest displacement under a per-part
  tolerance (format revision 2, LOD_FORMAT.md; `mk_lod_pack_try_open` maps both revisions, `mk_lod_pack_open` still
  only revision 1). Clustered writers still write revision 1, the same bytes. The writer, pack and level-view structs
  grew: rebuild every file that shares one.
- `mk_locate.h`, new: finds planar locations consistent with a quorum of distance ranges and reports alternative groups
  of readings that can be left out.
- `mk_sobol.h`: the direction numbers are the kit's own: every primitive polynomial to degree 13 as before, with initial
  numbers from a search for small t-values of the two-dimensional projections (and three-dimensional ones in the first
  37 dimensions), each dimension keeping property A. `test/gen_sobol.c` is the search and regenerates the table from its
  seed; check.sh compares the header with it and searches part of it again. The calls, their arguments and a caller's
  table are as before, but the points from dimension 6 on differ from 1.32.0's: results that use `mk_sobol` in more than
  5 dimensions, or `mk_sens` with 3 or more inputs, change within their sampling error. The data notice of the old table
  goes with it.
- `mk_ubudget.h`, new: propagates named input uncertainties and correlations through a scalar model and compares
  the linear coverage interval with one obtained by seeded Monte Carlo sampling.
- `mk_fatigue.h`, new: fatigue under recorded or spectral loading and for welded details.
- `mk_frame.h`, new: three-dimensional frame and truss statics, P-delta equilibrium, elastic buckling,
  consistent-mass vibration modes and section-force recovery.
- `mk_ctrl.h`, with `mk_ctrl_system.h`, `mk_ctrl_freq.h` and `mk_ctrl_est.h`, new: sampled feedback control,
  linear-system analysis, state estimation and identification. `mk_corr.h` and `mk_opt.h`: explicit casts
  where Clang warned of float-to-double promotions, the same values.
- `mk_flow.h`, new: pressure and mass-flow networks of pipes, restrictions and pump curves on `mk_mna`. `mk_mna.h` gains
  `MK_MNA_PORT`, an element whose current law takes both terminal potentials; other elements and their results as before.
- `mk_dsp.h`, `mk_spec.h` and `mk_stats.h` grew: rational rate conversion, analytic signals, forward-backward
  filtering, angle resampling, the H2 frequency response and three Allan deviations with noise-type estimation.
  Their earlier calls are unchanged.
- `mk_earth.h`, `mk_utm.h` and `mk_can.h`, new: WGS 84 coordinates, local frames, UTM grid and surface distances,
  and integer CAN signals decoded and encoded from DBC definitions. `mk_grav.h` takes its WGS 84 axis and
  flattening from the new `MK_WGS84_A` and `MK_WGS84_F`, the same values.
- `mk_fdtd_ring.h`, `mk_fdtd_ring_scatter.h`, `mk_fdtd_metal.h` and `mk_fdtd_shield.h`, new: annular cable ports with
  reference-plane scattering, surface loss on inner metal, and two-sided foil and braid shields; `mk_fdtd.h`,
  `mk_fdtd_auto*.h`, `mk_fdtd_load.h`, `mk_fdtd_sibc.h` and `mk_xsec.h` take them. The field-solver state grew:
  recompile every file that shares one. `mk_fdtd_run` takes the plain steps on a grid with metal or a shield sheet.

1.32.0:
- What changes for existing callers: `mk_refit`'s result for a closed piece thinner than `thin`, unless `legacy_shell` is
  1; the grids of `mk_fdtd_auto` scenes with meshes; more scenes are refused, each with its reason (a port end that
  touches no conductor, in every scene; a flat face that another plane displaces; a part that no cell holds; a conductor
  thinner than its current's depth); `mk_fdtd_auto_converge` takes a change equal to its tolerance. `mk_refit_opts` and
  the `mk_fdtd_auto` structs have new fields at their ends, 0 for the default: rebuild every file that shares one.
- `mk_refit.h`: a closed piece thinner than `thin` no longer has its whole surface moved out by h, which made it about
  one cell fatter at every call. Only its thin places are filled, to about two cells, measured on the solid the room
  leaves; a thin result given back to `mk_refit` with the same options and room returns the same bytes (Results and Known
  limits say when). New field `legacy_shell` at the end of `mk_refit_opts`: 1 gives the old bytes. With 0, parts without a
  closed piece under `thin` keep their bytes unless the result itself has one (where the room cuts a part thin, or an open
  piece's slab), which is filled too, or the part is already what a refit delivers and has a piece under `thin` + 2 h: it
  comes back as it is, the same vertices and faces with `tiles` and `nodes` 0. Pieces that touch, coincide or lie in one
  another are no such part and come out as one solid. A result that a second call would change is settled in the first:
  its report then gives the `h` and `gap` of the surface delivered. Looking for thin places costs time: over 120 random
  thin parts 4 times 1.31.0's, at worst 32 times.
- `mk_fdtd_auto.h`: scenes with meshes take their axes from the parts' thickness and gaps (`mk_fdtd_auto_size.h`, new)
  instead of a plane at every vertex, with a width of its own on each axis, so round parts give grids that run;
  refinement r splits the same planes' spans. Solid perfect conductors (`conductor` in a material) hold electric edges
  on all three axes; a good conductor given by `sigma` is taken for one instead of asking for cells of its skin depth.
  `mk_fdtd_auto_count` gives a grid's size, time step and what forces its narrowest cells without building it,
  `max_cells` and `max_bytes` refuse it in time. Parts no cell holds are refused or listed, and so are flat faces that
  another plane displaces by over a twentieth of the gap beside them (`max_moved`). The cells at square edges of solid
  conductors are scaled so that impedances come right on coarse grids (`plain_edges` 1: not). A port end that touches no
  conductor is refused unless the port's `open` asks for it. The overlap test is exact and takes n log n time, and the
  messages name shapes, triangles and places. Scenes of boxes, extrusions and sheets keep their grids, with two
  exceptions: a good conductor among them, and a sheet's edge at exactly 0, which lay on a plane and now lies inside a
  cell as it does anywhere else.
- `mk_fdtd_auto_converge` refines scenes with meshes by whole numbers.
- `mk_change_sensor.h`: its comment and Known limits say what to do with a reading that its process holds at a set value.
  No code changed.
- `mk_xsec.h`, new: the capacitance and inductance matrices of a straight line from the contours of its cross-section,
  with lower and upper bounds, and its impedance, delay and effective permittivity, for single conductors, pairs and more.

1.31.0:
- `mk_fdtd`: the field update is 2.4 to 3.7 times faster on one core and 1.4 to 2.0 times on 6 to 16 threads, with the
  same field bytes. The `mk_fdtd` struct grew: rebuild every file that shares one.
- `mk_mna.h`, new: lumped circuits by modified nodal analysis (DC, small-signal AC, trapezoidal and BDF2 steps with error
  control and switch events), with charge and energy balances.
- `mk_sens.h`, new: which inputs matter, by Sobol indices with intervals and by Morris screening. `mk_conv.h`, new: the
  order of accuracy, the limit and an error band from three refinements.
- `mk_change.h`, new, with its batch and sensor parts: changes of level, slope and spread in a stream or a record, and
  readings that are stuck, clipped, repeated or missing, each with the chance of a false alarm.
- `mk_trace.h`, new: streamlines and particles in a velocity given at grid nodes. `mk_sdf_sample_fields` samples several
  fields at a point and finds the cell once, each value `mk_sdf_sample`'s bit for bit.
- `mk_cut_clip_holes` and `mk_cut_loops_holes`: split points of one contour that are one point of the cap's plane
  coordinates, rounded, are one vertex. A row of vertices within rounding under the plane was still refused.
- `mk_mqs_ring_b` and `mk_mqs_coax_mutual`: within about 1/16 of a radius of the wire, 1 - k^2 is formed without the
  subtraction that lost its digits there (the last digits change; nearer than 1e-8 radii both refused).
  `mk_mqs_seg_mutual`: two segments that cross on a point of the outer integral's rule gave NaN, now their finite value.
- No other old call's result changes. `mk_dist.h`, `mk_stats.h`, `mk_sobol.h`, `mk_krylov.h`, `mk_ode.h` and `mk_sdf.h`
  compile without warnings under Clang's `-Wdouble-promotion`. Each new call and fix has planted faults its tests catch.
- Tests: coarser grids in t_sdf, which takes a quarter of the time.

1.30.0:
- `mk_fdtd_auto.h`, new, with its geometry, grid and time parts: a graded Yee grid from a scene of boxes, extruded
  polygons, closed triangle meshes and thin conducting sheets, with materials, sheet edges, poles, ports and probes; the
  scattering matrix over a band to a given ring-down, and a refinement loop on its largest complex change.
- `mk_mqs.h`, new: the near magnetic fields and inductances of thin wires, currents induced in a network of branches, a
  conducting plane, layered ground; the complete elliptic integrals `mk_ellipke`.
- `mk_cut_clip_holes` and `mk_cut_loops_holes`: split points of one contour that round onto one another are one vertex.
  A mesh with vertices within rounding of the plane could be refused with `MK_CUT_CAP` although its section was plain.
- `mk_onset_floor_score` refuses an infinite first level when the floor is to start there (`floor0` NaN); it took the
  level as a floor that never recovered.
- No other old call's result changes. `mk_quad.h` and `mk_wind.h` compile without warnings under Clang's
  `-Wdouble-promotion`. Each new call and fix has planted faults its tests catch.
- Tests: step and iteration caps in t_bdf, t_ode and t_amg, so that a broken method fails its rows in seconds; t_amg's
  one-level row has 1600 unknowns in place of 4096.

1.29.0:
- `mk_onset.h`, new: speech onsets in a stream of frames, from a speech score or from frame energy over a tracked noise
  floor. Its defaults are MADE UP.
- `mk_closest_seg_seg` without output points finds the active endpoints first and evaluates only their projections,
  about 13 times faster on short edge pairs; every result keeps its bits.
- `mk_fem_init` reports a winding fault among the triangles before an out-of-range or repeated index as the first bad
  element, as documented; it reported the later element before. Every call that succeeded before gives the same result.
- No other old call's result changes. Each new call and fix has planted faults its tests catch.

1.27.0:
- Assemble triangle and tetrahedral stiffness and mass, including anisotropic diffusion on surfaces.
- Integrate split systems with SBDF1 or SBDF2 and a supplied solver, or with ETDRK4 on a periodic grid.
- Compute the smallest modes of a symmetric sparse pencil and reaction–diffusion growth on a continuous or discrete spectrum.

1.26.0:
- `mk_closest_seg_seg` finds the nearest points on two 3-D segments, including parallel segments and segments
  reduced to points. It returns the squared distance and can also return the two parameters and points.
- `mk_bvh_refit` updates the boxes of a triangle tree in place after its vertices move. It keeps the tree's
  topology and allocations. A large deformation can make subsequent queries cheaper on a fresh tree.
- `mk_mom_layer_matrix` rejects invalid slab data in a via-only impedance matrix when either harmonic limit is zero.

1.25.0:
- `mk_grav.h`, new: standard gravity (`MK_G0`, 9.80665 m/s^2 exactly) and WGS 84 normal gravity at a geodetic latitude
  and ellipsoidal height, its surface gradient, and two fast forms generated from that field with their measured
  errors: a surface quadratic in sin^2 of latitude (6.02e-8 m/s^2) and one constant over a band of heights at a site.
- `mk_svd`: at its QR step limit it splits off couplings within rounding (2^-51) of equal singular values, where it
  refused before; every call that returned before returns the same bits.
- `mk_vfit_bands`: an all-pass section on conjugate poles at unit gain is found lossless, its rounding test scaled by
  the size of the residue terms that cancel, where a fixed scale misjudged such sections before.
- No other old call's result changes. Each new call and fix has planted faults its tests catch.

1.24.0:
- `mk_graft.h`: `mk_mtet_snap`, marching tetrahedra at exact linear crossings (`snap` 0) or with each crossing near a
  grid node snapped onto it (`snap` over 0 and under 0.5); a branched fan, an interior rim or a face that rounds flat
  gives `MK_MTET_SINGULAR`.
- `mk_refit.h`: `snap` at the end of `mk_refit_opts`: 0 keeps the held crossings (the same bytes as before),
  `MK_REFIT_SNAP_EXACT` takes exact ones and a fraction snaps near nodes; with either, `gap_h` 0 asks for a clearance
  that does not depend on the spacing. The struct grows, so the files of a program that share it are rebuilt together.
- `mk_cut.h`: `mk_cut_clip_holes` and `mk_cut_loops_holes` cap plane sections with holes and nested islands, one
  constrained Delaunay triangulation (mk_poly2_mesh.h) a cap, shared, wound opposite, by the pieces on either side; the
  input's vertices stay where they are.
- No old call's result changes. Each new call has planted faults its tests catch.

1.23.0:
- `mk_vfit.h`, new, with `mk_vfit_fit.h`, `mk_vfit_model.h`, `mk_vfit_passive.h` and `mk_vfit_adaptive.h`: vector
  fitting of multiport responses on common stable poles (classical or relaxed relocation), the real state-space model,
  the bands where a scattering model is not passive, residue-only repair with the fit's error before and after, and
  more samples chosen against a held-out measurement.
- `mk_mom.h` and `mk_mie.h`, new: the electric and combined field equations on RWG currents over perfectly conducting
  surfaces in free space, and the exact series of a conducting sphere as an independent reference.
- `mk_fdtd_disp.h`, new, with `mk_fdtd_ade.h`, `mk_fdtd_sibc.h` and `mk_fdtd_load.h`: Debye, Lorentz and Drude media,
  a wideband dielectric and the skin-effect surface impedance in `mk_fdtd`, the electric update a line port sees taking
  both; with nothing attached the plain Yee update runs. `mk_fdtd`'s struct grows.
- `mk_mom_layer.h`, new, with its mode, material, line, port and FFT parts: shielded layered circuits with vias, wall
  ports and their networks, the cavity's poles, a strip's impedance, double-delay calibration.
- `mk_lod.h`, new, with `mk_lod_mesh.h`, `mk_lod_pack.h` and `mk_lod_sha256.h`: levels of detail as triangle clusters
  with two-sided error bounds, streamed to a checked file (LOD_FORMAT.md) and read through views of a mapping.

1.22.0:
- `mk_zlin.h`, new: complex LU, Cholesky and column-pivoted QR, with the inverse-norm estimate of Higham (1988); at
  order 400 the worst scaled backward error was 6.059e-16, and the estimate stayed within a factor of 1.478 of 200
  inverses formed apart.
- `mk_eig.h`, new: the real Schur form and right vectors by Francis's double shifts, Hermitian eigenpairs through
  tridiagonal reduction, complex singular values by one-sided Jacobi.
- `mk_rgrid.h`, `mk_fdtd.h` and `mk_nf2ff.h`, new: graded grids with thin-metal edges placed by a discrete electrostatic
  half-plane, the Yee FDTD update with CPML faces and line ports, and the far field from Fourier planes on a box.
- `mk_net.h`, `mk_touchstone.h` and `mk_tline.h`, new: multiport network matrices and their conversions, Touchstone 1.1
  and 2.0 files, transmission-line impedance, dispersion and loss.
- `mk_poly2.h`, new, with `mk_poly2_exact.h`, `mk_poly2_bool.h`, `mk_poly2_offset.h` and `mk_poly2_mesh.h`: Booleans on
  integer polygons with exact rational crossings, signed offsets, constrained Delaunay triangulation.
- No old call's result changes.

1.21.2:
- CG and BiCGSTAB refuse overlapping right-hand-side and solution arrays. Conversion from 3-by-3 block CSR refuses
  negative or decreasing row offsets.
- Mesh-to-grid calls count a crossing through a shared triangle edge once and refuse meshes whose projected
  crossing products can exceed the range of a double.
- `mk_sepvol` skips opposing faces that enclose a thin wall when choosing which faces to push apart. It refuses held-mode smoothing
  at an unrepresentable scale and returns the input vertices intact.
- The surface-net face and split calls refuse a missing label or scalar grid.
- The winding-number tree rescales extreme point-to-triangle displacements when summing solid angles, including
  on a very small mesh queried at a distant finite point.

1.21.1:
- `mk_cut_loops`, `mk_cut_clip` and `mk_cut_probe_loop` handle finite nonzero plane normals even when their squared
  lengths overflow or underflow. A vertex snapped to the plane uses the same normal scaling. `mk_winding_number` scales the operands
  before subtraction when a finite vertex and query differ by more than the largest double.
- `mk_graft_stitch` uses local coordinates for signed volumes when a large translation would swamp the volume of the source
  or a connected piece. The reported volumes, retained piece and orientation status can change in that case.
  `mk_refit` refuses infinite base options and returns an error with empty output if its decimator fails.
- `mk_bq_lowpass` and `mk_bq_highpass` refuse an all-zero rounded numerator and leave the destination section intact.
  `mk_amg_build` refuses nonfinite near-null data and coarse coefficients outside the finite range.
- `mk_lbfgsb` shortens a trial with a nonfinite directional derivative. Its line search distinguishes a
  sufficient-decrease fallback from a step that meets its curvature condition. The optimizer still accepts the fallback.
- `mk_lm` returns -1 for a nonfinite final sum of squares. `mk_bdf_step` refuses a zero step on a nonempty system
  before evaluating the derivative or changing the history. `mk_dopri` checks dimensions even on an empty interval.
- `mk_gauss_legendre` forms the coefficient in both Legendre recurrences without signed integer overflow at degree
  2^30. The Thomas pivot threshold, GMRES array separation, winding-number scaling and the tested frequency range
  of the biquads are described in the usage and limits sections.

1.21.0:
- `mk_root_scan` (mk_root.h), new: n ordered samples of f, linear or logarithmic, and the first adjacent pair both finite
  with a sign change (or a sampled zero), as a bracket for `mk_root_brent`; f may be NaN or infinite elsewhere.
- `mk_mad`, `mk_perm_test`, `mk_perm_absdev`, `mk_perm_mean_diff` (mk_stats.h), new: the median absolute deviation, and a
  seeded two-group permutation test with labels shuffled within strata and a caller's statistic.
- `mk_rng_seed2` (mk_rng.h), new: streams that share no starting state; `mk_rng_seed`'s adjacent streams overlap by one
  splitmix step (kept, for its results). No old call changes.

1.20.9:
- `mk_lstsq` exact at the smallest subnormal columns; `mk_closest_pt_tri` with a repeated corner at extreme scales and
  `mk_ray_tri` with a weight that underflows before its height, both taken wider; `mk_overlap_volume` far from 0 the
  same under every flag. Ordinary inputs keep their bits.

1.20.8:
- `mk_quad_adapt` over a reversed interval (b < a) splits as over a forward one; `mk_lstsq` with a very small b over a
  tiny column returns x instead of refusing. Ordinary inputs keep their bits.

1.20.7:
- `mk_red_welford`'s min and max rank -0 below +0, as `mk_red_min` and `mk_red_max` do. Only the sign of a zero changes.

1.20.6:
- Test changes only.

1.20.5:
- `mk_ozaki.h`, new: binary64 matrix products from exact INT8 x INT8 -> INT32 products and the Chinese remainder theorem
  (Ozaki scheme II, its INT8 form), rounded once; the same bits at any thread count and slab split, and through any
  exact INT8 GEMM the caller supplies. No other header changes.

1.20.4:
- Extreme ranges and refusals across the kit, each with a test row that failed on 1.20.3: scaled or wider second passes
  where a sum, square or product left the range (see Known limits); refusals of arguments the calls could not serve
  (non-finite operators and right-hand sides, unrepresentable results, counts past the index range); `mk_edt`'s
  breakpoint decisions in double; `mk_refit`'s target kept exactly (not 1e-4 past it), its contact test skipping
  vertices no face uses, and its spacing search refused when the spacing cannot grow; `mk_cmaes` within its budget;
  `mk_bdf`'s landing within hmax to the clock's ulp; `mk_cg`'s mean-free relres the true residual's. `mk_wwelford` adds
  `wn2`, `mk_refit_obj` adds `used`. Ordinary inputs keep their bits, but for the mean-free relres and the cases each
  fix names.

1.20.3:
- `mk_sdf_vox_box` agrees with `mk_sdf_mesh_box` up to 2^49 h from 0 (it held -0 nodes as inside far out); words for
  `mk_theil_slope` at subnormal slopes.

1.20.2:
- `mk_bdf.h`: if factoring the error-weighted iteration matrix fails, retry after scaling its rows and columns by
  powers of two. `mk_bdf_state` adds `rs` and `cs` after `ds`, two more arrays of n doubles. Programs sharing this
  struct must rebuild together. Runs that use the retry may change their step counts and final rounding; runs whose
  first factoring succeeds keep that path. The targeted BDF tests include the badly scaled linear system and two
  planted faults for the second factoring and its row scales.

1.20.1:
- `mk_refit.h`: `mk_refit`'s target edge reported a bound it did not keep: its decimation ran `mk_decimate`'s clean-up,
  whose second try at a needle waives the distance bound, and `edge_bound` was the bound asked, not measured (a
  tetrahedron in units of 50 to the millimetre came back `MK_REFIT_EDGE_MET` 228 times past it). The pass now decimates
  without the clean-up and keeps a decimated surface only when every vertex of the build is measured within `edge_bound`
  of it; otherwise the build, `MK_REFIT_EDGE_FINER` with `edge_fail` the new `MK_REFIT_FAR`. On 20 anatomical parts
  among their neighbours, each build decimated on its own first (the default), the results are the same bytes as
  1.20.0's, every one within its bound; `edge` 0 is unchanged, byte for byte.
- `mk_bdf.h`: the integrator keeps its time exactly (`s->tc`, what the clock's rounding left): a small step on a large
  clock had moved y by the step while t moved by the step t could take (y' = 1 at 1.7e9 s in steps of 21.4 ulps: 1.75 %
  high when stopping, 1.90 % stepping past); the landing takes the exact time left, and its count of equal steps reads a
  whole number within rounding (a run in pieces of 8 hmax: 8 steps a piece, 9 to 14 LUs in 100 pieces where there were
  135 to 185); the landing's stretch no longer passes hmax; the header says what y gets on -1 (a refused request:
  untouched; a failure: the last accepted state) and what atol 0 needs. Ordinary runs move in their last bits and by up
  to 6 fewer steps (the stiff test set: 70 fewer steps and 77 fewer LUs in 205,509 and 28,237, digits within 0.32).
- `mk_hexq.h`: `mk_hex_map` forms the map from the corners relative to corner 0 (the shape functions' derivatives sum to
  zero), so a cell far from the origin keeps its weights: the unit cube at 2^50 had a volume of 1.0231 and at 2^52 was
  refused, and now has volume 1 and the weights it has at the origin, bit for bit, at every offset its corners hold; its
  places carry one rounding at their magnitude. Where corner 0 is not at the origin the weights and places can change in
  the last bits (on the reference cube 809 of 1,698 weights and 1,494 places, within the tests' rounding bounds); where
  it is, nothing changes. Its words: the points given are checked, not the whole cell.
- `mk_sobol.h`: words: another scrambled replicate is free, init, scramble (init on a live generator loses its arrays);
  `mk_radinv` with b^k past 2^53 is within (b + 1/2) 2^-53 of the exact value, not always its rounding.
- `mk_wind.h`: zero-area triangles add 0 in the leaves and the exact sum, as in `mk_winding_number`. A mesh under 2^-200
  across is taken times the power of 2 that makes it 1 to 2 across, each query's point with it (`scale`, a new field at
  the end of `mk_wind`): a square 2^-270 across got a bound of 0 under an error of 1.2e-3 and a cube 2^-370 across read
  outside everywhere, and both now give the unscaled mesh's bits. A node of radius under 2^-240 in the scaled mesh is
  never expanded, so the bound holds for a small part beside a large one. Meshes 2^-200 across and more, with no such
  node, give the same bits as in 1.20.0.
  `mk_wind_build` also checks the moments with the kernel's factors folded in, each 8 times under DBL_MAX (the walk adds
  up to 5): a triangle 2.5e77 across, past the about 1e76 the header states, was taken with an infinite folded moment
  (`mk_wind_at` -inf, `mk_wind_inside` 1 where w is 8.0e-4) and is refused.
- `mk_geom.h`: `mk_winding_number` adds 0 for a triangle of zero area (corners on one line, decided exactly by
  `mk_orient2` on the three coordinate planes; mk_geom.h now includes mk_hull2.h): near such a triangle's line its
  formula, rounding alone, gave up to half a turn, so an inward cube with one in it read outside at points 1e-9 off the
  line. Every other triangle adds its formula's value bit for bit. `mk_bvh_inside`, `mk_sdf_mesh`'s odd rows and
  `mk_sepvol` take the change through it.
- `mk_ilu.h`: an elimination that leaves the doubles' range (an overflowed pivot passed as 1/inf = 0 and gave a wrong
  answer with 0) makes the factor of A scaled by a power of two, the factor's new `scale`, which `mk_ilu_pc` applies;
  every factor that stays in range the same bits. The words on the pivot rule say where it is IC(0)'s: on a symmetric
  positive-definite matrix whose rows' largest entries are their diagonal entries, unless a pivot falls within 1e-10 of
  its row (Kershaw's matrix in other units shifts by 0.064 where IC(0) shifts by 0.256); no factor changed with them.
- `mk_corr.h`: `mk_theil_slope` takes each pair at its own scale (one scale for y, set by its largest value, erased a
  difference of 2^-60 beside 2^1020: 0 for 2^-60 with success); the same bits wherever that scale kept every value
  normal, `mk_theil_sen`'s on every such set; `mk_theil_slope_f32` unchanged.
- `mk_sdf.h`: words: `mk_sdf_vox_box` is `mk_sdf_mesh_box`'s d < 0 for h at least 2^-140; below, at nodes whose float
  distance underflows, it signs by its ray where the full grid holds -0.
- The 1.20.0 entry below now states the limits its summary left out: Halton's radical inverse is correctly rounded while
  b^k <= 2^53, `mk_sdf_vox_box` is `mk_sdf_mesh_box`'s inside for h at least 2^-140, and the ILU pivot rule gives
  IC(0)'s factor where each row's largest entry is its diagonal entry and no pivot falls within 1e-10 of its row.
- Tests: rows for each of these; t_corr's count of -0 and +0 slopes compared `signbit` of a double with that of a float,
  whose nonzero values differ in GCC (925 sets, not 1132), and t_corr and t_wind no longer draw twice inside one
  expression (two of t_wind's rows' counts were GCC's own): GCC and Clang print the same rows on t_bdf, t_ilu, t_corr,
  t_hexq, t_sobol, t_wind, t_geom and t_sdf.
- No other header changed.

1.20.0:
- `mk_bdf.h`: a variable-step, variable-order BDF integrator for stiff problems, the driver `mk_bdf_step` lacked:
  orders 1 to 5 in backward-difference form on a quasi-constant step (Shampine and Reichelt's; the NDFs as an option),
  error control per component (`atolv`), Newton (its matrix factored in error-weighted variables) with the Jacobian
  kept from step to step and taken again when Newton fails or converges slowly, the first step from y'', dense output
  over the last step, and an integrator that carries on from call to call (`mk_bdf_init`, `mk_bdf_run`,
  `mk_bdf_reset`), stopping at each end or stepping past it; `mk_bdf` integrates in one call.
- `mk_wind.h`: the generalized winding number of a triangle mesh through mk_geom's tree (Barill et al. 2018): each node
  keeps its triangles' area vector and first and second moments about their area-weighted centroid, exact over each
  triangle; a query adds the second-order expansion of every node farther than beta radii and the exact solid angles of
  the leaves nearer, with a rigorous bound on the error; `mk_wind_inside` decides |w| > 1/2 as the exact sum does, by
  the bound, doubling beta and then summing exactly where it must; batches on threads, each answer the single call's
  bit for bit; `mk_bvh_first_hit_many`, a batch of first hits.
- `mk_ilu.h`: incomplete LU factorizations of an mk_csr, the preconditioner `mk_ilu_pc` for `mk_bicgstab_pc` and
  `mk_gmres_op`: ILU(k) by levels of fill (k 0 is ILU(0)), and ILUT, Saad's dual threshold with its tests in each row's
  own scale (a scaled row changes no decision); in A's order or reverse Cuthill-McKee's (a pseudo-peripheral start for
  each component). Pivots in two stages: IC(0)'s sign rule with tiny pivots added (a pivot without its diagonal
  entry's sign, or within 1e-10 of its row, is a breakdown; the factor again with Manteuffel's shift up to 0.256 of
  each row's largest entry), so a symmetric positive-definite matrix whose rows' largest entries are their diagonal
  entries gets IC(0)'s factor unless a pivot falls within 1e-10 of its row; then, for an indefinite one, zero and tiny
  pivots alone. Serial.
- `mk_sobol.h`: Sobol's sequence with Joe and Kuo's direction numbers in 1111 dimensions (more from a caller's rows of
  their file), stepped in Gray-code order, any point by its index, and a seek; 64-bit integers scaled once, the same
  bits everywhere; Matousek's random linear scramble with a digital shift from a seed; Halton's radical inverse,
  correctly rounded while b^k <= 2^53 (b the base, k the index's digit count).
- `mk_hexq.h`: fully symmetric hexahedron rules with positive weights and points inside, odd degree 1 to 21 (1 to 495
  points against 1 to 1331 for Gauss products), checked monomial by monomial; their map onto a trilinear hexahedron.
- `mk_corr.h`: `mk_theil_slope` and `mk_theil_slope_f32`, Theil-Sen's slope alone on the caller's work array of
  `mk_theil_work(n, o)` values, allocating nothing: in double with `mk_theil_sen`'s arithmetic (on every pair with the
  middle median its slope bit for bit) and in float as written; over every pair or a fixed subset (`mk_theil_opts`: a
  least index separation, a stride, a cap on the pairs taken, a least x difference) with the middle or the upper median
  (`MK_THEIL_MID`, `MK_THEIL_UPPER`). No other call changed.
- `mk_refit.h`: an opt-in target edge, new fields at the end of `mk_refit_opts` and `mk_refit_report`. `edge` > 0 is
  the caller's edge; `MK_REFIT_EDGE_PART` the part's own thickness, 2 V / A of the source, kept within [`edge_lo`,
  `edge_hi`] (0.2 and 2 mm by default, MADE UP). A clear build is then decimated on toward it (to
  2 A / (sqrt 3 E^2) + 2 vertices a piece, no edge over `edge_long` E, within `edge_dist` E of the build; once more
  within `edge_margin` of the build's gap over `gap_ok` when that one is in contact), judged by the same checks, and
  the build itself is the result when the decimated one fails them. The report gives the target, the result's
  equivalent edge sqrt(4 A / (sqrt 3 F)), the build's edge, volume and gap, the bound, and `edge_status`. `edge` 0, the
  default, changes nothing: every existing call gives the same bytes.
- `mk_sdf.h`: `mk_sdf_vox_box`, a box's inside alone, a byte a node: 1 exactly where `mk_sdf_mesh_box` with the same
  mesh, h, box and flags gives a distance below 0 (for h at least 2^-140: Known limits), by the same signing and with
  the same counts, but without the distance band or the sweeps (the near nodes' distances only, within 1e-3 h of each
  triangle's box), so at about the cost of the sign alone: on body-sized meshes of about 200,000 faces, 0.04 to 0.06 s
  against 4.0 to 4.4 s at 5 mm (2.2 M nodes) and 0.11 to 0.13 s against 15 to 16 s at 3 mm (9.5 M nodes), one thread.
  `mk_sdf_vox_free` frees it. `mk_sdf_mesh` and `mk_sdf_mesh_box` are unchanged, bit for bit (their sign and their box's
  nodes are now shared code). The header says how to make many small calls (one a thread, from the caller's own parallel
  region).
- `mk_dsp.h`: `mk_fir_lowpass` refuses (-1, the taps untouched) fc / fs under 2^-1022: a ratio in the subnormals was
  taken and its taps came out up to 1.9e12 times their bound off. Every ratio from 2^-1022 gives the same bits as
  before. The accuracy words now count the highpass's 1 + cos w0 and w0's rounding past 0.45 fs, and a deep cut's
  cancellation in the low shelf.
- `mk_f32.h`: under Clang, `mk_recip_f32` flushes under `mk_ftz_begin` (Clang at -O2 and -O3 had reused the reciprocal
  of the same x made before the call, unflushed); it carries `#pragma STDC FENV_ACCESS ON` there. GCC's build is
  unchanged, byte for byte. The header and Known limits say what a caller's own pass needs under Clang.
- `mk_linalg.h`: the words of `mk_tridiag` and `mk_tridiag_lu` say what their pivot test does: a pivot of at most 2^-52
  of its row in size is refused (the words said under it). No result changed.
- Tests: no test draws twice inside one expression any more, so GCC and Clang build the same cases (GCC's rows changed
  in two tests, the measured numbers of t_dd's double-double sums and t_vec's rotations); t_graft builds under Clang's
  -Werror; t_sdf frees its meshes (LeakSanitizer clean). No other result changed.
- No other header changed.

1.19.0:
- `mk_geod.h`: `mk_dijkstra_near`, many limited searches on one graph, each costing only what it reaches:
  `mk_dijkstra`'s vertices and distances bit for bit, in its settle order, on a workspace (`mk_dijkstra_ws_init`,
  `mk_dijkstra_ws_free`) that every call leaves clean. No other call changed.
- `mk_path.h`: a start or a goal in the margin backs out along every branch of steepest ascent of the distance, not one
  chain (of equal distances an orthogonal step first, then the lowest index): a grid and its mirror image now give the
  same return and cost, and an end whose chain ended in a local maximum is freed where another branch of equal steepness
  leads out. Results change only for a search with an end in the margin whose chain met such a tie: a path where there
  was none, or a cheaper one, never the reverse; among paths of equal cost the cells, the waypoints and the cells
  expanded may change. Every other result is the same.
- `mk_hull2.h`: `mk_hull2_dist` gives a point off the boundary by less than a unit in the last place the distance
  2^-1074 with its side's sign, where it gave a zero that lost the side; points on the boundary keep 0.
- `mk_dd.h`: `mk_dd_div` and `mk_dd_div_d` first scale a dividend under 2^-969 (with a divisor under 2^900) and the
  divisor by 2^106, exactly, so they keep their bounds there (the remainder fell into the subnormals); the bits are
  the same at and above 2^-969.
- `mk_dsp.h`: `mk_twopole_rms` keeps its accuracy for a over 1 and under 2^-53, where 1 - b^2 cancelled (at a = 2^-57 it
  returned infinity); the bits are the same on [2^-53, 1], which is all `mk_onepole_a` produces.
- No other header changed.

1.18.0:
- `mk_dsp.h`: digital filters, every rate an argument: the biquad section (transposed direct form II) and the Audio EQ
  Cookbook's lowpass, highpass, bandpass, peaking and low shelf; one or two real poles by the bilinear transform as a
  lowpass or a highpass, and IEC 61672's A-weighting made of them; the one-pole coefficient and the rms of white noise
  through two one-poles; a Kaiser-windowed sinc lowpass FIR; a delay line read between samples by four-point Lagrange
  interpolation; the comb allpass. Each keeps a fixed order of operations.
- `mk_smooth.h`: smoothing of a strided line: Savitzky-Golay filters of any odd window and order to 6 sqrt(w), values
  and derivatives at any spacing, their weights the exact rational ones rounded to nearest; a running median in
  O(n log w) with NaN left out; a sampled Gaussian; edges nearest, mirrored, periodic, or only the samples inside (the
  Savitzky-Golay fit at the ends).
- `mk_hull2.h`: the convex hull of points in the plane by Andrew's monotone chain on an orientation test that is
  exact (a floating-point filter, then an exact sum of the determinant's products split by fma), so collinear,
  repeated and nearly collinear points give the exact hull; its corners counter-clockwise as point indices with
  the lower chain's length, its perimeter, and a point's signed distance from it.
- `mk_geod.h`: the edge graph of a mesh of simplices as an `mk_csr`; Dijkstra from one or several sources with
  starts, predecessors, the nearest source and a distance limit, its ties broken by index; and fast marching's
  first-order geodesic distance over a triangle surface.
- `mk_dd.h`: double-double arithmetic: Knuth's and Dekker's error-free sums and the product's error by `fma`; add,
  subtract, multiply, divide and square root, also by a double, each the published algorithm within its proved
  relative error (3 u^2 for a sum, 4 u^2 for a product, 15 u^2 for a quotient, 25/8 u^2 for the root); sums and dot
  products in double-double, whose doubles stay correctly rounded to condition numbers about 100 times those
  `mk_sum`'s do, and lose 10 to 100 times fewer digits past them.
- `mk_linalg.h`: `mk_tridiag_lu` and `mk_tridiag_lu_solve`, `mk_tridiag` factored once for several right-hand sides
  with a, b and c kept, each answer `mk_tridiag`'s bit for bit.
- `mk_path.h`: a soft band that underflows to 0 (`soft_band` near 2^-1074 times the radius) now means no soft cost, as
  `soft_band` 0 does; it gave a NaN cost factor for a cell of clearance exactly the radius. Two sentences of its comment
  now say what it does: a start or a goal in the margin may back out along another chain in the mirror image, so one
  image can find a path where the other finds none, and two chains that end in local maxima side by side can still
  meet.
- `mk_path.h` and `mk_krylov.h`: GCC builds them at `-O3 -Werror` (a cost set before the walk; GMRES on n 0 reads no
  unset memory); every result the same.
- No other header changed.

1.17.0:
- `mk_path.h`: least-cost paths for a walker on a 2-D occupancy grid. 8-connected A* with the octile heuristic
  (admissible and consistent for cost factors of at least 1), no corner cutting (or past one wall with `cut_corners`),
  step costs as integers of 2^-24 so equal paths tie exactly, and a fixed tie rule (least f, then greatest g, then the
  lowest index): the same path whatever the heap or the order of the neighbours. A walker's radius blocks the cells
  nearer a wall than it (clearance from `mk_edt3_f32`), a soft cost near walls keeps paths to the middle of a corridor,
  a start or goal inside the margin backs out by steepest ascent, and the path is pulled by line of sight (an exact
  integer supercover, a shortcut taken only when it is no dearer) into waypoints never longer than it.

1.16.3:
- Every header compiles without a warning under GCC's `-Wdouble-promotion`: `NAN`, `INFINITY` and `I`, which are
  float constants, and float operands met in double arithmetic are converted explicitly. No result changes: each
  conversion is the one the compiler made before.
- `mk_dist.h`'s stated accuracies leave room for what fuzzing found at three edges: P and Q within 10 (1 + c) eps
  (8.18 (1 + c) found, Q at a 1 just under x = 2), the t cdf up to 2.5 times its bound where the two fractions meet
  (2.03 times found, at nu 19.2), and the t quantile near p = 1/2 for nu under 1 to about 1e-5 (3.7e-6 found, at nu
  1.1e-9). The code is unchanged; t_dist checks the three points.

1.16.2:
- `mk_amg_build` factors a symmetric coarsest level unshifted first, then with the shifts from 1e-6 up as before when a
  pivot falls under the floor: the shift had cost CG thousands of iterations on high-contrast systems (3,171 against 1
  on one of 1,434 unknowns). A nonsymmetric level starts at 1e-6 as before, and a singular symmetric one keeps its shift
  (factored twice). Results change wherever the coarsest level now factors unshifted, in their last bits where the
  shift had cost nothing: on two elastic bodies' stiffness systems every iteration count stayed the same.
- `mk_refit` refuses (-1) a lattice with a node past 2^52 h from 0, before the casts that were undefined there (a solid
  ball had come back `MK_REFIT_EMPTY`); `mk_refit_obj_init` leaves the object empty on every refusal.
- Comments say what the code does: `mk_refit`'s lost count (within 3 (h + gap) + grow), `mk_vcache`'s score (corners
  still to come), `mk_rate`'s range near the largest double and the Walther fit's other refusals, `mk_hhd_init`'s size
  limits and `mk_hhd_split`'s range near the largest double.

1.16.1:
- `mk_lbfgsb` forms its compact model's products after the division when they would overflow, so gradients up to
  about 1e300 neither overflow nor change the iterates (past about 1e154 the direction had become NaN and the memory
  dropped); the bytes are the same wherever the product is finite.
- `mk_fftv_c` no longer forms an offset from a null pointer when a Bluestein length's scratch cannot be allocated (it
  returned -1 before as well; a sanitizer build stopped).
- `mk_dist.h`'s comments state the t cdf's loss past nu 100 as about 4 (nu + t^2) / t^2 eps, and the t quantile's 25 eps
  for nu 1 to 100, under nu 1 the cdf's loss over its condition number, and near p = 1/2 for nu under 1 about 2e-6.
- Test comments and row names no longer carry review labels.

1.16.0:
- `mk_fftv.h`: `mk_fftv_c`, the transform of `mk_fftm_c` (any length, forward e^{-i}, unnormalized, within the same
  error bound, the same call and work) written for vector registers: radix-8 and radix-4 passes for 2^a, radices 3, 5
  and 7 written out, other primes to 61 by their pairs, Bluestein's chirp z with 4 | M above; each pass works on 1, 2
  or 4 values a vector (SSE2, AVX, AVX-512F) or as plain C, with the same bits in every form. One thread,
  `-O2 -march=native`, against FFTW 3.3.11's MEASURE plans at 28 lengths from 143 to 2^20: 0.42 to 0.97 times FFTW's
  time on a Zen 5 desktop with AVX-512 and 0.79 to 1.45 on an AVX2 desktop, and at FFTW's own width (two values a
  vector) on the Zen 5, 0.41 to 1.32; 143 = 11 x 13 is the exception, 1.8 to 2.0 (`mk_fftm_c`: 1.9 to 2.5 times FFTW's
  time at 256 to 4096). `mk_fftm_c` and its bits are unchanged.

1.15.2:
- `mk_reg_horn` and `mk_icp`: each centroid is the first weighted point plus the weighted mean of differences from it,
  exact when the points coincide (a set of one point had given a turn where every turn is free).
- `mk_sym_eig` deflates on EISPACK's normwise test as well as the local one (common rank-deficient and graded matrices
  had been refused), and `mk_sym_eig` and `mk_svd` skip a reflector whose tail is under 2^-960 of the scaled largest
  entry (wide spreads and low-rank inputs had been refused or given NaN).
- `mk_root_brent` and `mk_min_brent` take brackets whose width passes the largest double; `mk_gamma_p_inv`,
  `mk_gamma_q_inv` and the chi-square quantiles narrow a wide bracket in log2 x first (small a had been wrong
  outright); `mk_t_quantile` solves near p = 1/2 on 1/2 less the tail; `mk_t_cdf` and the incomplete gamma's prefactor
  take their exponent in long double where it loses; the stated accuracies match what was measured.
- `mk_ols_line` and the weighted calls of `mk_corr` skip zero weights in every pass, so a zero weight changes no bit;
  `mk_theil_sen`'s interval ranks are clamped before their cast.
- `mk_nm_box` and `mk_cmaes_box` take bounds past about 1e155 without overflow; `mk_lbfgsb`'s empty-memory model
  rescales theta once to the gradient's and x's sizes before it gives up as "f at its rounding".

1.15.1:
- `mk_amg_build` judges strength on A scaled by a power of 2 when its largest entry is past 2^400 or under 2^-400 (the
  squares had overflowed or underflowed, every link read weak and the hierarchy kept one level); other inputs give the
  bytes they gave.
- `mk_gmres_op` and `mk_gmres` form b - A x after every cycle and return 0 only on it: on a singular A with b outside
  its range the recurrence could report a residual under the true one, or a step that raised it. Converged solves keep
  their x and iteration counts; `rep.nop` counts one product more a cycle and `rep.res` is the true residual.
- The Chebyshev smoother's comments say its power estimate can end on either side of the largest eigenvalue, and how
  to lift it.

1.15.0:
- `mk_corr.h`: covariance, Pearson's r and Spearman's rho (ranks with ties averaged), by two passes with compensated sums
  and power-of-two scaling, so an offset of 1e8 costs nothing; the least-squares line with optional weights, standard
  errors, covariance and R^2; least squares on p columns with each coefficient's error and the whole covariance, without
  forming X^T X; Theil-Sen over every pair with its intercept and Sen's interval; a weighted Welford mean and variance,
  mergeable, equal to `mk_welford` bit for bit when every weight is 1; histograms of equal bins or given edges, with
  values below, above and NaN counted apart.
- `mk_rvar.h`: exponential, gamma (Marsaglia and Tsang) and its log, beta, Dirichlet, Poisson (inversion under mean 10,
  PTRS above) and binomial (inversion, BTRS) draws on `mk_rng` streams, exact, with the words each takes stated.
- `mk_symeig.h`: `mk_sym_eig`, the dense symmetric eigenproblem by Householder tridiagonal reduction and implicit QL with
  Wilkinson's shift, beside `mk_sym_jacobi` and in its layout, for sizes past about 30 (at n 400 under a tenth of its
  time); values alone when no vectors are asked for.
- `mk_svd.h`: `mk_svd`, the thin singular value decomposition of a dense matrix of any shape, by Householder
  bidiagonal reduction and Golub and Kahan's implicit-shift QR; either side's vectors may be left out.
- `mk_band.h`: Cholesky of a symmetric positive definite band stored by columns, in O(n bw^2), with the forward and
  back solves; a partial form leaves the trailing block as its Schur complement, to join banded parts through a dense
  one.
- `mk_bopt.h`: Nelder-Mead and CMA-ES inside per-variable bounds, `mk_opt.h`'s own calls run through a linear-quadratic
  box transformation (the unbounded bytes wherever no bound is approached), and L-BFGS-B (generalized Cauchy point,
  subspace minimization, a line search within the box); fixed variables are left out of the search; with no finite
  bound `mk_lbfgsb` is `mk_lbfgs`.
- `mk_root.h`: Brent's zero (inverse quadratic and secant steps, bisection forced when they lag; to adjacent doubles
  when asked) and Brent's minimum (parabolic and golden-section steps), each with the steps and calls of f reported, and
  a bracket found by doubling.
- `mk_dist.h`: log Gamma, the regularized incomplete gamma P and Q and their inverses, the normal cdf and quantile
  (AS 241), chi-square and Student's t cdfs and quantiles of either tail, accurate to a few eps against MPFR references
  where the problem's own conditioning allows (Known limits gives the measured bounds).
- `mk_reg.h`: the best rotation, translation and optionally one scale between weighted paired points by Horn's
  quaternion (Kabsch's problem, Umeyama's scale), never a reflection, the least turn where the data leave one free; and
  ICP onto a triangle mesh or a point cloud, point to point or point to plane, with a distance cut, trimming, weights
  and a held or fitted scale.
- No other header changed.

1.14.1:
- `mk_edt` takes its breakpoints in double on every line: with every side under 4096 and the grid's diagonal past it,
  float breakpoints had put points near a source one unit high. Masks whose diagonal is under 4096 give the bytes they
  gave; a few points of real-valued grids change in their last bit.
- `mk_edt.h`'s comment states what each call returns (`mk_edt1_f32` nothing; a grid with a zero side 0) and that an
  extreme `h` can give an infinity in the signed form.
- `mk_dct_grid` scales the smaller line of a pair by a power of 2 when the two lines' norms are more than 2^1.5 apart,
  and leaves a zero line out of the transform, so each line meets its own bound (a line of 1e-20 beside one of 1 had
  been 5e14 times past it); pairs of like size give the bytes they gave.
- `mk_poisson_periodic` and `mk_poisson_dirichlet` solve on box lengths scaled by a power of 2 when a length is past
  2^400 or under 2^-400 (its square had left the range: phi -inf, NaN or 0 with 0 returned).
- `mk_jac_cen` refuses a column where a side rounds onto x_j, at either sign of x_j; `mk_jac_fwd` and `mk_jac_cen`
  take a difference of two finite values of f, or a central divisor, past DBL_MAX in halves (they had returned -1
  where the derivative is in range). Every other result is the same bytes.

1.14.0:
- `mk_krylov.h`: restarted, right-preconditioned GMRES with Givens rotations, matrix-free (`mk_gmres_op`, the caller's
  operator and preconditioner as callbacks) or on an `mk_csr` with the kit's preconditioners (`mk_gmres`); the Chebyshev
  smoother on D^-1 A (`mk_cheb_*`), alone or as a preconditioner.
- `mk_amg.h`: smoothed-aggregation algebraic multigrid on nodes of any size (3 for elasticity) with the caller's
  near-null space, Chebyshev smoothing and a dense coarsest level; its V-cycle (`mk_amg_pc`) preconditions CG, BiCGSTAB
  and GMRES.
- `mk_sparse.h`: `mk_cg_pc` and `mk_bicgstab_pc` take a caller's preconditioner (`mk_op_fn`); `mk_cg` and `mk_bicgstab`
  give the bits they gave.
- `mk_edt`: a line longer than 4096 runs in double, rounded to float once (the GPU kit's form); lines to 4096 give the
  bytes they gave. Past 4096 the float form had been several units wrong at some points.

1.13.0:
- `mk_dct.h`: discrete cosine and sine transforms of types I to IV (FFTW's definitions) at any length, on strided lines,
  two lines through one complex transform for types I to III, and along any axis of a 2-D or 3-D grid.
- `mk_poisson.h`: lap(phi) = rho on a periodic box (spectral or second-order stencil Laplacian) or with phi = 0 on the
  faces, in 1 to 3 dimensions, by transforms.
- `mk_jac.h`: forward and central finite-difference Jacobians, each step taken away from zero and divided by the step
  the arithmetic takes, with a typical size per component.
- `mk_edt.h`: the squared Euclidean distance transform of a float grid (Felzenszwalb and Huttenlocher's lower
  envelope, separable), the same bytes as the GPU kit's; with the label of each point's nearest source carried (1, 2,
  4 or 8 bytes); and the signed distance of a mask.
- `mk_red.h`: the GPU kits' fixed reduction tree done on the CPU (sums, dot products, extrema, mean and variance), so
  a card's result can be checked bit for bit.
- `mk_f32.h`: flush-to-zero on and off around a single-precision pass, and reciprocal tables made in double: the
  single-precision rules GPU forms are held to.
- `mk_hhd_split` runs its sine transform through `mk_dct`: every result is the same bytes.
- `mk_dopri`, `mk_ode23s` and `mk_bdf_step` integrate with `atol` 0 when a component stays exactly 0 (the error norms
  read 0 over 0 as within the bound; each refused every step with -1 before).
- `mk_decimate` clears its marks before they wrap past 2^32, so a stale mark can no longer read as current on a very
  large input.

1.12.1:
- `mk_cut`: every piece is checked closed and wound as the input before 0 is returned (a large snap could leave one open,
  a point at the surface one inside out); an input with an edge used the same way round twice is refused; a plane only
  touching the mesh reads `MK_CUT_NOLOOP`; a loop through one vertex twice, and two loops meeting at a snapped vertex,
  are refused; the plane moves in whole steps up to `shift`; flat loops (collinear corners) are capped; an ear
  clipper's failed allocation returns -1.

1.12.0:
- `mk_cut.h`: a closed mesh cut along planes into closed pieces that join exactly. `mk_cut_loops` cuts only the loop of
  each plane that winds round its point, `mk_cut_clip` every loop; each loop gets one cap shared by its two pieces, wound
  opposite; each new vertex comes with its source edge and fraction, to carry weights or other per-vertex values; a probe
  tries planes on one mesh. No other header changed.

1.11.1:
- `mk_refit_check` measures the gap face to face, not only from vertices to faces, so two faces nearer than `gap_ok`
  with no vertex near read as a contact (and `mk_refit` no longer returns `MK_REFIT_OK` short of its own gap).
- `mk_refit` grows toward a target until it is met from under, halving back once over it (it could stop on a build
  over the target and return the ungrown part); its lattice box is that of the vertices faces use, so a stray vertex
  costs nothing; sizes past a double's range are refused; a grown piece is no longer counted lost.

1.11.0:
- `mk_refit.h`: a part rebuilt closed, uncrossed and clear of the meshes round it, every piece kept, on a signed
  distance field in a band on sparse tiles, retried with a wider gap on contact and optionally grown toward a target
  volume; and `mk_refit_check`, the contact test it uses, for a caller's own check. No other header changed.

1.10.2:
- `mk_minmax.h`: its order of zeros, -0 below +0, is the contract, the same on every machine (glibc 2.44 agrees; older ones
  may not). The comments and tests say so; no result changes.
- `mk_rate_arrhenius` no longer gives NaN, 0 or INFINITY where a reciprocal of a temperature under 2^-1024 K overflows and the
  answer is representable; every other input gives the bits it gave.

1.10.1:
- `mk_rate_walther_fit` refuses a second point at 0 K or INFINITY; it accepted one and gave a curve with no temperature in
  it.

1.10.0:
- `mk_rate.h`: how a rate, a relaxation time or a viscosity follows temperature, each law with its reference temperature
  as an argument: a factor per width of warming (a Q10), Arrhenius, WLF and Walther (ASTM D341). No other header changed.

1.9.0:
- `mk_vcache.h`: `mk_vcache_order` reorders a triangle list for the post-transform vertex cache by Forsyth's method,
  with integer scores, so the result is the same bytes everywhere; `mk_vcache_acmr` gives an order's average cache
  misses per triangle under a FIFO cache. No other header changed.

1.8.0:
- `mk_minmax.h`: fmax, fmin, fmaxf and fminf inline, with glibc's results bit for bit; `MK_MINMAX_LIBM` turns the
  library names in a unit into them, for use with `-include`.

1.7.0:
- Every part is frozen; the guarantees of the mesh parts, `mk_fftm` and `mk_hhd_split` are listed under Stability.
- `mk_fftm` writes out radices 5 and 7, takes other primes to 61 by pairs and larger ones by Bluestein's chirp z, and
  rounds its twiddles correctly: lengths with a large prime factor run up to hundreds of times faster, and every
  result's last bits change.
- `mk_hhd_split` transforms along x when that costs less, so a height whose 2 ny has a large prime factor runs as fast
  as any other, and its results change in the last bits; `mk_hhd_read` gains `foe_rms`, the focus fit's residual.
- `mk_decimate` runs about three times faster on large meshes, refuses a triangle lower than `minalt` (the ninth count
  in `refused`), and takes the lower-numbered vertex first on equal costs, so results change where costs tie.
- `mk_decimate_map`: `mk_decimate` with each result face's input face, so groups and other face data carry over.
- `mk_graft_stitch` returns 3 for a split, 4 for a zero-area triangle and 5 for new crossing pairs, reports why on -1,
  and moves the patch's inside with its rim; `mk_graft_report` gains fields at its end. Results change.
- `mk_overlap_volume`'s comments say that `vol_a` and `vol_b` are whole volumes only with `MK_OVL_ALL`; its results
  are unchanged.
- `mk_sepvol` in held mode smooths each round's moves in space and makes no fold over 90 degrees; in both modes it
  hands back the state of fewest inside vertices plus crossing pairs, with status bits 64 (`MK_SEPVOL_STILL_INSIDE`)
  and 128 (`MK_SEPVOL_PAIRS_ROSE`), and reports fold lengths (`fold0`, `fold1`). Results change.
- `mk_sepvol_multi` pushes a mesh out of several held meshes in one call, each kept separate, and `mk_sepvol_restore`
  gives volume back where there is room.
- The report structs that grew (`mk_dec_report`, `mk_graft_report`, `mk_hhd_read`, `mk_sepvol_report`) need their
  callers rebuilt.

1.6.4:
- The 64-bit `long` checks are spelled `_Static_assert`, so the headers compile as C11 again.

1.6.3:
- `mk_ode23s` chooses its own first step when `*h` is infinite, as `mk_dopri` does.
- The headers whose sizes and counts need a 64-bit `long` (mk_linalg, mk_sparse, mk_geom, mk_sdf, mk_hhd) refuse other
  targets at compile time.
- `make check` runs without meshcheck or an RNG header: those rows print SKIP, and the run ends `wrong: N, skipped: M`.
- t_ode reports the absolute error of y' = -2ty.
