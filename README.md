# mathkit

mathkit is a collection of tools for answering questions about numbers, measurements and shapes in programs written in C.
It can find where a curve crosses zero, measure the volume two shapes share, or pick out a faint tone in a noisy
recording. It can also fit a line to measurements, find a route around walls and follow a system as it changes
over time.

To repeat an experiment, give the random number generator the same two starting numbers, called the seed and stream
number. It produces the same sequence of integers on every supported machine. With the documented build settings,
the same inputs give the same answer when more processor cores on one machine share the work. Across machines,
the system math libraries can round a number differently, and that difference can carry into the result.

A program written for mathkit 1.7.0 or later can keep calling each released function the same way after an upgrade.
Results stay the same except for documented fault corrections. The test suite runs deliberately faulty versions of each
part that performs calculations. In this release the checks catch all but two of the planted faults.

To use mathkit in a C program, pick the file for your calculation. Include that file, called a header, and build
the program with the standard C and math libraries. The [build commands](#using-it) show how to use one or more
processor cores.

This is version 1.21.2 (`MK_VERSION` in `include/mk_version.h`).

mathkit is released under the [Mozilla Public License 2.0](#licence).

The [component guide](#component-guide) helps you choose a method and spot its limits. The
[technical reference](#technical-reference) gives the calls, examples, tests and sources, followed by
[changes by release](#changes).

## Component guide

### Solve equations that share unknowns

A network of springs couples the displacement at one joint to the forces at its neighbors. Linear algebra solves
those equations together. Dense methods store the whole table of coefficients. Banded and sparse methods save space
when each unknown touches only a few others. Choose the solver to match the table. Conjugate gradients needs a
symmetric, positive-definite system, as in a spring network with its rigid motions held. The sparse solvers work by
successive estimates and can stop short of the requested accuracy. Store the right-hand side and the estimated
solution in separate arrays.

`mk_linalg.h`, `mk_band.h`, `mk_symeig.h`, `mk_svd.h`, `mk_ozaki.h`, `mk_sparse.h`, `mk_krylov.h`, `mk_ilu.h`,
`mk_amg.h`. [Linear systems and matrix products](#linear-systems-and-matrix-products)

### Find a crossing or a best fit

To find when a curve crosses zero, scan for neighboring samples on opposite sides, then narrow that interval.
A scan can step over two crossings or miss a curve that just touches zero. To fit several settings at once,
choose a quantity to minimize, such as the error between a model and its measurements. The kit can estimate
how that error changes as each setting moves. Its constrained methods accept a lower and upper bound per setting.

`mk_root.h`, `mk_opt.h`, `mk_bopt.h`, `mk_jac.h`. [Roots and optimization](#roots-and-optimization)

### Read between samples or total a quantity

Interpolation estimates a value between known samples. The shape-preserving curve keeps a rising sequence rising,
and queries past either end return the endpoint value. Integration estimates a total, such as the area under a
curve, from a weighted set of samples. Rules are available for lines, triangles, tetrahedra and eight-cornered cells.
The shape of the cell and how rapidly the quantity varies determine which rule is accurate enough.

`mk_interp.h`, `mk_quad.h`, `mk_hexq.h`. [Interpolation and integration](#interpolation-and-integration)

### Follow change over time

Give a time stepper the current state and a rule for how fast it changes. It can predict the next position of a
moving object or follow a process that changes quickly at first and slowly later. The adaptive BDF solver adjusts
its step to meet an error target for each quantity. It advances forward in time and stores a full table of how the
quantities affect each other, which limits the size of problem it can handle. Temperature laws supply rates to such models.

`mk_ode.h`, `mk_bdf.h`, `mk_rate.h`. [Time evolution and temperature](#time-evolution-and-temperature)

### Find the frequencies in a signal

A spectrum shows how much of a recording lies at each frequency. Transforms split samples into waves, filters reduce
or emphasize a band, and smoothing can reveal a trend or estimate its slope. Choose the sample rate and the length
of the stretch you analyze. A longer stretch can distinguish closer tones but locates changes less precisely in time.
Filter designs also lose accuracy as the frequency approaches half the sampling rate.

`mk_fft.h`, `mk_fftv.h`, `mk_dct.h`, `mk_spec.h`, `mk_dsp.h`, `mk_smooth.h`. [Signals and spectra](#signals-and-spectra)

### Describe measurements or draw samples

Measure a typical value and its spread, fit a trend, or estimate how unusual an observed difference would be if
group labels could be exchanged. Related tools turn probabilities into thresholds and generate repeatable samples,
including points spread evenly through a box. The permutation test shuffles labels only within groups where they
are interchangeable. Its estimate still varies with the number and sequence of shuffles.

`mk_stats.h`, `mk_corr.h`, `mk_dist.h`, `mk_rng.h`, `mk_rvar.h`, `mk_sobol.h`. [Statistics and sampling](#statistics-and-sampling)

### Locate points and find paths

Rotate or align two sets of points, find the nearest triangle, or ask whether a point lies inside a surface. A mesh
represents a shape with connected triangles. The shortest route along its edges can be longer than one that crosses
its faces. The winding number measures the solid angle that the mesh covers at the query point, including when
the mesh is very small and the query is far away. For a floor plan, the grid search instead finds a least-cost route through free cells. Its clearance can
slightly overestimate the space available at a wall corner.

`mk_vec.h`, `mk_geom.h`, `mk_wind.h`, `mk_hull2.h`, `mk_reg.h`, `mk_geod.h`, `mk_path.h`.
[Geometry and paths](#geometry-and-paths)

### Build, measure or reshape a surface

Turn a surface into a grid of distances, build a surface from a grid, measure the overlap between two closed shapes,
or cut a shape into pieces that fit back together. Other methods simplify triangles, join patches and move overlapping
parts apart. Grid spacing sets the detail a grid can carry. A wall thinner than two grid steps can disappear when a
surface is rebuilt. The cut and repair calls report which geometric conditions their results meet.

`mk_sdf.h`, `mk_snet.h`, `mk_ovl.h`, `mk_sepvol.h`, `mk_dec.h`, `mk_graft.h`, `mk_refit.h`, `mk_cut.h`,
`mk_vcache.h`. [Surfaces and volumes](#surfaces-and-volumes)

### Work with a quantity at every grid point

A grid can hold the distance to the nearest feature or the direction of motion at every pixel. These tools compute
distances, separate image motion into expansion, rotation and a remaining component, or move points through a flow
that preserves volume up to the error from stepping through time. The Poisson solver recovers a field on a rectangular
grid with opposite faces joined or with its value fixed at zero on the boundary. In the joined case it removes the
average of the input before solving.

`mk_edt.h`, `mk_poisson.h`, `mk_hhd.h`, `mk_vpflow.h`. [Fields on grids](#fields-on-grids)

### Control rounding and repeat a calculation

When a small value is added to a much larger one, ordinary rounding can lose it. A pair of numbers can retain that
extra precision. A fixed order for adding many values lets a program check whether its processor and graphics card
agree. These headers also supply the kit’s version, rules for dividing threaded work, and single-precision arithmetic
settings. The extra-precision error bounds depend on the range of the inputs and results.

`mk_version.h`, `mk_par.h`, `mk_minmax.h`, `mk_dd.h`, `mk_red.h`, `mk_f32.h`.
[Arithmetic and reproducibility](#arithmetic-and-reproducibility)

## Technical reference

Start with the [build commands](#using-it) or go straight to the [calls by family](#headers). Each family links to its [known limits](#known-limits) and includes its tests and sources.

<details>
<summary>Full inventory of methods and dependencies</summary>

mathkit is a header-only C23 kit of numerical and geometric methods: dense linear algebra (small systems, the symmetric
eigenproblem, the SVD), banded Cholesky, sparse Krylov solvers, incomplete LU and multigrid, FFTs, cosine and sine
transforms and spectral analysis, digital filters (biquads and their designs, A-weighting, FIR design, fractional
delay, allpass), Poisson's equation on grids, quadrature (with symmetric rules on the hexahedron), ODE steppers and a
variable-step, variable-order BDF integrator with error control for stiff problems, optimizers (inside a box of bounds
too) and finite-difference Jacobians, one-dimensional roots and minima, distribution functions (log Gamma, the
incomplete gamma, normal, chi-square and Student's t), statistics (quantiles, correlation, regression, histograms),
interpolation, random numbers and variates (exponential, gamma, beta, Dirichlet, Poisson, binomial), quasi-random
points (Sobol's sequence, scrambled or not, and Halton's radical inverse), rate laws in temperature, distance
transforms of grids, smoothing of sampled signals (Savitzky-Golay filters and their derivatives, a running median, a
Gaussian), double-double arithmetic and sums, the reduction tree and single-precision rules GPU forms are checked
against, triangle-mesh geometry (BVH queries, a fast winding number for inside tests on open, broken or overlapping
meshes, signed distance grids, surface nets, a triangle order for the vertex cache, plane cuts into closed pieces),
shortest paths and geodesic distances over meshes (Dijkstra, fast marching), shortest paths for a walker on an
occupancy grid (A*, a clearance margin, waypoints by line of sight), rigid and similarity registration of point sets
(Horn's quaternion fit, ICP), and the convex hull of points in the plane on an exact orientation test.

It needs only libc and libm. Built with `-fopenmp`, its hot loops run on OpenMP threads; without it they run serially
and give the same results.

</details>

### Using it

Put `include/` on the include path and link with `-lm`. The headers contain the implementations.
Each header includes the others it needs.

```sh
cc -std=c23 -ffp-contract=off -O2 -I mathkit/include prog.c -lm            # serial
cc -std=c23 -ffp-contract=off -O2 -fopenmp -I mathkit/include prog.c -lm   # OpenMP threads
```

Here is a complete `prog.c` for the commands above. A thermometer reads 18 degrees at noon and 22 two hours
later. Linear interpolation gives 20 degrees halfway between the readings.

```c
#include <stdio.h>
#include "mk_interp.h"

int main(void)
{
    const double hours[] = {0.0, 2.0};
    const double degrees[] = {18.0, 22.0};
    printf("%.1f\n", mk_linear_eval(hours, degrees, 2, 1.0));
    return 0;
}
```

Run `./a.out` to see `20.0`.

<details>
<summary>Solve sparse systems with three choices of preconditioner</summary>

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

</details>

<details>
<summary>Find a path with room for a walker</summary>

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

</details>

<details>
<summary>Compiler flags, supported platforms and warning checks</summary>

- `-std=c23`: the headers are C23; they also compile as C11 and C17 (the tests check C11).
- `-ffp-contract=off` is required. It stops the compiler from fusing `a * b + c` into one FMA, which changes rounding
  with the target and the optimization level. The kit's results are meant to be reproducible (the same at any thread
  count, with or without OpenMP), and the tests compare many of them bit for bit. Where the kit wants an FMA it calls
  `fma()`. Give the flag explicitly: compilers differ in their default. Results can still differ between C libraries
  where they go through libm functions such as `sin`, `cos` and `exp`.
- `mk_dsp.h` keeps a fixed order of operations, and a design checks coefficients after their arithmetic (equal-pole
  designs first select their order), so a program that computed the same expressions itself keeps its bits when it moves
  onto the calls. With `-ffp-contract=off` and without `-ffast-math` that holds in any program. Under `-ffast-math` or
  FMA contraction a compiler may rewrite an inlined expression differently in different places, so there it holds only
  as far as the caller's own build shows.
- Don't build with `-ffast-math`: it lets the compiler drop the NaN and infinity checks and reorder the compensated
  sums.
- LP64 only (64-bit `long` and pointers). The size checks rely on it: mk_linalg.h, mk_sparse.h, mk_geom.h, mk_sdf.h
  and mk_hhd.h, and the headers that include them, stop the build elsewhere with a `static_assert`.
- Each header compiles alone without warnings at `-Wall -Wextra -Wpedantic -Werror`, with and without `-fopenmp`, and
  under GCC's `-Wdouble-promotion` (clang's warns at every widening, in assignments and returns too, and still warns
  here).

</details>

### Testing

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
- every planted fault but two is caught. The headers hold 817 test-only faults, each under `MK_MUTATE == N`.
  check.sh builds the fault's test with `-DMK_MUTATE=N`, and the test must print a FAIL row; a timeout, a crash or a
  bare nonzero exit is not a catch (the rules are in `test/judge.sh`). Never define `MK_MUTATE` outside the tests;
- `t_par`, built with `-fopenmp`, gives the same bytes at 1, 2 and 12 threads, and its result hashes (BITS lines) equal
  those of a build without OpenMP;
- the checks discriminate: `test/negctl.sh` shows each thread row that no planted fault reaches failing on a known-bad
  input (those of `t_poisson` and `t_dct`, against copies whose runs of lines follow the thread count, among them),
  and `test/drvctl.sh` shows each of judge.sh's verdicts on a known-bad program.

<details>
<summary>External test inputs and skipped checks</summary>

The mesh rows in check.sh use an external closed-mesh checker, `meshcheck`, which is not part of this repository.
check.sh runs `$MESHCHECK` when it is set (`make check MESHCHECK=path`), else `meshcheck` on `PATH`. With neither, each
of the 35 mesh rows prints SKIP, so an otherwise clean run ends with `wrong: 0, skipped: 35` (or more); a `MESHCHECK`
that is not an executable is WRONG. check.sh runs `$MESHCHECK -t FILE.obj` on the OBJ files that t_snet, t_sepvol,
t_dec, t_graft, t_refit and t_cut write, and reads the second line as tab-separated fields: the Euler characteristic
in field 8, the genus in field 9, the signed volume in field 19 (positive for an outward mesh), and `clean` or `FAULT`
in the last field.

Two more rows skip when what they need is missing: t_rng's bit-for-bit comparison with an independent xoshiro256**
header (`make check RIBBON_RNG_H=path/ribbon_rng.h`, a header that defines `RbRng`, `rb_seed` and `rb_next`), and
t_interp's search of a 2^30-node table, whose 8 GiB `MAP_NORESERVE` mapping is refused under strict overcommit or an
address-space limit.

</details>

### What the tests check

The [header families](#headers) describe the checks for individual methods.

<details>
<summary>Checks across headers and known gaps in fault coverage</summary>

- t_regr: exact inputs that once gave wrong results, hangs or overflows in mk_ovl, mk_dec, mk_graft, mk_geom and mk_sdf;
  calls that could hang run in a child process under a CPU limit.
- t_hooks: rows that replace a library call for the headers they include: malloc failing at each of `mk_fft3_c`'s
  allocations (refused, the data untouched), malloc(0) NULL for the empty integrators and solvers, malloc's memory
  filled with 0xA5 under a negative crush threshold (`mk_sepvol` hands back its input), memcpy ending a child at
  `mk_snet_build`'s first pass with INT_MAX iterations, and `mk_rvar`'s draws fixed for beta, Dirichlet and gamma at
  shapes and scales past the range.
- test/docs.sh checks the version, planted-fault count and release entries. The module tests also check the documented
  Thomas pivot threshold, GMRES array separation, winding scale, header implementations and near-Nyquist test band.
- t_par: with `-fopenmp`, the threaded calls listed in t_par.c at 1, 2 and 12 threads (distance transforms, GMRES, the
  AMG build and reductions among them), batches against single calls, and BITS hashes.

No test reaches the NaN guard in `mk_bdf_step`'s error norm with a finite value after the NaN (its Newton change
spreads a NaN to every component, so no input shows it), the rule in `mk_graft_init` that puts a vertex just
off the seam on its neighbours' side (planted fault 372, which changes results only on large meshes), or `mk_refit`'s
margin on carrying a node's inside state (planted fault 423: without it, a node within rounding of a face on a tile's
face can take one sign in one tile and the other in its neighbour, and the surface opens there; seen once in a
30,000-triangle part at h 0.1 mm). `mk_cut`'s `MK_CUT_SPLIT` is reached by large snaps,
points at the surface and a loop's side holding two regions (rows in t_cut and the fuzz harness).

</details>

### Threads and determinism

Results do not depend on the thread count. Work is cut into blocks whose length depends only on the item count (4096
items, or longer so there are at most 256 blocks; `mk_par.h`). Each block runs serially, and a sum adds the blocks'
partials in block order, never through OpenMP's `reduction`. So a sum over more than 4096 items is a sum of block
partials, not one running sum, at any thread count and without OpenMP. The lines of the transforms (cosine, sine and
distance) are independent, so no sum crosses lines, and a line is computed whole by one thread. The `mk_red` calls
compute each of their groups serially and merge the groups in one fixed tree. None of these uses the block scheme.
Called inside the caller's own parallel region, the kit's loops run on the calling thread (OpenMP's default of one
active level).

<details>
<summary>Which operations use threads and how to schedule small calls</summary>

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
`mk_ilu_pc` are serial (as IC(0)'s triangular solves are). `mk_ozaki_gemm_ref` also threads its output tiles, `mk_ozaki_decode` its rows, and
`mk_ozaki_dgemm` its residue accumulation and output rounding. Without `-fopenmp` the pragmas compile out.

On a machine busy with other work, set `OMP_WAIT_POLICY=passive` and `OMP_NUM_THREADS` to the free cores. With
libgomp's default spin-waiting, threads waiting at a barrier compete with the other work: on a loaded x86-64 desktop,
CG on a 64^3 grid ran about 30 times slower on 12 threads than on one. Threads pay most in `mk_sdf_mesh` and the batch
queries; CG and BiCGSTAB are memory-bound and gain little.

Each call opens its own parallel regions, and `mk_sdf_mesh`'s sweeps wait at a barrier after every diagonal of tiles,
so many small grids pay far more in waiting than in work: 164 small `mk_sdf_mesh_box` calls, each threaded, took 105 s
on a 12-thread desktop at a load of 17 to 24, and 1.6 s run one call a thread, each serial inside. For many small
grids, make the calls from inside your own parallel region, one a thread (OpenMP's default of one active level then
runs a call's regions on the calling thread alone), or build the calling file without `-fopenmp`.

</details>

### Stability

Every part is frozen: from version 1.7.0 on, each call's arguments stay the same, and so do its results, except where
a fault is corrected (each such change is recorded in Changes). A better method comes later as a new function beside
the old one (`mk_decimate2`, say), never as a changed result under the same name. Names ending in an underscore (`mk_dop_`, `MK_PAR_FOR_`, `mk_bvh_count_wind_`) are internal, even where a test
calls them. A struct the kit fills can gain fields: 1.20.1 adds `tc` to `mk_bdf_state` (after `t`; 1.20.2 `rs` and `cs`
after `ds`) and `scale` at the end of `mk_ilu` and of `mk_wind`, and `MK_REFIT_FAR` (4) as a value of
`mk_refit_report`'s `edge_fail`; 1.20.4 adds `wn2` at the end of `mk_wwelford` and `used` at the end of `mk_refit_obj`,
so the files of a program that share these structs are rebuilt together.

<details>
<summary>Numerical, mesh and reproducibility guarantees by method</summary>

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
- `mk_decimate` preserves the components and genus of a closed input with no crossing pair and introduces no
  crossing pair. With a positive `dist` and no relaxed clean-up collapse, every removed vertex lies within `dist` of
  the result and every result sample within `dist` of the input. Under the ordinary collapse rules, the total length
  of folds over 90 degrees cannot increase, and an input whose triangles all meet `minalt` keeps that minimum height.
  The sphere test checks that the volume change is at most `dist` times the input area. A zero `dist` disables the
  distance check. The optional clean-up is on by default and its second attempt can waive the distance, fold and
  height checks. The report counts those collapses in `relaxed`. `mk_decimate_map` names each result face's input face.
- `mk_sepvol`: vertices only move (the same vertices in the same order, the same faces) and the moved mesh gains no
  crossing pair with itself; inside vertices plus crossing pairs never end above the input's, and bit 128
  (`MK_SEPVOL_PAIRS_ROSE`) says when the crossing pairs alone did; in held mode no fold over 90 degrees is made; the
  volume before and after is reported. `mk_sepvol_multi` takes several held meshes in one call, each kept separate;
  `mk_sepvol_restore` gives volume back without crossing, entering or sweeping over a held mesh.
- `mk_overlap_volume` estimates shared volume on a lattice. With `MK_OVL_ALL`, `vol_a` and `vol_b` estimate
  each mesh's whole volume. At h 0.2 mm the errors on two organ-sized examples were both within 0.05 % of signed
  volume (0.010 % and 0.038 %). Accuracy depends on the shape and grid spacing.
- `mk_graft_stitch` returns 0 only for one retained closed piece wound as S is, with no pinched vertex,
  no new triangle of zero area and no more crossing pairs than S had. Dropped pieces totaling over 1 % of S's
  absolute volume set the split flag. A retained piece wound against S, or inverted pieces totaling over 1 %
  of the retained piece's absolute volume, set the inversion flag. These faults, an open result, a zero-area
  triangle or new crossings give a positive code with the result. A return of -1 gives a reason.
- `mk_mtet`: closed and manifold inside the box, wound outward, no triangle with |2A| under 0.01 h^2; a part with no
  solid or gap thinner than 2 h keeps its components and Euler characteristic, and a ball's volume is low by about
  (h/R)^2 / 2.
- `mk_refit`: a result with status `MK_REFIT_OK` is closed, has no crossing pair, a positive volume, and passes
  `mk_refit_check` against every obstacle given: no crossing pair with it, no vertex inside it (when it is closed) or of
  it inside the result, and a least gap, face to face, of at least `gap_ok`. With a target volume the part grows only while it stays
  under the target, so it ends over it only when the build without growth already is. Its bytes are the same at any
  thread count. With a target edge (`edge` not 0) the same holds for the result: it is the surface decimated toward the
  edge (`edge_status` `MK_REFIT_EDGE_MET`) only when that one passes every check above and every vertex of the build is
  measured within `edge_bound` of it (each vertex's nearest face through a tree, in double, with mk_geom's rounding
  slack of 2^-49 of the largest coordinate counted against the bound), else the build it came from
  (`MK_REFIT_EDGE_FINER`, `edge_fail` the decimated one's status, or `MK_REFIT_FAR` for a clear one past its bound).
  If the target already permits at least the build's vertex count, the build is returned with `MK_REFIT_EDGE_COARSE`.
  With `edge` 0 (`mk_refit_defaults`) the result is the same bytes as without the field, whatever the other target
  fields hold.
- `mk_cut_loops` and `mk_cut_clip`: on 0, every region with its caps (`mk_cut_piece`) is closed and wound as the input,
  each cap's vertices and triangles are those of both regions it closes (wound opposite), the regions' volumes sum to the
  split surface's, every new vertex is `V[a] + t (V[b] - V[a])` of its source edge bit for bit, and no input vertex moves
  farther than `snap`, nor any but those a loop passes through.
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
- `mk_rvar_*` draws stream words in the order given in the header through `mk_rng_u01`, `mk_rng_u53` and
  `mk_rng_gauss`. A valid exponential draw and a Poisson draw with mean below 10 each use exactly one word.
  A binomial with n min(p, 1 - p) below 10 uses one word, except that n = 0, p = 0 or p = 1 uses none.
  Repeating these draws on a CPU or GPU gives the same bytes when stream words, arithmetic and math-library
  rounding match. `mk_rvar_exp(g, r)` is `-log(mk_rng_u01(g)) / r` bit for bit.
- `mk_dd_*`: each operation is the published algorithm step for step (Joldes, Muller and Popescu 2017; the square root
  Lefèvre et al. 2023), so its result is within the proved bound: relative error at most 3 u^2 / (1 - 4 u) for
  `mk_dd_add` and `mk_dd_sub`, 2 u^2 for `mk_dd_add_d` and `mk_dd_mul_d`, (4 u^2 + u^3 / 2) / (1 + u)^2 for
  `mk_dd_mul`, 15 u^2 + 56 u^3 for `mk_dd_div`, 3 u^2 for `mk_dd_div_d`, 25/8 u^2 for `mk_dd_sqrt` on inputs at least 2^-968 (u = 2^-53),
  without underflow or overflow; every result normalized; a zero, infinite or NaN result the plain operation's.
- `mk_sg_*`, `mk_median_filter`, `mk_gauss_*`: each output is the same sums in the same order at any stride and in
  place, so the same bytes on every machine (the Gaussian's weights through libm's `exp` aside); the Savitzky-Golay
  weights are the exact rational ones rounded to nearest where they are at least 2^-20 of the largest, the others
  within 2^-70 of it; the running median is the same bytes as sorting each window by value and position.

</details>

### Conventions

<details>
<summary>Names, defaults, sizes and data layout</summary>

- Names: functions and types `mk_*`, macros and constants `MK_*`. Options come in a struct that the header's
  `mk_*_defaults` fills (`mk_jac`, `mk_gmres`, `mk_cheb`, `mk_amg`, `mk_dec`, `mk_refit`, `mk_cut`, `mk_root`, `mk_icp`,
  `mk_path`, `mk_theil`, `mk_bdf`, `mk_ilu`); where a call says so, NULL stands for the defaults. The headers identify defaults and thresholds selected without measurement, including `mk_root`'s 200 steps, `mk_icp`'s 100 fits and rtol 1e-6, `mk_path`'s soft band
  (one radius) and soft cost (1), `mk_bdf`'s rtol (1e-6), atol (1e-9), 8 equal steps before a stop and Newton rate (0.2)
  that asks for a new Jacobian, `mk_ilu`'s ILUT droptol (1e-3), fill (10) and pivot tolerance (1e-10 of a row's largest
  entry), `MK_WIND_BETA_MAX` (64, the upper bound on beta; the default doubling sequence tries 3, 6, 12, 24, 48 before
  the exact sum), and `mk_reg_horn`'s tie thresholds. `mk_wind` has no options struct: the accuracy, `beta`,
  is `mk_wind_at`'s argument (the method's authors use 2), and `mk_wind_inside` starts at `MK_WIND_BETA_FIRST`, 3,
  measured: there its first walk decided every point of the tests' closed meshes. `mk_theil`'s defaults follow the estimator definition (its defaults are every pair and `mk_theil_sen`'s median). `mk_smooth`, `mk_dd`, `mk_sobol` and `mk_hexq` have
  no options struct or arbitrarily selected default; the Gaussian's truncation is the caller's argument (scipy's default is 4).
- Most real-valued calls use doubles. Single precision is used for `mk_sdf`'s stored distances, scalar
  fields read by `mk_snet_build_iso`, `mk_mtet` and `mk_graft_patch`, `mk_edt`'s grids, `mk_recip_f32`'s output
  table, and `mk_theil_slope_f32`'s arrays and workspace. `mk_red_sum_f32` and `mk_red_dot_f32` take float inputs,
  and `mk_fmaxf` and `mk_fminf` operate on floats. An `mk_dd` is a normalized `{double hi, lo;}` pair with hi
  rounded to nearest.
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

</details>

<details>
<summary>Return codes and callback signatures</summary>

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

</details>

<details>
<summary>Allocation, borrowed data and sharing between threads</summary>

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
  beyond their arrays, and nothing in `mk_dsp.h` allocates. `mk_amg_build` and `mk_cheb_init` allocate; free with
  `mk_amg_free` and `mk_cheb_free` (safe after a failed build). `mk_gmres_op` takes a work array of
  `MK_GMRES_WORK(n, m)` doubles from the caller, or NULL to allocate within the call.
  GMRES requires disjoint `b` and `x` arrays because it reads the right-hand side again after each update. `mk_sg_apply` and
  `mk_gauss_apply` take a work array of `mk_sg_work(s, n)` or `mk_gauss_work(g, n)` doubles, or NULL to allocate within
  the call; a work array must not share elements with x or y.
  `mk_path_map_init` builds a map and `mk_path_find` a path; free them with `mk_path_map_free` and `mk_path_free`
  (safe after a failed call). `mk_path_find` allocates 25 bytes a cell of scratch and frees it within the call.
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

</details>

<details>
<summary>Non-finite values, units, transform scaling and tie rules</summary>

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
  are in radians, except `mk_dec_opts`' `minangle` and `fold`, in degrees.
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

</details>

### References

Each family below includes sources for its methods. The matrix-product example also cites the papers behind its integer arithmetic.

mk_sobol.h and mk_hexq.h carry, beside their tables, the copyright and licence notices of the data they hold, as those
licences ask: Joe and Kuo's for the direction numbers, PyFR's for Witherden and Vincent's rules, Diallo and Worku's for
theirs.

### Licence

mathkit is licensed under the Mozilla Public License 2.0. The full text is in [LICENSE](LICENSE).
The Joe–Kuo direction numbers retain their BSD notice in `mk_sobol.h`. In `mk_hexq.h`, the PyFR quadrature
tables retain their BSD 3-clause notice and the Diallo–Worku tables retain their MIT notice.

## Headers

Each header's top comment describes its method, layouts and limits; each call's comment gives its arguments and
return values.

### Linear systems and matrix products

| header | what | main calls |
|---|---|---|
| [`mk_linalg.h`](include/mk_linalg.h) | small dense matrices; a tridiagonal solve, also factored once for several right-hand sides | mk_lu, mk_chol, mk_lstsq, mk_sym_jacobi, mk_tridiag, mk_tridiag_lu, mk_tridiag_lu_solve, mk_solve3 |
| [`mk_band.h`](include/mk_band.h) | banded symmetric positive definite systems by Cholesky, whole or partial (the trailing block left as its Schur complement) | mk_band_chol, mk_band_fwd, mk_band_back, mk_band_solve |
| [`mk_symeig.h`](include/mk_symeig.h) | the dense symmetric eigenproblem past about 30 unknowns: Householder tridiagonal reduction, implicit QL | mk_sym_eig |
| [`mk_svd.h`](include/mk_svd.h) | the thin singular value decomposition of a dense matrix of any shape (Golub-Kahan) | mk_svd |
| [`mk_ozaki.h`](include/mk_ozaki.h) | reproducible binary64 matrix products through exact INT8 planes and CRT; globally truncated 53-bit operands, exact slab sums, one final rounding | mk_ozaki_make_plan, mk_ozaki_scales, mk_ozaki_encode, mk_ozaki_gemm_ref, mk_ozaki_decode, mk_ozaki_work_size, mk_ozaki_dgemm |
| [`mk_sparse.h`](include/mk_sparse.h) | CSR matrices, CG, BiCGSTAB, each also with a caller's preconditioner | mk_csr_from_triplets, mk_csr_from_bsr3_lower, mk_cg, mk_bicgstab, mk_cg_pc, mk_bicgstab_pc |
| [`mk_krylov.h`](include/mk_krylov.h) | restarted GMRES, matrix-free or on mk_csr; the Chebyshev smoother | mk_gmres_op, mk_gmres, mk_gmres_defaults, mk_cheb_init, mk_cheb_smooth, mk_cheb_pc |
| [`mk_ilu.h`](include/mk_ilu.h) | incomplete LU factorizations, a preconditioner for BiCGSTAB and GMRES: ILU(k) by levels of fill (ILU(0) to the complete LU), ILUT by a dual threshold in each row's own scale; A's order or reverse Cuthill-McKee's; a pivot rule that is IC(0)'s on a symmetric positive-definite matrix whose rows' largest entries are their diagonal entries | mk_ilu_build, mk_ilu_pc, mk_ilu_free, mk_ilu_defaults; MK_ILU_K, MK_ILU_T, MK_ILU_NATURAL, MK_ILU_RCM |
| [`mk_amg.h`](include/mk_amg.h) | smoothed-aggregation algebraic multigrid, a V-cycle preconditioner | mk_amg_build, mk_amg_pc, mk_amg_free, mk_amg_defaults |

CG and BiCGSTAB use `b` throughout the solve while updating `x`. For a nonempty system, passing the same array or
partially overlapping ranges returns -1 before `x` changes. This also applies to `mk_cg_pc` and `mk_bicgstab_pc`.
For `mk_csr_from_bsr3_lower`, the block-row offsets must be nonnegative and nondecreasing. Invalid offsets return
-1 with an empty matrix.

[Known limits for linear systems and matrix products](#limits-for-linear-systems-and-matrix-products)

<details>
<summary>What the tests check</summary>

- t_linalg: solve residuals, determinants, singular and indefinite refusals, least squares with dependent columns
  (two stored cases in test/data), a 6 x 6 symmetric matrix with known values, 3x3 paths, the tridiagonal solve's
  backward error on random systems, refusals; `mk_tridiag_lu` and `mk_tridiag_lu_solve` on 4 right-hand sides of 200
  random diagonally dominant systems (n 1 to 1000) give `mk_tridiag`'s answers bit for bit with a, b and c unchanged;
  one factoring of the 9-node -1, 2, -1 system gives both known answers (d = 1 and d = e0) to rounding; their refusals
  (a zero pivot, a pivot 1e-17 of its row that needs pivoting, a NaN in b, n 0, a NaN right side); the pivot test's
  edge for both: a pivot of exactly 2^-52 of its row refused, one just over taken.
  Also mk_lstsq's refusals of a NaN b and of an answer past the range; x = 2^1023; a residual of 1e200.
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
  matrix and a bidiagonal with a 0 on its diagonal (the zero-chasing paths), the zero matrix; refusals.
  Also a value past the range refused, tall and wide; u alone and vt alone the same as both.
- t_band: x and L against `mk_chol`'s dense ones for n 1 to 200 and bandwidths 0 to 20 (past n among them), within
  8 (bw + 1) eps; a partial factor's trailing block against the dense Schur complement, and forward, a dense Schur solve
  and back against A's solution; bandwidth 0 exactly; n 0; refusals (indefinite, an infinite pivot, a NaN, nstop past n,
  bw -1, n -1).
  Also a column of bandwidth INT_MAX (its stride in size_t; an int would overflow, which -fsanitize=undefined shows).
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

</details>

<details>
<summary>Sources for these methods</summary>

- mk_symeig.h: Golub and Van Loan 2013, "Matrix Computations", fourth edition, section 8.3 (Householder
  tridiagonalization, the symmetric QR step); the implicit QL step as in EISPACK's tql2 (Smith et al. 1976, "Matrix
  Eigensystem Routines: EISPACK Guide").
- mk_svd.h: Golub and Kahan 1965, "Calculating the singular values and pseudo-inverse of a matrix". Golub and Reinsch
  1970, "Singular value decomposition and least squares solutions". Golub and Van Loan 2013, section 8.6.
- mk_band.h: Golub and Van Loan 2013, section 4.3 (banded systems).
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

</details>

#### Exact integer planes for binary64 matrix products

<details>
<summary>Plan, worked call, error bounds, tests and sources</summary>

`mk_ozaki.h` implements the INT8 form of Ozaki scheme II. A row of A and a column of B each get a power-of-two
scale; their scaled entries are truncated toward zero to integers of magnitude below 2^53. Each integer is encoded
as balanced residues modulo pairwise-coprime integers no larger than 256. Exact INT8 x INT8 -> INT32 products,
followed by the Chinese remainder theorem, recover the integer dot products. They are rounded once to binary64,
directly at the output exponent, including subnormal results. The result is the correctly rounded product of the
truncated operands. It is the correctly rounded original product when the conversion loses no bits.

```c
#include "mk_ozaki.h"
#include <stdlib.h>

mk_ozaki_plan p;
/* Choose for an intended slab length; this plan also handles a larger K through exact slab sums. */
int rc = mk_ozaki_make_plan(&p, 16384);
size_t bytes = rc ? SIZE_MAX : mk_ozaki_work_size(&p, m, n, k, 0);
void *work = bytes && bytes != SIZE_MAX ? malloc(bytes) : NULL;
if (!rc && bytes != SIZE_MAX && (!bytes || work))
    rc = mk_ozaki_dgemm(&p, m, n, k, a, lda, b, ldb, c, ldc, 0, NULL, NULL, work, bytes);
else
    rc = -1;
free(work);
```

The matrices are row-major: A is m by k, B is k by n, C is m by n; leading dimensions include any padding.
Inputs, output and workspace must not overlap. The call allocates nothing. `mk_ozaki_work_size` returns the exact
required byte count, or `SIZE_MAX` for an invalid plan, slab size or overflowing size. Pass malloc-aligned storage
of at least that size. Its storage is two residue planes, one INT32 product, exact per-output CRT and sum states,
and the row/column exponents. The plan is small fixed storage, needs no freeing, and may be shared by threads.

`mk_ozaki_make_plan` takes positive K up to 1,109,237. It selects the fewest channels satisfying P > K*2^107 and
K*r^2 <= INT32_MAX, then the largest K limit among those choices. The exact finite search over moduli 2..256 gives
14 channels through K=10, 15 through 2,052, 16 through 151,647, and up to 24 through 1,109,237. A plan made for
16,384 therefore permits slabs through 151,647. A request above 1,109,237 has no single-slab plan; construct a plan
for a smaller K and pass the larger K to `mk_ozaki_dgemm`. Its slab argument is zero for the plan's maximum, or a
positive size at most `p.k_max`. Row/column scales are chosen across the full input before splitting. Slab products
are added as exact signed integers, so changing the split cannot change a bit.

The phases are also callable separately. `mk_ozaki_scales` writes one unscale exponent per row (`by_column=0`) or
column (`1`); `mk_ozaki_encode` uses those exponents to write one channel's plane. Keep the original exponents
when passing only a slab. `mk_ozaki_decode` accepts all channel products, separated by `plane_stride` elements
with `ldplanes` elements between rows, and writes their single-slab result with supplied row/column exponents.
Its products must come from at most `p.k_max` terms. Never add separately decoded doubles to emulate exact slabs;
the whole call performs the necessary integer accumulation before rounding.

A callback can replace the CPU GEMM. Its arguments are `(ctx,m,n,k,a8,lda8,b8,ldb8,c32,ldc32)`; it must return
zero only after writing the exact INT32 product, with every partial sum exact, and nonzero on failure. NULL uses
`mk_ozaki_gemm_ref`, whose independent output tiles use OpenMP when enabled. The whole call invokes channels and
slabs serially, allowing the callback to thread its own products. CPU thread count and summation order cannot
affect exact integer products. A GPU callback is an extension point; no GPU backend is included.

The whole call returns -1 for bad arguments, insufficient workspace, NaN/Inf inputs or callback failure, leaving
C unchanged. Empty output dimensions do nothing; K=0 writes +0 without input matrices or workspace. An exact
zero becomes +0, negative underflow becomes -0, and final overflow becomes signed infinity. The conversion uses
integer rounding to nearest even regardless of the floating-point rounding mode, which it leaves unchanged.

`test/t_ozaki.c` compares every result bit against an independent base-65536 exact-product oracle, checks the
separate phases, normal and subnormal ties, sticky bits, full exponent range, zero rows/columns, padded strides,
plan boundaries, different slab lengths and callback sum orders, and 1/2/all OpenMP threads. Its planted faults
1010..1021 cover coprimality, the INT32 cap, residue balance, CRT constants, double rounding, scale exponents,
rounding slabs early, ties, sticky bits, signed CRT recovery, negative zero and exponent-array size refusals. `test/bench_ozaki.c` reports CPU
timings separately; speed is not a correctness gate. The CPU path is a reference and reproducible implementation,
not a promise to outperform a native binary64 product.

References: Ozaki, Uchino and Imamura, "Ozaki scheme II: a GEMM-oriented emulation of floating-point matrix
multiplication using an integer modular technique", arXiv:2504.08009 (2025); Mazumder, Calotoiu and Hoefler,
"FP64 Is All You Want, INT8 Is All You Need, FP4/6/8 Is All You Have", arXiv:2609.37693 (2026), sections III-C,
III-E and IV-C. The table minimizes channel count subject to the sufficient window P > K*2^107 used there.

</details>

### Roots and optimization

| header | what | main calls |
|---|---|---|
| [`mk_root.h`](include/mk_root.h) | one-dimensional zeros and minima without derivatives (Brent); a bracket found by doubling or scanning a fixed grid through non-finite values | mk_root_brent, mk_min_brent, mk_root_expand, mk_root_scan, mk_root_defaults |
| [`mk_opt.h`](include/mk_opt.h) | Nelder-Mead, Levenberg-Marquardt, golden, L-BFGS, CMA-ES | mk_nm, mk_lm, mk_golden, mk_lbfgs, mk_cmaes |
| [`mk_bopt.h`](include/mk_bopt.h) | Nelder-Mead, CMA-ES and L-BFGS-B inside a box of per-variable bounds | mk_nm_box, mk_cmaes_box, mk_lbfgsb |
| [`mk_jac.h`](include/mk_jac.h) | a vector function's Jacobian by forward or central differences | mk_jac_fwd, mk_jac_cen, mk_jac_defaults |

[Known limits for roots and optimization](#limits-for-roots-and-optimization)

<details>
<summary>What the tests check</summary>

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
- t_jac: forward and central differences of a 4 x 3 function at points from 1e-12 to 1e3 against its exact Jacobian
  within truncation plus rounding, the identity exactly I (at 200000 random points from 1e-40 to 1e40 too), a central
  column within a step of overflow refused, typ unread beside typv, fx given or not, the calls counted, typ per
  component, steps that underflow (a NaN column and -1) and a subnormal step that does not, a step away from zero and
  one back from overflow, a value of f not finite, refusals.
  A central side rounding onto x refused at x = -1 as at +1; sides, and values of f, whose difference passes DBL_MAX.

</details>

<details>
<summary>Sources for these methods</summary>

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
- mk_jac.h: Dennis and Schnabel 1983, "Numerical Methods for Unconstrained Optimization and Nonlinear Equations",
  section 5.4 (the step, and dividing by the step the arithmetic takes).

</details>

#### Bracket scanning

<details>
<summary>Scan an interval and refine a crossing</summary>

`mk_root_scan(f, ctx, lo, hi, n, log_spacing, &a, &b)` samples exactly `n` points, including both endpoints,
in nondecreasing order. It returns 0 with the first adjacent pair of finite function values having opposite
signs or containing a zero. It still makes every callback after finding that pair. Pass the returned `a` and
`b` to `mk_root_brent` to refine the root; Brent evaluates its endpoints again. Brent rejects a NaN callback
result but can continue through an infinite one. A caller requiring every refinement value to be finite
can map infinity to NaN in its callback.

Use `log_spacing=0` for linear spacing or `1` for logarithmic spacing, which requires `lo > 0`.
Both ends must be finite, `lo < hi`, `n >= 2`, and the callback and two distinct output pointers must be
non-NULL. Invalid arguments return -1 without callbacks. Finding no bracket also returns -1; both failures
leave the outputs unchanged. Rounding can repeat a grid point. The scan allocates nothing and calls `f`
serially, so a caller can keep a callback counter or cache in `ctx`.

</details>

### Interpolation and integration

| header | what | main calls |
|---|---|---|
| [`mk_interp.h`](include/mk_interp.h) | 1-D PCHIP, natural cubic spline, linear | mk_pchip_eval, mk_spline_slopes, mk_hermite_eval |
| [`mk_quad.h`](include/mk_quad.h) | quadrature: 1-D, triangle, tetrahedron | mk_gauss_legendre, mk_quad_adapt, mk_tri_rule, mk_tet_rule |
| [`mk_hexq.h`](include/mk_hexq.h) | quadrature on the hexahedron with fewer points than Gauss products: fully symmetric rules of odd degree 1 to 21, weights positive and points inside (1, 8, 14, 34, 58, 90, 148, 199, 282, 369, 495 points); a rule carried onto a trilinear hexahedron | mk_hex_rule, mk_hex_map, MK_HEXQ_MAXDEG, MK_HEXQ_MAXPTS |

[Known limits for interpolation and integration](#limits-for-interpolation-and-integration)

<details>
<summary>What the tests check</summary>

- t_interp: PCHIP bit for bit against a reference implementation written out in the test (22000 queries),
  monotonicity, a natural spline on sin, straight lines, one-point tables, tiny secants, tables of 2^30 nodes.
  Also PCHIP on a line of slope 2^-1030; mk_locate between -2^1023 and 2^1023.
- t_quad: Gauss-Legendre exact to degree 2n - 1 and not past it (n 1..20), Kronrod 15 exact to degree 22 and its error
  estimate, endpoint singularities, an oscillatory integral, triangle and tetrahedron rules exact to their degree.
  Also mk_gk15 of the constant 2^1023; mk_quad_adapt's finite stop on x^-0.99.
- t_hexq: each rule's count by degree; every monomial x^a y^b z^c up to each rule's degree within its rounding bound in
  long double sums, and one of the next degree off by at least 1e-6 (so the degree is not higher); weights positive and
  summing to 8, points strictly inside, distinct, +0 never -0, the 48 symmetries kept; fewer points than the products
  of the same degree; `mk_hex_map` on the reference cube, on 20 parallelepipeds (polynomials of each rule's degree
  against Gauss's 11^3) and on 200 trilinear hexahedra (the volume against Gauss's 2^3 by every rule but the centre); a
  smooth integrand converging to 1e-14 at degree 21; in place; refusals (mirrored, flat, a NaN corner, a corner pushed
  through the centre, n -1); the unit cube moved by 11 offsets to 2^52 and a warped cell by 4 (every rule's weights the
  unmoved cell's bit for bit, the cube's places moved by the offset, each one rounding); a fold between the points
  (det J -1/256 at two corners) that every rule passes and its corners given as points refuse.

</details>

<details>
<summary>Sources for these methods</summary>

- mk_interp.h: Fritsch and Butland 1984, "A method for constructing local monotone piecewise cubic interpolants".
- mk_quad.h: Piessens, de Doncker-Kapenga, Überhuber and Kahaner 1983, "QUADPACK: a subroutine package for automatic
  integration" (the Gauss-Kronrod 7-15 constants). Radon 1948, "Zur mechanischen Kubatur" (7-point triangle rule).
  Keast 1986, "Moderate-degree tetrahedral quadrature formulas".
- mk_hexq.h: Witherden and Vincent 2015, "On the identification of symmetric quadrature rules for finite element
  methods", Computers & Mathematics with Applications 69(10) (degree 5 to 11, as PyFR 1.10.0 publishes them, under
  PyFR's BSD-style licence). Diallo and Worku 2026, "High-order symmetric positive interior quadrature rules on two and
  three dimensional domains", arXiv:2601.14488 (degree 13 to 21; their data, under the MIT licence). Hammer and Stroud
  1958, "Numerical evaluation of multiple integrals II" (the 14-point rule of degree 5).

</details>

### Time evolution and temperature

| header | what | main calls |
|---|---|---|
| [`mk_ode.h`](include/mk_ode.h) | RK4, Dormand-Prince, Verlet, ode23s, BDF | mk_rk4_step, mk_dopri, mk_verlet_step, mk_ode23s, mk_bdf_step |
| [`mk_bdf.h`](include/mk_bdf.h) | stiff problems: variable-step, variable-order BDF (orders 1 to 5; the NDFs as an option) with error control per component, the Jacobian kept from step to step, runs in pieces that carry on, y between steps from the formula's polynomial | mk_bdf, mk_bdf_defaults, mk_bdf_init, mk_bdf_run, mk_bdf_dense, mk_bdf_reset, mk_bdf_free |
| [`mk_rate.h`](include/mk_rate.h) | how a rate, a relaxation time or a viscosity follows temperature | mk_rate_q, mk_rate_arrhenius, mk_rate_wlf_log10, mk_rate_walther |

[Known limits for time evolution and temperature](#limits-for-time-evolution-and-temperature)

<details>
<summary>What the tests check</summary>

- t_rate: each law exactly 1 (WLF: 0) at its reference, and against its closed form in long double within the bound of
  its own roundings; a Q10 over 10 K; the activation energy that doubles a rate from 298.15 to 308.15 K; the equivalent
  time of a history of constant pieces, and back; the universal WLF pair moved 50 K, and its hold before the pole;
  Walther through its two points and between them; each refusal.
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

</details>

<details>
<summary>Sources for these methods</summary>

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
- mk_rate.h: Arrhenius 1889, "Über die Reaktionsgeschwindigkeit bei der Inversion von Rohrzucker durch Säuren". Andrade
  1930, "The viscosity of liquids". Williams, Landel and Ferry 1955, "The temperature dependence of relaxation mechanisms
  in amorphous polymers and other glass-forming liquids". Walther 1928, "The variation of viscosity with temperature";
  ASTM D341, "Viscosity-temperature equations and charts for liquid petroleum or hydrocarbon products".

</details>

### Signals and spectra

| header | what | main calls |
|---|---|---|
| [`mk_fft.h`](include/mk_fft.h) | radix-2 FFTs in 1-D to 3-D and for real input. The separate complex 1-D plan accepts lengths 1 to 2^29 | mk_fft_plan, mk_fft_c, mk_fft3_c, mk_rfft, mk_fftm_c |
| [`mk_fftv.h`](include/mk_fftv.h) | complex FFT of length 1 to 2^29 on vector registers: mk_fftm's transform (radices 8, 4, 2, 3, 5, 7, primes to 61 by pairs, Bluestein), faster | mk_fftv_plan, mk_fftv_c, mk_fftv_free |
| [`mk_dct.h`](include/mk_dct.h) | discrete cosine and sine transforms, types I to IV, lengths through 2^28 - 1 (cosine type I starts at 2, the others at 1), on strided lines or along a grid's axes | mk_dct_plan, mk_dct_pair, mk_dct_grid, mk_dct_work |
| [`mk_spec.h`](include/mk_spec.h) | windows, STFT, Welch spectra, coherence | mk_spec_init, mk_stft_frame, mk_welch, mk_csd, mk_coherence |
| [`mk_dsp.h`](include/mk_dsp.h) | digital filters: the biquad section (transposed direct form II) and the Audio EQ Cookbook's designs, sections of one or two real poles by the bilinear transform, IEC 61672's A-weighting, the one-pole coefficient and the two-pole rms, a Kaiser-windowed sinc lowpass FIR, a delay line read between samples (four-point Lagrange), the comb allpass; every rate an argument | mk_bq_run, mk_bq_set, mk_bq_lowpass, mk_bq_highpass, mk_bq_bandpass, mk_bq_peak, mk_bq_lowshelf, mk_bq_poles_lp, mk_bq_poles_hp, mk_aweight_init, mk_aweight_run, mk_onepole_a, mk_twopole_rms, mk_fir_lowpass, `mk_delay_*`, `mk_allpass_*` |
| [`mk_smooth.h`](include/mk_smooth.h) | smoothing of a strided line: Savitzky-Golay filters and derivatives, a running median, a Gaussian; four edge rules | mk_sg_coeffs, mk_sg_plan, mk_sg_apply, mk_median_filter, mk_gauss_plan, mk_gauss_apply, MK_SM_NEAREST, MK_SM_REFLECT, MK_SM_WRAP, MK_SM_INSIDE |

[Known limits for signals and spectra](#limits-for-signals-and-spectra)

<details>
<summary>What the tests check</summary>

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
- t_dct: every type against its definition in long double at every n to 160 and at 13 lengths to 4096 (primes and
  Bluestein lengths among them), two lines through one transform and one alone, a line at stride 3 the same bytes with
  the values between untouched, round trips over each factor, a sampled sine series, every line along each axis of a 3-D
  and a 2-D grid, refusals; with `-fopenmp`, a grid's bytes the same at 1, 2 and 12 threads and as without OpenMP.
  A grid pair of a line of 1e-20 beside one of 1 within the small line's own bound; a zero line beside it 0.
  Also one value 2^1023 under a scale of 1/4; a line past the range beside an ordinary one in a grid.

</details>

<details>
<summary>Sources for these methods</summary>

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
  and his estimates of ripple and transition width). Schroeder and Logan 1961, "Colorless artificial reverberation"
  (the comb allpass). Laakso, Valimaki, Karjalainen and Laine 1996, "Splitting the unit delay" (Lagrange interpolation
  for fractional delay).
- mk_smooth.h: Savitzky and Golay 1964, "Smoothing and differentiation of data by simplified least squares procedures",
  Analytical Chemistry 36(8); Gorry 1990, "General least-squares smoothing and differentiation by the convolution
  (Savitzky-Golay) method", Analytical Chemistry 62(6) (the Gram-polynomial weights at any place in the window).
- mk_dct.h: Makhoul 1980, "A fast cosine transform in one and two dimensions" (types II and III). Frigo and Johnson
  2005, "The design and implementation of FFTW3" (the definitions and their factors).

</details>

### Statistics and sampling

| header | what | main calls |
|---|---|---|
| [`mk_stats.h`](include/mk_stats.h) | selection, median, median absolute deviation, type-7 quantiles, Welford; stratified two-sample permutation tests and frozen-residual spread contrasts | mk_select, mk_median, mk_mad, mk_quantile, `mk_welford_*`, mk_perm_test, mk_perm_absdev, mk_perm_mean_diff |
| [`mk_corr.h`](include/mk_corr.h) | covariance, Pearson and Spearman correlation, ranks, least-squares lines and regression with standard errors, Theil-Sen with Sen's interval, and its slope alone on the caller's work in double or float over every pair or a fixed subset, weighted Welford, histograms | mk_cov, mk_pearson, mk_spearman, mk_rank, mk_ols_line, mk_ols, mk_theil_sen, mk_theil_slope, mk_theil_slope_f32, mk_theil_work, `mk_wwelford_*`, mk_hist, mk_hist_edges, mk_hist_bin |
| [`mk_dist.h`](include/mk_dist.h) | log Gamma; the regularized incomplete gamma; normal, chi-square and Student's t distributions and their quantiles | mk_lgamma, mk_gamma_p, mk_gamma_q, `mk_gamma_*_inv`, mk_norm_cdf, mk_norm_quantile, `mk_chi2_*`, mk_t_cdf, mk_t_quantile |
| [`mk_rng.h`](include/mk_rng.h) | `xoshiro256**` streams, splitmix64, Neumaier sum | mk_rng_seed, mk_rng_seed2, mk_rng_u01, mk_rng_gauss, mk_sum_add |
| [`mk_rvar.h`](include/mk_rvar.h) | random variates on `mk_rng` streams: exponential, gamma, beta, Dirichlet, Poisson, binomial | mk_rvar_exp, mk_rvar_gamma, mk_rvar_gamma_log, mk_rvar_beta, mk_rvar_dirichlet, mk_rvar_poisson, mk_rvar_binomial |
| [`mk_sobol.h`](include/mk_sobol.h) | quasi-random points: Sobol's sequence in up to 1111 dimensions (Joe and Kuo's direction numbers; more from a caller's rows of their file), stepped in Gray-code order or taken by index, the same bits on every machine; a random linear scramble with a digital shift; Halton's radical inverse | mk_sobol_init, mk_sobol_scramble, mk_sobol_next, mk_sobol_seek, mk_sobol_point, mk_sobol_free, mk_radinv, MK_SOBOL_DIMS |

[Known limits for statistics and sampling](#limits-for-statistics-and-sampling)

<details>
<summary>What the tests check</summary>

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
- t_sobol: Joe and Kuo's published first 10 points in 3 dimensions, exactly; the table's 15,443 numbers in 1110 rows
  and their hash, against the same hash of their file's rows 2 to 1111; every point by index, in all 1111 dimensions at
  300 indices up to 2^64 - 2, bit for bit against an independent form (the recurrence on the m_k, the points by their
  Gray codes); steps against points by index, from 0 for 4096 points and after seeks near 2^40, 2^53, 2^63 and 2^64;
  the last index; each coordinate of all 1111 one point in each of the 4096 intervals of the first 2^12 points, every
  value k 2^-12; the first two dimensions a (0, 12, 2)-net; Joe and Kuo's published table of the dimension at which
  each t-value of a two-dimensional projection first occurs, at m 10 and 12 over all 1111 dimensions and at m 14, 16
  and 18 over the first 100; property A for every dimension count to 64; a caller's table (the file's rows to 1120: the
  first 1111 the table's bits, the rest one point an interval); the scramble the same bits for a seed and for fewer
  dimensions, the intervals, t-values and (0, 10, 2)-net kept, seek and point agreeing, unbiased over 64 scrambles and
  under plain Monte Carlo's error; Genz's six families at d 4 against plain Monte Carlo; `mk_radinv` the 32-bit reversal
  in base 2, small exact values in base 3, correctly rounded in 11 bases to 1048573 (128-bit integers), past 2^53, and
  at b^k - 1, b^k and b^k + 1 to 2^64 for 8 bases to 2^32 - 5 (correctly rounded at the 440 within the limit, within
  (b + 1/2) 2^-53 at the 112 past it, `mk_radinv(2^53, 2)` 0); a second scrambled replicate in 1111 dimensions by free,
  init and scramble the same bits as a fresh generator's, and init on a live one making new arrays and leaving the old;
  every refusal (degree 0 and 32, an a too large for its degree, an even m_k, an m_k too large, a short table, too many
  dimensions, a second scramble, no generator).
  Also scrambled next and point the same at 65 dimensions.
- t_dist: each family against references computed apart in MPFR (test/data/dist_ref.txt, 1,821 points), the largest
  relative error against its bound; closed forms (P(1, x), chi-square with 2 degrees, t with 1 and 2, log n!); P + Q =
  1; symmetries bit for bit; nu INFINITY the normal bit for bit; the ends; every refusal; quantiles that underflow;
  the printed tables' 0.975 and 0.95 points; `signgam` untouched; the three points where fuzzing found the largest
  errors against the stated bounds, each against an MPFR reference.
  Also the chi-square family at k = 2^-1074, its ends, tail and upper quantile.

</details>

<details>
<summary>Sources for these methods</summary>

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
  sequence generator"; Joe and Kuo 2003, "Remark on Algorithm 659"; Joe and Kuo 2008, "Constructing Sobol sequences
  with better two-dimensional projections", SIAM Journal on Scientific Computing 30(5) (the direction numbers,
  new-joe-kuo-6.21201, https://web.maths.unsw.edu.au/~fkuo/sobol/, under the licence reproduced in the header; the
  published points and t-value table the tests compare with). Matousek 1998, "On the L2-discrepancy for anchored
  boxes", Journal of Complexity 14(4) (the random linear scramble). Owen 1995, "Randomly permuted (t, m, s)-nets and
  (t, s)-sequences", and Owen 2003, "Variance with alternative scramblings of digital nets". Halton 1960, "On the
  efficiency of certain quasi-random sequences of points in evaluating multi-dimensional integrals", Numerische
  Mathematik 2. Genz 1984, "Testing multidimensional integration routines" (the test integrands).
- mk_dist.h: Wichura 1988, "Algorithm AS 241: The percentage points of the normal distribution", Applied Statistics 37,
  477-484 (PPND16). DLMF 5.7.3 (the series of log Gamma(1 + z) in zeta(k) - 1), 5.11 (Stirling's series), 8.9.2 (the
  incomplete gamma's continued fraction, here in its even contraction), 8.17.22 (the incomplete beta's continued
  fraction, and 8.17.4 for the switch to I_{1-x}(b, a)). Lentz 1976, "Generating Bessel functions in Mie scattering
  calculations using continued fractions"; Thompson and Barnett 1986, "Coulomb and Bessel functions of complex arguments
  and order" (the modified Lentz algorithm). Wilson and Hilferty 1931, "The distribution of chi-square" (the quantiles'
  start). Abramowitz and Stegun 1964, 26.7.5 (Cornish-Fisher for t, the start) and 26.7.3-4 (the closed forms the
  tests' references use).

</details>

#### Absolute deviations and permutation tests

<details>
<summary>Measure spread and compare two labeled groups</summary>

`mk_mad(x, n, work)` returns the unscaled median of `abs(x[i] - median(x))`. It leaves `x` unchanged and
uses the caller's separate `work[n]` array. The caller can multiply by 1.4826 for the usual normal-distribution
scale estimate. Empty arrays, NULL pointers, `x == work`, or non-finite input return NaN; a deviation beyond
the range of a double can make the result infinite. The two arrays must not overlap.

`mk_perm_test(x, group, stratum, n, statistic, ctx, B, seed, &out)` tests two groups labeled 0 and 1, with
arbitrary signed `int` stratum labels. Each stratum must contain both groups. The callback has signature
`double statistic(const double *x, const int *group, const int *stratum, long n, void *ctx)` and sees the
original observation order. It runs once on the observed labels and once per shuffle. Values and strata
stay fixed; each shuffle resets the labels and applies Fisher-Yates within each stratum, keeping its group
counts. The call is serial and uses `mk_rng` with the given seed and stream 0. For a deterministic callback
and the same initial context, inputs, host and binary, the result is bit-identical at any OpenMP thread count.

On success, `out.statistic` is the observed statistic, `out.extreme` counts shuffles with
`abs(T_shuffled) >= abs(T_observed)`, and `out.p = (1 + extreme) / (1 + B)`. Counting ties and adding one
keeps a finite simulation from reporting zero probability. A result with no exceedances at 10,000 shuffles
therefore has `p = 1/10001`; `extreme/B` gives the uncorrected estimate when needed. Shuffles are sampled
with replacement; this is a Monte Carlo estimate, not exhaustive enumeration.

The call allocates `n` index/stratum slots and `n` integer labels internally and frees them on every return.
It returns 0 on success and -1 for invalid pointers, `n < 2`, `B < 1`, size/allocation failure, non-finite
values, bad group labels, a missing group in a stratum, or a non-finite callback result. Failure leaves
`out` unchanged; callbacks may already have changed their own context. Inputs must stay unchanged during
the call, including inside the callback. Setup costs O(n log n); each shuffle costs O(n) plus the callback.

For a mean-absolute-spread test, first call `mk_perm_absdev(x, group, stratum, n, dev)` to compute absolute
residuals about each original group's own mean in each stratum. Then pass `dev` to `mk_perm_test` with
`mk_perm_mean_diff` as its callback. That callback sums `mean(group 0) - mean(group 1)` over strata.
The residuals are frozen before shuffling. This statistic uses mean absolute deviations, distinct from
`mk_mad`'s median absolute deviation. Both helpers allocate nothing. `dev[n]` must be separate from the
inputs; preparation returns -1 on bad inputs, missing groups or non-finite arithmetic and may partly write
`dev` on failure. The callback returns NaN for the corresponding failures. Their worst-case time is O(n²)
with many distinct or interleaved strata; the permutation caller can supply a faster specialized callback.

</details>

### Geometry and paths

| header | what | main calls |
|---|---|---|
| [`mk_vec.h`](include/mk_vec.h) | 3-vectors, unit quaternions (w, x, y, z), rigid transforms | `mk_v3_*`, `mk_q_*`, `mk_xf_*`, mk_lerp |
| [`mk_geom.h`](include/mk_geom.h) | triangle queries, BVH, winding number | mk_closest_pt_tri, mk_ray_tri, mk_bvh_build, `mk_bvh_*` |
| [`mk_wind.h`](include/mk_wind.h) | the generalized winding number of a triangle mesh through mk_geom's tree: second-order expansions of the nodes far from the point, exact solid angles near it, a bound on the error; an inside test that is the exact sum's decision on open, broken or overlapping meshes; batches; a batch of first hits | mk_wind_build, mk_wind_at, mk_wind_inside, mk_wind_many, mk_wind_inside_many, mk_wind_free, mk_bvh_first_hit_many |
| [`mk_hull2.h`](include/mk_hull2.h) | the convex hull of points in the plane (Andrew's monotone chain on an exact orientation test), its perimeter, a point's signed distance from it | mk_orient2, mk_hull2, mk_hull2_perimeter, mk_hull2_dist |
| [`mk_reg.h`](include/mk_reg.h) | rigid and similarity registration: the best rotation, translation and scale between paired points (Horn's quaternion; Kabsch, Umeyama, weights), and ICP onto a mesh or a point cloud, point to point or point to plane, with trimming | mk_reg_horn, mk_icp, mk_icp_defaults, `mk_sim_*` |
| [`mk_geod.h`](include/mk_geod.h) | shortest paths over a mesh: the edge graph of triangles, tetrahedra or an edge list; Dijkstra from one or several sources, with predecessors, the nearest source and a distance limit, and many limited searches on one workspace, each costing only what it reaches; fast marching's geodesic distance over a triangle surface | mk_edge_graph, mk_dijkstra, mk_dijkstra_near, mk_dijkstra_ws_init, mk_dijkstra_ws_free, mk_fastmarch |
| [`mk_path.h`](include/mk_path.h) | least-cost paths for a walker on a 2-D occupancy grid: 8-connected A* (octile heuristic, exact integer costs, a fixed tie rule), a clearance margin from mk_edt's distance, a soft cost near walls, waypoints by line of sight | mk_path_defaults, mk_path_map_init, mk_path_find, mk_path_clearance, mk_path_free, mk_path_map_free; MK_PATH_NONE, MK_PATH_START, MK_PATH_GOAL |

For a winding-number query, `mk_wind_at` evaluates some or all triangle solid angles directly, depending on `beta`.
When a triangle's displacements from the query point are very small or very large, it scales all three by the
same power of two before evaluating the angle. Both the exact sum and individual leaves use this rule.

[Known limits for geometry and paths](#limits-for-geometry-and-paths)

<details>
<summary>What the tests check</summary>

- t_vec: known turns, composition, matrix round trips, inverse transforms, slerp, constant-rate integration, `mk_lerp`.
  Also lengths of 2^600 and 2^-600; a half turn of a vector of 2^1023.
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

</details>

<details>
<summary>Sources for these methods</summary>

- mk_vec.h: Shepperd 1978, "Quaternion from rotation matrix".
- mk_geom.h: Ericson 2005, "Real-Time Collision Detection", section 5.1.5 (closest point on a triangle). Woop, Benthin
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
- mk_reg.h: Horn 1987, "Closed-form solution of absolute orientation using unit quaternions". Kabsch 1976, "A solution
  for the best rotation to relate two sets of vectors". Umeyama 1991, "Least-squares estimation of transformation
  parameters between two point patterns". Besl and McKay 1992, "A method for registration of 3-D shapes". Chen and
  Medioni 1992, "Object modelling by registration of multiple range images" (point to plane). Chetverikov, Svirko,
  Stepanov and Krsek 2002, "The trimmed iterative closest point algorithm".
- mk_hull2.h: Andrew 1979, "Another efficient algorithm for convex hulls in two dimensions". Shewchuk 1997,
  "Adaptive precision floating-point arithmetic and fast robust geometric predicates" (the filter's error bound,
  Grow-Expansion). Kettner, Mehlhorn, Pion, Schirra and Yap 2008, "Classroom examples of robustness problems in
  geometric computations" (the near-degenerate test inputs).
- mk_geod.h: Dijkstra 1959, "A note on two problems in connexion with graphs". Kimmel and Sethian 1998, "Computing
  geodesic paths on manifolds" (fast marching on triangulated surfaces).
- mk_path.h: Hart, Nilsson and Raphael 1968, "A formal basis for the heuristic determination of minimum cost paths"
  (A*). Dijkstra 1959, "A note on two problems in connexion with graphs". Sturtevant 2012, "Benchmarks for grid-based
  pathfinding" (the octile distance). Daniel, Nash, Koenig and Felner 2010, "Theta*: any-angle path planning on grids"
  (A* with post-smoothing). Amanatides and Woo 1987, "A fast voxel traversal algorithm for ray tracing" (the traversal;
  here in integers, corner points exact). Felzenszwalb and Huttenlocher 2012 (the clearance, through mk_edt.h).

</details>

### Surfaces and volumes

| header | what | main calls |
|---|---|---|
| [`mk_sdf.h`](include/mk_sdf.h) | triangle mesh to a signed distance grid, or a box's inside alone | mk_sdf_mesh, mk_sdf_mesh_box, mk_sdf_vox_box, mk_sdf_sample, mk_sdf_free, mk_sdf_vox_free |
| [`mk_snet.h`](include/mk_snet.h) | surface nets on labels or a field | mk_snet_build, mk_snet_build_iso, mk_snet_faces, mk_snet_split |
| [`mk_ovl.h`](include/mk_ovl.h) | shared volume of two closed meshes | mk_overlap_volume, mk_ovl_bvh |
| [`mk_sepvol.h`](include/mk_sepvol.h) | interpenetrating closed meshes moved apart | mk_sepvol, mk_sepvol_multi, mk_sepvol_restore |
| [`mk_dec.h`](include/mk_dec.h) | decimation without folds or crossings | mk_decimate, mk_decimate_map, mk_dec_defaults |
| [`mk_graft.h`](include/mk_graft.h) | marching tetrahedra; a mesh region replaced | mk_mtet, mk_graft_patch, mk_graft_stitch |
| [`mk_refit.h`](include/mk_refit.h) | a part rebuilt closed and clear of the meshes round it, at the part's own edge on request; the contact test between two meshes | mk_refit, mk_refit_check, mk_refit_obj_init, mk_refit_open_edges, mk_refit_defaults |
| [`mk_cut.h`](include/mk_cut.h) | a closed mesh cut along planes into closed pieces that join exactly, each new vertex's source; a plane's loops probed | mk_cut_loops, mk_cut_clip, mk_cut_piece, mk_cut_defaults, `mk_cut_probe_*` |
| [`mk_vcache.h`](include/mk_vcache.h) | a triangle order for the post-transform vertex cache (Forsyth); its cache misses | mk_vcache_order, mk_vcache_acmr |

The signed-distance and inside-only grids count a ray through a common triangle edge using a half-open edge rule.
When the bound on the products used for a projected crossing exceeds the range of a double, the grid constructors
return -1 with empty output.

Pass the label or scalar grid used to build a surface net to its face and split calls. A missing grid returns -1,
including on an empty surface.

`mk_sepvol` skips a near pair of noncrossing faces on the same part when each face lies wholly behind the other's
outward plane. This keeps the two sides of a thin wall from pushing each other. In held mode, a smoothing step
with an unrepresentable inverse variance or squared
search radius returns -1 with the input vertices intact and the report cleared.

[Known limits for surfaces and volumes](#limits-for-surfaces-and-volumes)

<details>
<summary>What the tests check</summary>

- t_vcache: the scores against their formulas; a shuffled grid and a shuffled sphere reordered (ACMR at caches 16, 32
  and 64 under the bounds in Stability and below the input's, a permutation with each triangle's indices in order, the
  same bytes from two runs and the bytes recorded for this version); equal scores to the lowest index; triangles listed
  three times and triangles that repeat a vertex; refusals with the list untouched; `mk_vcache_acmr` on orders counted
  by hand (a FIFO of exactly k, not an LRU).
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
  Also mk_mtet refusing a lattice whose fractions of h a coordinate cannot hold.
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
- t_cut: a U tube cut three times, only each plane's loop round its point (the left leg's plane crosses the right leg
  too), the pieces closed, wound one way and outward, the volumes summing to the whole, each cap in its two pieces wound
  opposite, each cap vertex on its plane, every new vertex from its source edge bit for bit, the caps' worst triangle; a
  cut 2 um off a ring of vertices, which snaps onto it; a cone whose plane moves one step to pass rmax; a ball clipped
  by one plane and by three in one call, and wound inward (the pieces wound so too); a torus clipped through its axis
  (two loops, two halves) and through its equator (nested, refused); a plane beside a saddle vertex, which keeps its
  place, and one a dimple short of a vertex, not cut; the probe on a tube inside a tube; each refusal; writes OBJ for
  meshcheck.
  Also the probe's refusal of a corner index out of range and of a NaN coordinate.

</details>

<details>
<summary>Sources for these methods</summary>

- mk_sdf.h: Batty 2007, SDFGen (exact distances in a band, then sweeps; sign by ray parity). The winding number is
  mk_geom.h's.
- mk_snet.h: Gibson 1998, "Constrained elastic surface nets: generating smooth surfaces from binary segmented data".
  Taubin 1995, "A signal processing approach to fair surface design".
- mk_dec.h: Garland and Heckbert 1997, "Surface simplification using quadric error metrics". Dey, Edelsbrunner, Guha
  and Nekhayev 1999, "Topology preserving edge contraction" (the link condition).
- mk_graft.h: Freudenthal 1942, "Simplizialzerlegungen von beschränkter Flachheit" (six tetrahedra a cube).
- mk_vcache.h: Forsyth 2006, "Linear-speed vertex cache optimisation" (the scores and their constants). Hoppe 1999,
  "Optimization of mesh locality for transparent vertex caching" (ACMR under a FIFO cache).

</details>

### Fields on grids

| header | what | main calls |
|---|---|---|
| [`mk_edt.h`](include/mk_edt.h) | squared Euclidean distance transform of a float grid; labels of the nearest source; signed distance of a mask | mk_edt1_f32, mk_edt3_f32, mk_edt3_label_f32, mk_edt3_signed_f32, MK_EDT_FAR |
| [`mk_poisson.h`](include/mk_poisson.h) | Poisson's equation on a periodic or a zero-boundary box in 1 to 3 dimensions, by transforms | mk_poisson_periodic, mk_poisson_dirichlet |
| [`mk_hhd.h`](include/mk_hhd.h) | Helmholtz-Hodge split of 2-D motion | mk_hhd_init, mk_hhd_split, mk_hhd_readout |
| [`mk_vpflow.h`](include/mk_vpflow.h) | volume-preserving flow of a vector potential | mk_vp_ok, mk_vp_vel, mk_vp_advect, mk_vp_jacdet |

[Known limits for fields on grids](#limits-for-fields-on-grids)

<details>
<summary>What the tests check</summary>

- t_vpflow: div u, a ball's volume carried through the flow, the map's Jacobian, a rigid rotation against its exact
  answer (order 4), a periodic axis, refusals.
  Also a velocity at x 1e308, zero off the grid.
- t_hhd: a pinhole camera's flow (Longuet-Higgins and Prazdny 1980) over a wall, a tilted plane and a room against the
  formulas for focus, expansion and roll, and the focus fit's residual; the parts' orthogonality, divergence and curl;
  known potentials split back along either axis and through Bluestein's transform; the sum within 4 ulps and |cos|
  within 1e-10 at sizes from 2 x 2 to 3840 x 2160.
  Also a uniform field of 2^1023's translation.
- t_poisson: periodic and Dirichlet in 1-D to 3-D, prime sizes among them: modes inside the band (a Nyquist cosine
  among them) solved within the problem's own amplification of rounding, the stencil giving rho back, phi of mean 0, in
  place the same bytes, 2-D the same bytes as one plane of 3-D, a Gaussian charge with its images against its series in
  long double, the stencil's h^2 convergence on it and on a quartic, exact on a product of quadratics, refusals (a point
  count past 2^40 whose product would wrap among them); with `-fopenmp`, the bytes the same at 1, 2 and 12 threads and
  as without OpenMP.
  Box lengths of 1e155, 1e160, 1e-155 and 1e-160 against -rho / lam.
  Also lengths too far apart refused; lengths 2^520 and 2^100; a source of 2^-1074 on a length of 2^500.
- t_edt: every point against brute force on grids of one, two and three dimensions, from no source to all sources, at
  sides of 4096 and past them (4500 x 30, a line of 10000), walls of 1 x 4096 x 300 and x 600 and two sources in 1 x
  4096 x 130 (sides under 4096, diagonal past it), a line of 5000 whose results pass 2^24; a sourceless grid keeping
  `MK_EDT_FAR`; the bytes against the method written out in the test, on real-valued sources, a real field and values to
  3e37; one line in place; the labels (each one a nearest source's, the unique nearest where there is one, the same
  choices at 1, 2, 4 and 8 bytes); the signed distance of a ball against |x - c| - R (sign, bound, mean error each
  side), twice the step, a mask all inside and all outside; refusals. Also a line 8000 long with exact distances and
  nearest labels; the float scratch not deciding; two sources past 2^24 on a line.

</details>

<details>
<summary>Sources for these methods</summary>

- mk_hhd.h: Bhatia, Norgard, Pascucci and Bremer 2013, "The Helmholtz-Hodge decomposition: a survey".
  Longuet-Higgins and Prazdny 1980, "The interpretation of a moving retinal image" (the tests' camera flow).
- mk_poisson.h: Hockney 1965, "A fast direct solution of Poisson's equation using Fourier analysis".
- mk_edt.h: Felzenszwalb and Huttenlocher 2012, "Distance transforms of sampled functions" (Theory of Computing 8,
  the lower envelope of parabolas).

</details>

### Arithmetic and reproducibility

| header | what | main calls |
|---|---|---|
| [`mk_version.h`](include/mk_version.h) | the version | MK_VERSION, MK_VERSION_MAJOR, MK_VERSION_MINOR, MK_VERSION_PATCH |
| [`mk_par.h`](include/mk_par.h) | the block scheme behind the threads | mk_par_blk, mk_par_nblk, mk_par_range |
| [`mk_minmax.h`](include/mk_minmax.h) | fmax, fmin, fmaxf and fminf inline, the results of glibc 2.44 bit for bit, -0 below +0 | mk_fmax, mk_fmin, mk_fmaxf, mk_fminf; MK_MINMAX_LIBM |
| [`mk_dd.h`](include/mk_dd.h) | double-double arithmetic: error-free sums and products, add, subtract, multiply, divide and square root with proved bounds, sums and dot products to about 106 bits | mk_two_sum, mk_fast_two_sum, mk_two_prod, mk_dd_add, mk_dd_sub, mk_dd_mul, mk_dd_div, mk_dd_sqrt, `mk_dd_*_d`, mk_dd_sum, mk_dd_dot |
| [`mk_red.h`](include/mk_red.h) | the fixed reduction tree of GPU kits, on the CPU: sums, dot products, extrema, mean and variance | mk_red_sum, mk_red_dot, mk_red_max, mk_red_welford, mk_red_blocks |
| [`mk_f32.h`](include/mk_f32.h) | single-precision rules for checking GPU forms: flush-to-zero around a pass, reciprocals made in double | mk_ftz_begin, mk_ftz_end, mk_recip_f32, MK_FTZ_HAVE |

[Known limits for arithmetic and reproducibility](#limits-for-arithmetic-and-reproducibility)

<details>
<summary>What the tests check</summary>

- t_minmax: `mk_fmax`, `mk_fmin`, `mk_fmaxf` and `mk_fminf` bit for bit against the C library on every pair of special
  values and 4 million random pairs, the mixed zeros apart; -0 below +0 both ways round, in double and float, on its own;
  a NaN; whether the C library orders zeros the same; and `MK_MINMAX_LIBM` with `<math.h>` included after the header.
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

</details>

<details>
<summary>Sources for these methods</summary>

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

</details>

## Known limits

The limits below describe inputs a method accepts, features it can resolve, and the cost of reaching its stated accuracy.

<details>
<summary>Rounding range and thread behavior shared across families</summary>

- Ranges handled by a second, scaled or wider pass, taken only when the plain sums leave the range (ordinary inputs keep
  their bits): `mk_fftm_c` and `mk_fftv_c` inputs past 2^900, `mk_dct`'s lines past 2^900 (and a pair of lines with one
  past it transformed apart), `mk_lstsq`'s b past 2^500 or under 2^-500, Poisson's rho past 2^500 or under 2^-500,
  `mk_gk15`'s sums, `mk_rk4_step`'s weighted sum, the Welford means of two values whose difference passes the range,
  `mk_q_rotate` past 2^1019, the geometry kernels' coordinates past 2^200 or 2^300 or under their inverses.
  `mk_poisson_*` refuses lengths too far apart for one power of 2 to bring them all into range, and an answer past it.
- Neither `mk_smooth.h` nor `mk_dd.h` threads; a caller's parallel loop over a grid's lines gives the same bytes at any
  thread count.

</details>

### Limits for linear systems and matrix products

<details>
<summary>Pivots, convergence, size and truncation</summary>

- `mk_ozaki_dgemm` truncates each row/column to 53 bits below its largest entry. A row containing 1 and 2^-60
  loses the latter: multiplying `[1, 2^-60]` by `[0, 2^60]^T` returns 0, although the original dot product is 1.
  This loss is separate from final rounding; exact integer CRT does not restore discarded operand bits. Before
  final rounding, absolute error is bounded by K*(max|A_i|*2^e_b + max|B_j|*2^e_a). Cancellation precludes a
  general relative bound. The optional wider-operand exact mode is not implemented.
- Ozaki requires IEEE binary64 and exact-width integer types. Fast-math and denormal flushing are unsupported.
  The INT32 reference callback relies on its documented accumulation bound; arbitrary external planes need their
  own bound. Callback correctness and cross-device parity must be established for each new backend. There is no
  hidden allocation or GPU implementation.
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
- `mk_lu` refuses a pivot at or below 1e-13 of the matrix's largest entry in magnitude, which turns away
  `mk_ode23s` steps past about 1e10 on Robertson's problem. `mk_solve3` accepts a tiny nonzero pivot, so a matrix
  singular to rounding can return 0 and a huge x. A zero or NaN pivot or a non-finite answer returns -1.
- `mk_tridiag` and `mk_tridiag_lu` refuse a pivot that is NaN or at most 2^-52 of its row's absolute sum in magnitude.
  Larger pivots can still give inaccurate answers. Use `mk_lu` for systems that need pivoting.
  There is no periodic (cyclic) tridiagonal form, and the tridiagonal calls are serial.
- `mk_cg` and `mk_bicgstab` return 1 when a restart does not lower the true residual, so a tol at the attainable
  accuracy can end with 1. On -1, `relres` is the iteration's last. They work in units of b's largest entry, or of the
  first residual's when that is over 2^256 times b's (a first x far from the answer); with b = 0 the units stay 1, so
  a first x whose residual's square passes the range there is not rescaled. With MK_PC_MEANFREE, relres is the true
  residual's, mean included: a b with a mean (no solution) ends with 1, not 0.
- `mk_sym_eig` and `mk_svd` are normwise backward stable: small eigenvalues and singular values are accurate to a small
  multiple of n eps max|a| (max(m, n) for `mk_svd`), not relatively. Both are serial, take at most 46340 a side, and
  return -1 for a value not settled (30 QL steps a value, 30 k QR steps in all).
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

</details>

[Back to linear systems and matrix products](#linear-systems-and-matrix-products)

### Limits for roots and optimization

<details>
<summary>Bracketing, derivatives and constrained searches</summary>

- `mk_root_scan` detects sampled sign changes, not every root. Two crossings between samples can cancel, and
  a tangency need not change sign. A non-finite sample breaks adjacency: the scan never bridges it, and an
  exact sampled zero with no finite neighbor is missed. Finite opposite signs do not prove continuity;
  a discontinuity or non-finite value inside the selected bracket can still defeat root refinement.
- `mk_lbfgs`'s line search takes the best sufficient decrease it found where no step meets the curvature condition (a
  minimum narrower than the doubles resolve), as before; the internal search reports that case apart.
- `mk_jac_fwd` and `mk_jac_cen` call f once (twice) per column: no grouping of columns for sparse Jacobians. The default
  step assumes x's components are of about typ and f's curvature and noise scale with its values. A central column
  whose two sides cannot both be taken (x_j within a step of overflow, or a step so small that a side rounds onto x_j)
  is NaN, with -1; a difference of f or a divisor past DBL_MAX is taken in halves; forward differences step back
  there instead. `mk_ode23s`, `mk_bdf_step` and `mk_lm` keep their own forward differences (they divide by the step
  asked for and step up whatever x's sign; floors 1e-5 and 1), so their results are not those of `mk_jac_fwd`.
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
  A multiple root is slow: (x - 1)^3 took 156 calls to 4 eps (64 with xtol 1e-6). The default `maxit` (200) was chosen without measurement.
- `mk_min_brent` finds a low place, not the lowest; where f is flat to rounding (f = 1 + (x - 0.3)^2 near 0.3) x is
  known only to about sqrt(eps) relative, which is the default `rtol`. With `xtol` 0 a minimum at 0 is approached only
  through ever smaller steps: give `xtol`.

</details>

[Back to roots and optimization](#roots-and-optimization)

### Limits for interpolation and integration

<details>
<summary>Sampling rules and distorted cells</summary>

- `mk_gauss_legendre` is O(n^2): n 65536 takes about 23 s.
- `mk_tri_rule` past degree 5 and `mk_tet_rule` past degree 3 return 0 points.
- `mk_hexq` has rules to degree 21; past that a product of `mk_gauss_legendre`'s points serves. A symmetric rule of
  degree p is exact for total degree p, a product of n points a direction for degree 2n - 1 in each variable: for
  integrands that are products of one-variable factors, as the shape functions of a hexahedral element are, the
  products need fewer points (a mass entry N_0 N_6 det J on a trilinear hexahedron: exact with 3^3 = 27 points, with
  the symmetric rules from degree 9, 58 points; on a parallelepiped 2^3 against degree 7's 34). For smooth functions of
  x, y and z on hexahedra near parallelepipeds the symmetric rules reached the products' error with 25 to 35 % fewer
  points (exp(x + y/2 - 0.7 z) cos z: degree 13's 148 points 9.2e-15, the 6^3 product's 216 1.1e-14); with the corners
  moved by up to 30 % of an edge the products did as well or better per point on two of three integrands, and the
  symmetric rules stayed 4 to 6 times better on 1 / (1 + |x|^2) at about equal counts. Errors fall with degree but not
  at every step on one element (degree 13 above 11 on one). Every rule but the centre integrates a trilinear
  hexahedron's volume exactly.
- `mk_hex_map` takes trilinear (8-node) hexahedra only and gives places and weights, not the Jacobian's inverse for
  gradients. `mk_hex_rule` rebuilds a rule from its orbits at each call (about 60,000 comparisons for 495 points): call
  it once and keep the points.
- `mk_hex_map` checks det J at the points it is given, not over the whole cell. A trilinear map's det J is a polynomial
  of degree 2 in each variable, so a cell can fold between a rule's points: x = r, y = s, z = t (1 - (257/1024)(1 + r)
  (1 + s)) has det J = 1 - (257/1024)(1 + r)(1 + s), -1/256 at its corners r = s = 1, and all 11 rules return 0 on it
  (their least det J 0.0013); its corners given as points return -1. No simple exact whole-cell test exists: det J's 27
  Bernstein coefficients on the cube prove a cell valid when all are positive, and a corner's (det J there) proves it
  invalid when not positive, but between those only subdivision decides. To check the whole cell, map the 8 corners too
  (a sure inversion there returns -1) or test det J's Bernstein coefficients.

</details>

[Back to interpolation and integration](#interpolation-and-integration)

### Limits for time evolution and temperature

<details>
<summary>Time steps, error control and temperature ranges</summary>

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
- The iteration matrix M is factored in error-weighted variables, D^-1 M D with D_i = atol_i + rtol |y_i|. If `mk_lu`
  refuses a pivot under 1e-13 of that matrix's largest entry, BDF retries with rows and columns scaled by powers of two;
  if that also fails, the step falls by 0.3 and the run goes on. (Factored
  as it stands, M at Van der Pol's mu 1e6 had pivots 3e-19 of its largest entry with a determinant near 1, and the run
  stopped at rtol 1e-4 and 1e-7.)
- At a tolerance near the rounding of f (eps |J| |y| per unit time, against rtol |y|), the error estimate stands on
  that rounding and the steps shrink: of 300 random symmetric stiff linear systems (eigenvalues -1e6 to -1e-2, n 2
  to 12) at rtol 1e-10, three took 2,700 to 5,300 steps against a few hundred, ending 0.02 to 0.3 rtol off. None
  failed; at rtol 1e-4 to 1e-10 their end errors were at most 0.8, 1.6, 2.7 and 7.4 rtol.
- The default tolerances were chosen without measurement; atol is in y's units and belongs to the problem (`atolv` for components of
  different sizes).
- atol_i 0 is relative error alone: a component at 0 that f moves at the start gives the first step no scale (-1 before
  it), and near 0 the steps shrink with |y_i|; give such a component a positive atol_i.
- `mk_dopri` and `mk_ode23s` stop with -1 when the step falls below 1e-14 of the span, so a fast start on a long span
  needs a call of its own. `hmax` is met to within half an ulp of t.
- `mk_rate_wlf_log10` describes a polymer from its glass temperature to about 100 K above it; under Tref - 0.99 C2 it is
  held, not a glass law. `mk_rate_walther` is for 2 mm^2/s and more, and knows nothing of the wax or polymer that thickens
  a cold oil. Subtracting 1/T and 1/Tref costs `mk_rate_arrhenius` up to theta (1/T + 1/Tref) times 2^-53 of its result.
  `mk_rate_q` and `mk_rate_wlf_log10` form T - Tref in double, and the WLF law C1 (T - Tref) and C2 + T - Tref: where
  one passes the largest double (T - Tref past 1e307 for C1 17.44) they give 0, inf or NaN, not the law's value.
  `mk_rate_walther_fit` also refuses nu up to 0.3 + 2e-16 (nu + 0.7 rounds to 1), an infinite nu, and temperatures so
  near that their log10 are equal.

</details>

[Back to time evolution and temperature](#time-evolution-and-temperature)

### Limits for signals and spectra

<details>
<summary>Transform sizes, filter accuracy and smoothing windows</summary>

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
- `mk_dct`: each type runs at the speed of `mk_fftm` at its own length: n for types II and III, n / 2 for IV (2 n for odd
  n), but 2 (n - 1) for DCT-I and 2 (n + 1) for DST-I, so those two are fast where n - 1 or n + 1 has small factors
  (DST-I at n = 2^k - 1, DCT-I at 2^k + 1). On one thread of an x86-64 desktop a pair of lines of n 1024 takes 4.1 us as
  DCT-II, 3.6 as DCT-III or DCT-IV, 18 as DCT-I or DST-I, against 2.5 us for one complex transform of 1024; DST-I of
  4096 (2 x 4097 has the prime 241) 158 us. A Bluestein length allocates on every line (`mk_fftm_c`); types IV take one
  line per transform.
- `mk_dsp.h`'s lowpass forms 1 - cos w0, which costs it about 2 eps / w0^2 of its gain: 2.5e4 eps (5.6e-12) at
  f = fs / 1000. Past 0.45 fs the highpass forms 1 + cos w0 likewise (about 2 eps / (pi - w0)^2), and w0's own rounding
  moves every design's sin w0 and tan(w0 / 2) by about eps / (pi - w0) relative: 335 times the stated bound for the
  highpass at 0.4995 fs, 474 times for the bandpass at 0.499995 fs. For 0.45 fs < f < 0.4995 fs the near-Nyquist
  test uses the larger of 1e-11 relative and the condition-scaled bound. A low shelf that cuts deeply loses more
  (its terms cancel to about 2A): within the bound to a cut of 60 dB,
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

</details>

[Back to signals and spectra](#signals-and-spectra)

### Limits for statistics and sampling

<details>
<summary>Exchangeability, sample size, tails and sequence dimensions</summary>

- `mk_perm_test` assumes labels are exchangeable within each stratum under the chosen null hypothesis.
  The caller chooses a statistic whose absolute value has the intended two-sided interpretation. Centering
  and taking absolute residuals before shuffling defines a different test from recomputing centers on each
  shuffle. The provided spread helpers use ordinary ordered sums and refuse sum overflow even when a scaled
  mean could be represented. They are not a general variance test or a normality correction.
- `mk_mad` requires finite observations and separate scratch storage; it supplies no automatic consistency
  scaling or missing-value handling. The permutation estimate has finite Monte Carlo uncertainty, and the
  +1 correction changes previously reported zero estimates to a positive value.
- An infinite value makes `mk_welford`'s mean NaN from the next value on.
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
- The rejection tests of `mk_rvar_poisson` (mean 10 and up) and `mk_rvar_binomial` evaluate the log density to about
  1e-15, not exactly, so the draws are exact to that; the inversions stop where the cumulative sum stops growing (a
  uniform past it, probability under 1e-15, takes that count).
- `mk_rvar_gamma` with a shape under 1 underflows to 0 where the draw is under the smallest double (shape 0.001: about
  half the draws); `mk_rvar_gamma_log` gives their logs.
- `mk_sobol`'s table stops at 1111 dimensions (every primitive polynomial to degree 13); more come from Joe and Kuo's
  file as a caller's table, rows from dimension 2 on, checked for their bounds but not for primitivity. Their direction
  numbers treat earlier dimensions as more important: put the variables that matter most first. Indices run below
  2^64 - 1; a double keeps 53 bits, so past index 2^53 the unscrambled points are rounded down to a multiple of 2^-53.
  The balance properties hold for the first 2^m points counted from point 0 (the origin): a count that is not a power
  of 2, or a start past 0, keeps only the low discrepancy of the sequence. The scramble is Matousek's linear one with a
  digital shift, not Owen's nested uniform scramble; their spread measured the same (one integrand, 2000 scrambles
  each: 0.968 the ratio of their RMS errors), at no cost a point. A scrambled generator cannot be scrambled again: for
  another replicate, `mk_sobol_free`, `mk_sobol_init`, then `mk_sobol_scramble` with the new seed. `mk_sobol_init`
  writes the generator whole and never reads it (it may be uninitialized), so on a live generator it loses the old
  arrays, 66 words a dimension (586,608 bytes at 1111). Nothing runs on threads; `mk_sobol_point` only reads the
  generator, so threads can share one.
- On Genz's six families (random parameters, 8 instances and 8 seeds, 2^16 points), unscrambled Sobol was 10 to 700
  times more accurate than plain Monte Carlo on the five continuous families at every dimension from 2 to 32 (10 times
  on the oscillatory at 32), and the scramble 2.5 to 700 times more again; on the discontinuous family both 30 to 80
  times. Unscrambled, the corner peak's error stayed near 5.5e-6 at every dimension: point 0 sits on the peak. Halton's
  points were 2 to 17 times less accurate than Sobol's from 2 to 8 dimensions and 3 to 36 times from 16 to 32. Points
  folded into a triangle (s + t > 1 reflected) integrate better unscrambled: the fold's crease cost the scramble 5 to
  25 times there.
- `mk_radinv` is correctly rounded while b^k, b the base and k the index's digit count, stays at or below 2^53 (every
  index below 2^32 for every base below 2^21); past that the index's leading digits that do not fit, together worth
  under b 2^-53, are left off before the rounding, so the result is within (b + 1/2) 2^-53 of the exact value but not
  always its rounding: `mk_radinv(2^53, 2)` is 0, not 2^-54. At b^k - 1, b^k and b^k + 1 for eight bases from 2 to
  2^32 - 5, all 440 within the limit were the correctly rounded value and 81 of the 112 past it were not (against MPFR).
- `mk_dist`'s accuracy, measured against MPFR references at 1,821 points (test/data/dist_ref.txt) and by fuzzing:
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

</details>

[Back to statistics and sampling](#statistics-and-sampling)

### Limits for geometry and paths

<details>
<summary>Inside tests, registration, routes and clearance</summary>

- `mk_winding_number` costs O(triangles) per point, and so does each node of an odd row in `mk_sdf_mesh`. A triangle of
  zero area adds 0 (outside the range where every coordinate is 0 or of magnitude 2^-480 to 2^500, a triangle whose
  products of coordinates underflow may be taken as flat). For each triangle it scales its vertex-to-point vectors by a power of two
  before forming the solid-angle products when their largest component magnitude is above 2^300 or below 2^-300.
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
  exact terms rescale their three displacement vectors together before taking their solid angle, as in `mk_winding_number`.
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

</details>

[Back to geometry and paths](#geometry-and-paths)

### Limits for surfaces and volumes

<details>
<summary>Grid resolution, contact, decimation and plane cuts</summary>

- In mk_sdf.h a box one node thick gets no sweeps (its far nodes keep an upper bound).
  A crossing on a shared face diagonal counts once even when the row offset rounds onto the edge. On a cube
  of half-width 2^40 h, all 125 interior nodes of a five-by-five-by-five test box have the inside sign.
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
- `mk_refit` keeps a part thinner than 2 h only through its shells: a closed piece thinner than `thin` comes back
  thickened by about h on every side, and an open one as a slab max(shell, shell_h h) thick on each side, so a thin
  part can end with more volume than its source.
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
- `mk_vcache_order` rescores a vertex's remaining triangles on every step it stays in the cache, so a vertex used by
  n triangles costs O(n^2) in all: a fan of 80,000 triangles round one vertex took 3.6 s, and 1.77 M triangles of a body
  mesh 0.55 s. It counts a vertex with over 32 corners to come as having 32, and takes at most `MK_VCACHE_MAXT`
  (1,431,655,765) triangles. At a dead end it takes the lowest-numbered triangle left, not the best-scoring one.
- ACMR under a FIFO is a model: GPUs reuse vertex shader results in their own ways, and a GPU can run the shader well
  over once per ACMR miss, so the speedup an order brings is measured on the GPU.
- `mk_cut`: a loop with another loop of its plane inside it (a pocket, a hole) is refused, `MK_CUT_NESTED`: there is no
  cap with holes. Planes whose loops cross one triangle are refused, `MK_CUT_CROSS`: cut them one after another, each on
  the last result. A vertex within `snap` where the plane passes beside it twice (a saddle) is left in place, and a new
  vertex held at 0.001 of its edge lies off the plane by up to 0.001 of the edge's height across it.
- `mk_cut`'s caps are ear clipped, the best-shaped ear first, with no Delaunay pass: a tube's 96-point loop gives a worst
  cap triangle of 0.0032 (twice its area over its squared edges; 0.29 for an equilateral), the first valid ear each time
  0.0006; on a flat 8:1 ellipse of 128 points the first valid ear does better, 0.0006 against 0.0002. Ear clipping costs
  up to O(n^3) in a loop's n vertices, and each plane (each step of a moved plane) is traced over every triangle.
- `mk_cut` refuses rather than returns these, and moves no plane for them: a plane lying on a flat face with its normal
  into the solid (`MK_CUT_NOLOOP`), a loop through one vertex twice (`MK_CUT_CAP`; a saddle near a plane is the usual
  cause), two loops meeting at a snapped vertex (`MK_CUT_CROSS`), a loop's side holding two regions, a snap large against
  the edges near a cut, which can leave a piece open, and a cut's point within `shift` of the surface, which can leave
  a piece inside out (each `MK_CUT_SPLIT`). Every piece is checked closed and wound as the input before 0 is returned.

</details>

[Back to surfaces and volumes](#surfaces-and-volumes)

### Limits for fields on grids

<details>
<summary>Boundaries, memory and distance precision</summary>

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
- `mk_edt` forms its breakpoint decisions in double without subtracting rounded squares of large indices; its public
  scratch array remains float. A bitwise match to a GPU implementation after this correction has not been verified. A line longer than 4096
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

</details>

[Back to fields on grids](#fields-on-grids)

### Limits for arithmetic and reproducibility

<details>
<summary>Rounding, underflow and arithmetic cost</summary>

- `mk_minmax.h` orders -0 below +0 on every machine. A NaN goes to the linked C library's function. glibc 2.44 orders zeros the
  same way; an older glibc or another C library may not, so only a zero's sign can differ from its own `fmax` and `fmin`.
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

</details>

[Back to arithmetic and reproducibility](#arithmetic-and-reproducibility)

## Changes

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

<details>
<summary>1.21.0 to 1.21.1</summary>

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

</details>

<details>
<summary>1.20.0 to 1.20.9</summary>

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
  `edge_hi`] (0.2 and 2 mm by default, chosen without measurement). A clear build is then decimated on toward it (to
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

</details>

<details>
<summary>1.19.0</summary>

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

</details>

<details>
<summary>1.18.0</summary>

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

</details>

<details>
<summary>1.17.0</summary>

1.17.0:

- `mk_path.h`: least-cost paths for a walker on a 2-D occupancy grid. 8-connected A* with the octile heuristic
  (admissible and consistent for cost factors of at least 1), no corner cutting (or past one wall with `cut_corners`),
  step costs as integers of 2^-24 so equal paths tie exactly, and a fixed tie rule (least f, then greatest g, then the
  lowest index): the same path whatever the heap or the order of the neighbours. A walker's radius blocks the cells
  nearer a wall than it (clearance from `mk_edt3_f32`), a soft cost near walls keeps paths to the middle of a corridor,
  a start or goal inside the margin backs out by steepest ascent, and the path is pulled by line of sight (an exact
  integer supercover, a shortcut taken only when it is no dearer) into waypoints never longer than it.

</details>

<details>
<summary>1.16.0 to 1.16.3</summary>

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
- Test comments and row names omit internal identifiers used during development.

1.16.0:

- `mk_fftv.h`: `mk_fftv_c`, the transform of `mk_fftm_c` (any length, forward e^{-i}, unnormalized, within the same
  error bound, the same call and work) written for vector registers: radix-8 and radix-4 passes for 2^a, radices 3, 5
  and 7 written out, other primes to 61 by their pairs, Bluestein's chirp z with 4 | M above; each pass works on 1, 2
  or 4 values a vector (SSE2, AVX, AVX-512F) or as plain C, with the same bits in every form. One thread,
  `-O2 -march=native`, against FFTW 3.3.11's MEASURE plans at 28 lengths from 143 to 2^20: 0.42 to 0.97 times FFTW's
  time on a Zen 5 desktop with AVX-512 and 0.79 to 1.45 on an AVX2 desktop, and at FFTW's own width (two values a
  vector) on the Zen 5, 0.41 to 1.32; 143 = 11 x 13 is the exception, 1.8 to 2.0 (`mk_fftm_c`: 1.9 to 2.5 times FFTW's
  time at 256 to 4096). `mk_fftm_c` and its bits are unchanged.

</details>

<details>
<summary>1.15.0 to 1.15.2</summary>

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

</details>

<details>
<summary>1.14.0 to 1.14.1</summary>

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

</details>

<details>
<summary>1.13.0</summary>

1.13.0:

- `mk_dct.h`: discrete cosine and sine transforms of types I to IV (FFTW's definitions) at arbitrary supported lengths, on strided lines,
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

</details>

<details>
<summary>1.12.0 to 1.12.1</summary>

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

</details>

<details>
<summary>1.11.0 to 1.11.1</summary>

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

</details>

<details>
<summary>1.10.0 to 1.10.2</summary>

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

</details>

<details>
<summary>1.9.0</summary>

1.9.0:

- `mk_vcache.h`: `mk_vcache_order` reorders a triangle list for the post-transform vertex cache by Forsyth's method,
  with integer scores, so the result is the same bytes everywhere; `mk_vcache_acmr` gives an order's average cache
  misses per triangle under a FIFO cache. No other header changed.

</details>

<details>
<summary>1.8.0</summary>

1.8.0:

- `mk_minmax.h`: fmax, fmin, fmaxf and fminf inline, with glibc's results bit for bit; `MK_MINMAX_LIBM` turns the
  library names in a unit into them, for use with `-include`.

</details>

<details>
<summary>1.7.0</summary>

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

</details>

<details>
<summary>1.6.3 to 1.6.4</summary>

1.6.4:

- The 64-bit `long` checks are spelled `_Static_assert`, so the headers compile as C11 again.

1.6.3:

- `mk_ode23s` chooses its own first step when `*h` is infinite, as `mk_dopri` does.
- The headers whose sizes and counts need a 64-bit `long` (mk_linalg, mk_sparse, mk_geom, mk_sdf, mk_hhd) refuse other
  targets at compile time.
- `make check` runs without meshcheck or an RNG header: those rows print SKIP, and the run ends `wrong: N, skipped: M`.
- t_ode reports the absolute error of y' = -2ty.

</details>
