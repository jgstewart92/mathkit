# mathkit

mathkit is a header-only C23 kit of numerical and geometric methods: dense linear algebra (small systems, the
symmetric eigenproblem, the SVD), banded Cholesky, sparse Krylov solvers and multigrid, FFTs, cosine and sine
transforms and spectral analysis, Poisson's equation on grids, quadrature, ODE steppers, optimizers (inside a box of
bounds too) and finite-difference Jacobians, one-dimensional roots and minima, distribution functions (log Gamma, the
incomplete gamma, normal, chi-square and Student's t), statistics (quantiles, correlation, regression, histograms),
interpolation, random numbers and variates (exponential, gamma, beta, Dirichlet, Poisson, binomial), rate laws in
temperature, distance transforms of grids, the reduction tree and single-precision rules GPU forms are checked
against, triangle-mesh geometry (BVH queries, signed distance grids, surface nets, a triangle order for the vertex
cache, plane cuts into closed pieces), shortest paths for a walker on an occupancy grid (A*, a clearance margin,
waypoints by line of sight), and rigid and similarity registration of point sets (Horn's quaternion fit, ICP). It
needs only libc and libm. Built with `-fopenmp`, its hot loops run on OpenMP threads; without it they run serially and
give the same results. This is version 1.17.0 (`MK_VERSION` in `include/mk_version.h`).

## Using it

Put `include/` on the include path. Every function is `static inline`, so there is nothing to build; link with `-lm`.
Each header includes the others it needs.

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

- `-std=c23`: the headers are C23; they also compile as C11 and C17 (the tests check C11).
- `-ffp-contract=off` is required. It stops the compiler from fusing `a * b + c` into one FMA, which changes rounding
  with the target and the optimization level. The kit's results are meant to be reproducible (the same at any thread
  count, with or without OpenMP), and the tests compare many of them bit for bit. Where the kit wants an FMA it calls
  `fma()`. Give the flag explicitly: compilers differ in their default. Results can still differ between C libraries
  where they go through libm functions such as `sin`, `cos` and `exp`.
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
(`fork`, `setitimer`, `mmap`). It checks that:

- each header compiles alone, as C23 and C11 and with `-fopenmp`, with `-Wdouble-promotion` as well;
- each test `test/t_*.c` passes on the real headers: it exits 0 with at least one PASS row and no FAIL row, within
  `LIMIT` seconds (default 120). A SKIP row, one that cannot run on this machine, is printed and counted in
  `skipped`, never as a pass;
- every planted fault but two is caught. The headers hold 481 test-only faults, each under `MK_MUTATE == N`.
  check.sh builds the fault's test with `-DMK_MUTATE=N`, and the test must print a FAIL row; a timeout, a crash or a
  bare nonzero exit is not a catch (the rules are in `test/judge.sh`). Never define `MK_MUTATE` outside the tests;
- `t_par`, built with `-fopenmp`, gives the same bytes at 1, 2 and 12 threads, and its result hashes (BITS lines) equal
  those of a build without OpenMP;
- the checks discriminate: `test/negctl.sh` shows each thread row that no planted fault reaches failing on a known-bad
  input (those of `t_poisson` and `t_dct`, against copies whose runs of lines follow the thread count, among them),
  and `test/drvctl.sh` shows each of judge.sh's verdicts on a known-bad program.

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

## Threads and determinism

With `-fopenmp` these run on threads: `mk_csr_matvec`, `mk_cg` and `mk_bicgstab` (all but IC(0)'s triangular solves),
`mk_sdf_mesh` and `mk_sdf_mesh_box`, the batch queries `mk_bvh_nearest_many`, `mk_bvh_inside_many` and
`mk_winding_number_many`, `mk_hhd_split`, `mk_dct_grid`, `mk_poisson_periodic` and `mk_poisson_dirichlet` (each
transform's lines in 16 runs fixed by their count, and the symbol's planes), `mk_edt3_f32`, `mk_edt3_label_f32` and
`mk_edt3_signed_f32` (their lines), the `mk_red` calls (their groups), `mk_refit` (its tiles) and `mk_refit_check`,
`mk_gmres` and `mk_gmres_op` (the dots, the fused Gram-Schmidt passes and the vector updates; the caller's callbacks run
on the calling thread), the Chebyshev smoother (`mk_cheb_init`'s power iterations, `mk_cheb_smooth`), `mk_amg_build`
(strength, the tentative prolongator by blocks of aggregates, every sparse product and smoothing by blocks of rows; the
aggregation passes, the transpose and the dense coarse factor are serial), `mk_amg_pc`, `mk_icp` (its closest-point
queries, through `mk_bvh_nearest_many`; the fits are serial) and `mk_path_map_init` (its distance transform, through
`mk_edt3_f32`; the searches are serial). Without `-fopenmp` the pragmas compile out.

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

## Stability

Every part is frozen: from version 1.7.0 on, each call's arguments and results stay the same. A better method comes
later as a new function beside the old one (`mk_decimate2`, say), never as a changed result under the same name. Names
ending in an underscore (`mk_dop_`, `MK_PAR_FOR_`, `mk_bvh_count_wind_`) are internal, even where a test calls them.

What the mesh parts, the any-length FFTs, the motion split and the random variates guarantee:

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
- `mk_dct_pair`: against the definition, max error at most eps (log2 n + 6) max |X| at any length, where for types I
  to III a pair's max |X| is the larger line's (pass b NULL for a line's own); `mk_dct_grid` meets each line's own,
  scaling the smaller line of a pair by a power of 2 first. A round trip within 2 eps (log2 n + 6) max |x|.
- `mk_hhd_split`: its sine transform is `mk_dct`'s DST-I; the three parts add up to the field within 4 ulps of the
  largest term at each pixel, any two of them have |cos| at most 1e-10, and the bytes are the same at any thread count, at sizes from 2 x 2 to 3840 x 2160; on
  one thread of an x86-64 desktop 1920 x 1080 takes under 0.2 s, and any height under 3 times its time a pixel.
- `mk_decimate`: from a closed input with no crossing pair, the result is closed with the same components and genus
  and no crossing pair; every removed vertex lies within `dist` of the result and every sample point of the result
  within `dist` of the input; edges folded over 90 degrees never lengthen; the volume moves by at most `dist` times
  the area; an input with no triangle under `minalt` high gives none; `mk_decimate_map` names each result face's input
  face.
- `mk_sepvol`: vertices only move (the same vertices in the same order, the same faces) and the moved mesh gains no
  crossing pair with itself; inside vertices plus crossing pairs never end above the input's, and bit 128
  (`MK_SEPVOL_PAIRS_ROSE`) says when the crossing pairs alone did; in held mode no fold over 90 degrees is made; the
  volume before and after is reported. `mk_sepvol_multi` takes several held meshes in one call, each kept separate;
  `mk_sepvol_restore` gives volume back without crossing, entering or sweeping over a held mesh.
- `mk_overlap_volume`: the shared volume within the lattice's error of the exact one; with `MK_OVL_ALL`, `vol_a` and
  `vol_b` are each mesh's whole volume, within 0.05 % of its signed volume at h 0.2 mm on organ-sized meshes.
- `mk_graft_stitch`: 0 only for one closed piece wound as S is, with no pinched vertex, no new triangle of zero area
  and no more crossing pairs than S had; a dropped piece over 1 % of S's volume, an inverted piece, an open result, a
  zero-area triangle or new crossings each give a code over 0 with the result, and -1 gives a reason.
- `mk_mtet`: closed and manifold inside the box, wound outward, no triangle with |2A| under 0.01 h^2; a part with no
  solid or gap thinner than 2 h keeps its components and Euler characteristic, and a ball's volume is low by about
  (h/R)^2 / 2.
- `mk_refit`: a result with status `MK_REFIT_OK` is closed, has no crossing pair, a positive volume, and passes
  `mk_refit_check` against every obstacle given: no crossing pair with it, no vertex inside it (when it is closed) or of
  it inside the result, and a least gap, face to face, of at least `gap_ok`. With a target volume the part grows only while it stays
  under the target, so it ends over it only when the build without growth already is. Its bytes are the same at any
  thread count.
- `mk_cut_loops` and `mk_cut_clip`: on 0, every region with its caps (`mk_cut_piece`) is closed and wound as the input,
  each cap's vertices and triangles are those of both regions it closes (wound opposite), the regions' volumes sum to the
  split surface's, every new vertex is `V[a] + t (V[b] - V[a])` of its source edge bit for bit, and no input vertex moves
  farther than `snap`, nor any but those a loop passes through.
- `mk_vcache_order`: the result is a permutation of the input's triangles, each with its three indices in their order;
  the scores are integers, so the same input gives the same bytes on every machine and compiler; on a shuffled
  160 x 160 grid and a shuffled 120 x 96 sphere, ACMR at most 0.75, 0.72 and 0.70 at caches 16, 32 and 64.
- `mk_rvar_*`: each draw takes its words from the stream in a stated order, through `mk_rng_u01`, `mk_rng_u53` and
  `mk_rng_gauss` only, so the same stream gives the same bytes; the header's top comment states the order and the words
  a draw takes (`mk_rvar_exp`, the Poisson under mean 10 and the binomial under n min(p, 1 - p) 10: exactly one). A GPU
  kit with bit-equal streams gives the same draws by consuming the same words in the same order. `mk_rvar_exp(g, r)` is
  `-log(mk_rng_u01(g)) / r` bit for bit.

## Headers

| header | what | main calls |
|---|---|---|
| mk_version.h | the version | MK_VERSION, MK_VERSION_MAJOR, MK_VERSION_MINOR, MK_VERSION_PATCH |
| mk_par.h | the block scheme behind the threads | mk_par_blk, mk_par_nblk, mk_par_range |
| mk_vec.h | 3-vectors, unit quaternions (w, x, y, z), rigid transforms | `mk_v3_*`, `mk_q_*`, `mk_xf_*`, mk_lerp |
| mk_minmax.h | fmax, fmin, fmaxf and fminf inline, the results of glibc 2.44 bit for bit, -0 below +0 | mk_fmax, mk_fmin, mk_fmaxf, mk_fminf; MK_MINMAX_LIBM |
| mk_rng.h | `xoshiro256**` streams, splitmix64, Neumaier sum | mk_rng_seed, mk_rng_u01, mk_rng_gauss, mk_sum_add |
| mk_stats.h | selection, median, type-7 quantiles, Welford | mk_select, mk_median, mk_quantile, `mk_welford_*` |
| mk_corr.h | covariance, Pearson and Spearman correlation, ranks, least-squares lines and regression with standard errors, Theil-Sen with Sen's interval, weighted Welford, histograms | mk_cov, mk_pearson, mk_spearman, mk_rank, mk_ols_line, mk_ols, mk_theil_sen, `mk_wwelford_*`, mk_hist, mk_hist_edges, mk_hist_bin |
| mk_rvar.h | random variates on `mk_rng` streams: exponential, gamma, beta, Dirichlet, Poisson, binomial | mk_rvar_exp, mk_rvar_gamma, mk_rvar_gamma_log, mk_rvar_beta, mk_rvar_dirichlet, mk_rvar_poisson, mk_rvar_binomial |
| mk_interp.h | 1-D PCHIP, natural cubic spline, linear | mk_pchip_eval, mk_spline_slopes, mk_hermite_eval |
| mk_linalg.h | small dense matrices | mk_lu, mk_chol, mk_lstsq, mk_sym_jacobi, mk_tridiag, mk_solve3 |
| mk_symeig.h | the dense symmetric eigenproblem past about 30 unknowns: Householder tridiagonal reduction, implicit QL | mk_sym_eig |
| mk_svd.h | the thin singular value decomposition of a dense matrix of any shape (Golub-Kahan) | mk_svd |
| mk_band.h | banded symmetric positive definite systems by Cholesky, whole or partial (the trailing block left as its Schur complement) | mk_band_chol, mk_band_fwd, mk_band_back, mk_band_solve |
| mk_fft.h | radix-2 FFT in 1-D to 3-D, real input; any length | mk_fft_plan, mk_fft_c, mk_fft3_c, mk_rfft, mk_fftm_c |
| mk_fftv.h | complex FFT of any length on vector registers: mk_fftm's transform (radices 8, 4, 2, 3, 5, 7, primes to 61 by pairs, Bluestein), faster | mk_fftv_plan, mk_fftv_c, mk_fftv_free |
| mk_dct.h | discrete cosine and sine transforms, types I to IV, any length, on strided lines or along a grid's axes | mk_dct_plan, mk_dct_pair, mk_dct_grid, mk_dct_work |
| mk_poisson.h | Poisson's equation on a periodic or a zero-boundary box in 1 to 3 dimensions, by transforms | mk_poisson_periodic, mk_poisson_dirichlet |
| mk_spec.h | windows, STFT, Welch spectra, coherence | mk_spec_init, mk_stft_frame, mk_welch, mk_csd, mk_coherence |
| mk_quad.h | quadrature: 1-D, triangle, tetrahedron | mk_gauss_legendre, mk_quad_adapt, mk_tri_rule, mk_tet_rule |
| mk_jac.h | a vector function's Jacobian by forward or central differences | mk_jac_fwd, mk_jac_cen, mk_jac_defaults |
| mk_ode.h | RK4, Dormand-Prince, Verlet, ode23s, BDF | mk_rk4_step, mk_dopri, mk_verlet_step, mk_ode23s, mk_bdf_step |
| mk_opt.h | Nelder-Mead, Levenberg-Marquardt, golden, L-BFGS, CMA-ES | mk_nm, mk_lm, mk_golden, mk_lbfgs, mk_cmaes |
| mk_bopt.h | Nelder-Mead, CMA-ES and L-BFGS-B inside a box of per-variable bounds | mk_nm_box, mk_cmaes_box, mk_lbfgsb |
| mk_root.h | one-dimensional zeros and minima without derivatives (Brent); a bracket found by doubling | mk_root_brent, mk_min_brent, mk_root_expand, mk_root_defaults |
| mk_dist.h | log Gamma; the regularized incomplete gamma; normal, chi-square and Student's t distributions and their quantiles | mk_lgamma, mk_gamma_p, mk_gamma_q, `mk_gamma_*_inv`, mk_norm_cdf, mk_norm_quantile, `mk_chi2_*`, mk_t_cdf, mk_t_quantile |
| mk_sparse.h | CSR matrices, CG, BiCGSTAB, each also with a caller's preconditioner | mk_csr_from_triplets, mk_csr_from_bsr3_lower, mk_cg, mk_bicgstab, mk_cg_pc, mk_bicgstab_pc |
| mk_krylov.h | restarted GMRES, matrix-free or on mk_csr; the Chebyshev smoother | mk_gmres_op, mk_gmres, mk_gmres_defaults, mk_cheb_init, mk_cheb_smooth, mk_cheb_pc |
| mk_amg.h | smoothed-aggregation algebraic multigrid, a V-cycle preconditioner | mk_amg_build, mk_amg_pc, mk_amg_free, mk_amg_defaults |
| mk_geom.h | triangle queries, BVH, winding number | mk_closest_pt_tri, mk_ray_tri, mk_bvh_build, `mk_bvh_*` |
| mk_sdf.h | triangle mesh to a signed distance grid | mk_sdf_mesh, mk_sdf_mesh_box, mk_sdf_sample, mk_sdf_free |
| mk_snet.h | surface nets on labels or a field | mk_snet_build, mk_snet_build_iso, mk_snet_faces, mk_snet_split |
| mk_vpflow.h | volume-preserving flow of a vector potential | mk_vp_ok, mk_vp_vel, mk_vp_advect, mk_vp_jacdet |
| mk_hhd.h | Helmholtz-Hodge split of 2-D motion | mk_hhd_init, mk_hhd_split, mk_hhd_readout |
| mk_ovl.h | shared volume of two closed meshes | mk_overlap_volume, mk_ovl_bvh |
| mk_sepvol.h | interpenetrating closed meshes moved apart | mk_sepvol, mk_sepvol_multi, mk_sepvol_restore |
| mk_dec.h | decimation without folds or crossings | mk_decimate, mk_decimate_map, mk_dec_defaults |
| mk_graft.h | marching tetrahedra; a mesh region replaced | mk_mtet, mk_graft_patch, mk_graft_stitch |
| mk_refit.h | a part rebuilt closed and clear of the meshes round it; the contact test between two meshes | mk_refit, mk_refit_check, mk_refit_obj_init, mk_refit_open_edges, mk_refit_defaults |
| mk_vcache.h | a triangle order for the post-transform vertex cache (Forsyth); its cache misses | mk_vcache_order, mk_vcache_acmr |
| mk_cut.h | a closed mesh cut along planes into closed pieces that join exactly, each new vertex's source; a plane's loops probed | mk_cut_loops, mk_cut_clip, mk_cut_piece, mk_cut_defaults, `mk_cut_probe_*` |
| mk_reg.h | rigid and similarity registration: the best rotation, translation and scale between paired points (Horn's quaternion; Kabsch, Umeyama, weights), and ICP onto a mesh or a point cloud, point to point or point to plane, with trimming | mk_reg_horn, mk_icp, mk_icp_defaults, `mk_sim_*` |
| mk_rate.h | how a rate, a relaxation time or a viscosity follows temperature | mk_rate_q, mk_rate_arrhenius, mk_rate_wlf_log10, mk_rate_walther |
| mk_edt.h | squared Euclidean distance transform of a float grid; labels of the nearest source; signed distance of a mask | mk_edt1_f32, mk_edt3_f32, mk_edt3_label_f32, mk_edt3_signed_f32, MK_EDT_FAR |
| mk_path.h | least-cost paths for a walker on a 2-D occupancy grid: 8-connected A* (octile heuristic, exact integer costs, a fixed tie rule), a clearance margin from mk_edt's distance, a soft cost near walls, waypoints by line of sight | mk_path_defaults, mk_path_map_init, mk_path_find, mk_path_clearance, mk_path_free, mk_path_map_free; MK_PATH_NONE, MK_PATH_START, MK_PATH_GOAL |
| mk_red.h | the fixed reduction tree of GPU kits, on the CPU: sums, dot products, extrema, mean and variance | mk_red_sum, mk_red_dot, mk_red_max, mk_red_welford, mk_red_blocks |
| mk_f32.h | single-precision rules for checking GPU forms: flush-to-zero around a pass, reciprocals made in double | mk_ftz_begin, mk_ftz_end, mk_recip_f32, MK_FTZ_HAVE |

Each header's top comment describes its method, layouts and limits; each call's comment gives its arguments and
return values.

## Conventions

- Names: functions and types `mk_*`, macros and constants `MK_*`. Options come in a struct that the header's
  `mk_*_defaults` fills (`mk_jac`, `mk_gmres`, `mk_cheb`, `mk_amg`, `mk_dec`, `mk_refit`, `mk_cut`, `mk_root`, `mk_icp`,
  `mk_path`); where a call says so, NULL stands for the defaults. A value marked MADE UP in a header was chosen, not
  measured: `mk_root`'s 200 steps, `mk_icp`'s 100 fits and rtol 1e-6, `mk_path`'s soft band (one radius) and soft cost
  (1), and `mk_reg_horn`'s tie thresholds among them.
- Doubles throughout, except `mk_sdf`'s stored distances, the scalar fields `mk_snet_build_iso` and `mk_mtet` read,
  `mk_edt`'s grids and `mk_recip_f32`'s table, which are `float`.
- Flat, row-major arrays with 0-based indices: a dense matrix is `a[i * n + j]`; a mesh is `V[3 v + k]` (coordinates)
  and `T[3 t + j]` (vertex indices); a grid is indexed `(k n1 + j) n0 + i`, x fastest.
  `mk_edt.h` takes its grid as `nx x ny x nz` with z fastest, point `(i ny + j) nz + k`, the order of the GPU kit it
  pairs with: a grid of this kit's order is `mk_edt3_f32(D, n2, n1, n0)`.
  `mk_path.h` takes its grid x fastest, cell (x, y) at `y nx + x`, the kit's order (its distances are
  `mk_edt3_f32(D, 1, ny, nx)` on the same memory); a cell's centre is at its integer coordinates, and the waypoints
  are in those units.
  A point set (`mk_reg`) is laid out as a mesh's vertices, `P[3 i + k]`, and a similarity `mk_sim` is p' = s R(r) p + t
  with r a unit quaternion (w, x, y, z), `mk_xf` with a scale. `mk_sym_eig` returns its vectors in columns, as
  `mk_sym_jacobi` does. `mk_svd` is thin, k = min(m, n): u is m x k (column j the j-th left vector) and vt is k x n
  (row j the j-th right vector). `mk_band.h` stores a symmetric band by the columns of its lower triangle,
  `B[c (bw + 1) + k]` = A[c + k][c] for k = 0 to bw.
- Sizes are `int` in most calls; `long` or `size_t` where arrays can be larger (statistics arrays, triplet counts,
  point batches). `mk_vcache_order` and `mk_vcache_acmr` take a GPU's index buffer: `uint32_t` indices, a `size_t`
  triangle count.
- Return codes: 0 for success and -1 for a bad argument, no memory or a non-finite result. `mk_cg` and `mk_bicgstab`
  return 1 when they stop short of the tolerance. `mk_edt1_f32`, `mk_ftz_end` and `mk_recip_f32` return nothing; the
  three grid calls of `mk_edt` and `mk_red_welford` return 0 or -1; `mk_ftz_begin` returns -1 where it cannot set the
  mode; the other `mk_red` calls return their value, NaN for a missing array. `mk_graft_stitch` returns 1 to 5 with its result when that result is
  not clean: 2 inverted, 1 open, 3 split, 4 a zero-area triangle, 5 new crossing pairs, the first of them in that
  order, with every fault a bit in `rep->faults`; on -1, `rep->reason` says why. Some calls use -2 for a second
  failure: no memory in `mk_ode23s` and `mk_bdf_step`, an unusable held mesh in `mk_sepvol`, `mk_sepvol_multi` and
  `mk_sepvol_restore`. Calls that return a value say how they fail: `mk_lstsq`, `mk_lm` and `mk_vcache_acmr` return
  -1, `mk_nm`, `mk_nm_box` and the `mk_rate` laws NaN (`mk_rate_walther_fit` -1); `mk_lbfgs`, `mk_cmaes`,
  `mk_cmaes_box` and `mk_lbfgsb` set `status` to -1 (and return NaN when they cannot start). The `mk_bopt` calls refuse
  a box with a NaN bound, lo > hi, lo = +inf or hi = -inf, or a start that is not finite, before any call of the
  function; a start outside the box is clamped onto it. `mk_vcache_order` leaves the list untouched when it returns
  -1. `mk_refit` returns its status, 0 to 3 (clear, in contact, not closed or crossing itself, nothing left), with its
  result, and -1 with none; `mk_refit_check` 1 for a contact and 0 for none. `mk_cut_loops` and `mk_cut_clip` return 1 to 8 for a refusal
  (`MK_CUT_*`, the cut in `out->bad`) and -1 for a bad argument or no memory, each with `out->reason` and no result.
  `mk_path_find` returns 0 with a path, `MK_PATH_NONE` 1 when no path joins the two cells, `MK_PATH_START` 2 or
  `MK_PATH_GOAL` 3 for one outside the grid or on a wall, each with no path held, and -1 for a bad argument or no
  memory; `mk_path_map_init` 0 or -1, the map left empty.
  `mk_gmres` and `mk_gmres_op` return 1 when they stop short of the target (maxit, or a cycle that did not lower the
  residual), with the report in `mk_gmres_report`. `mk_root_brent`, `mk_min_brent` and `mk_root_expand` return 1 when
  `maxit` steps ran out, with the best point and its bracket in `out`, which counts the steps and the calls of f, and
  -1 also for a bracket without a sign change or a NaN value of f. `mk_icp` returns its status, `MK_ICP_CONVERGED` 0,
  `MK_ICP_MAXIT` 1 or `MK_ICP_FEW` 2 (under 3 pairs left), with its result, and -1 with the guess untouched.
  `mk_sym_eig` and `mk_svd` return the QL or QR steps they took, or -1; `mk_band_fwd`, `mk_band_back` and
  `mk_band_solve` return nothing. `mk_cov`, `mk_pearson` and `mk_spearman` return NaN for a bad argument, too few
  values or a series without spread, the `mk_dist` calls NaN for a bad argument, and the `mk_rvar` draws NaN for a bad
  parameter (`mk_rvar_dirichlet` -1), taking no word from the stream. Counts from `mk_rvar_poisson` and
  `mk_rvar_binomial` are doubles holding integers.
- Callbacks: `mk_op_fn` (mk_sparse.h), `int f(void *ctx, const double *x, double *y)`, y = Op x, nonzero for a
  failure, which the solver returns as -1. `mk_fn1` (mk_opt.h and mk_root.h, the same type), `double f(double x,
  void *ctx)`, is the function of one variable `mk_golden` and the `mk_root` calls take.
- Memory: a call that builds an object (`mk_fft_plan`, `mk_spec_init`, `mk_csr_from_triplets`, `mk_bvh_build`,
  `mk_sdf_mesh`, `mk_snet_build`, `mk_hhd_init`, `mk_graft_init`, `mk_mtet`, `mk_refit_obj_init`, `mk_refit`,
  `mk_cut_loops`, `mk_cut_clip`, `mk_cut_probe_init`, `mk_dct_plan`) allocates it with `malloc`. Free it with the matching `*_free`
  (`mk_gmesh_free` for a mesh), which is also safe after a failed build. `mk_snet_faces` returns a `malloc`'d array for
  `free`. Calls that need scratch space either take a work array from the caller (`MK_RK4_WORK(n)`, `MK_DOPRI_WORK(n)`,
  `mk_fftm_c`'s and `mk_fftv_c`'s `work` (n values, apart from a; `mk_fftv_c` takes NULL and allocates them),
  `mk_dct_pair`'s `work` of `mk_dct_work(p)` values, `MK_JAC_WORK(m, n)`) or allocate and free it
  within the call; `mk_dct_grid` and both Poisson solves allocate and free their own, and so do `mk_svd`, `mk_icp` (84
  bytes a source point), `mk_ols`, `mk_rank`, `mk_spearman` and `mk_theil_sen` (up to 64 MiB of slopes); `mk_sym_eig`
  and the `mk_band` calls need nothing beyond their arrays. `mk_amg_build` and
  `mk_cheb_init` allocate; free with `mk_amg_free` and `mk_cheb_free` (safe after a failed build). `mk_gmres_op` takes a
  work array of `MK_GMRES_WORK(n, m)` doubles from the caller, or NULL to allocate within the call.
  `mk_path_map_init` builds a map and `mk_path_find` a path; free them with `mk_path_map_free` and `mk_path_free`
  (safe after a failed call). `mk_path_find` allocates 25 bytes a cell of scratch and frees it within the call.
- Borrowed pointers: a tree (`mk_bvh`), a graft (`mk_graft`), a potential (`mk_vp`) and an obstacle (`mk_refit_obj`)
  keep pointers to the caller's arrays, which must outlive them; a hierarchy (`mk_amg`) keeps its first level's matrix
  and a smoother (`mk_cheb`) its matrix.
- Threads: no call has global or static mutable state. An object a call takes as `const` (a plan, tree, matrix or grid)
  is only read, so threads may share it. Each thread needs its own `mk_rng`, `mk_sum`, `mk_welford`, `mk_wwelford` and
  work arrays. `mk_dist` and `mk_rvar` do not call the C library's `lgamma`, which writes the global `signgam`, so
  threads may call them at once.
  An `mk_amg` or `mk_cheb` writes its own work vectors in a V-cycle or smoothing, so each serves one thread at a time.
- Non-finite values: `mk_sdf_mesh`, `mk_overlap_volume`, the three `mk_sepvol` calls, `mk_decimate`, `mk_graft_init`,
  `mk_refit`, `mk_refit_obj_init`, `mk_cut_loops`, `mk_cut_clip`, `mk_reg_horn` and `mk_icp` refuse non-finite
  coordinates, the last two non-finite weights too (`mk_bvh_build` does not check them). The solvers return -1 for a NaN
  or vanishing pivot or a non-finite answer rather than return it; `mk_sym_eig` and `mk_svd` refuse a NaN or infinite
  entry, and `mk_band_chol` a pivot that is not positive and finite. The statistics calls need NaN-free input and give
  NaN for an empty array; `mk_corr`'s calls refuse a non-finite value, except `mk_rank` and `mk_spearman`, which rank
  infinities, and the histograms, which count NaN and infinite values apart. `mk_sum` gives the IEEE result once the sum
  is not finite.
- Units are the caller's, except temperatures in K where `mk_rate_arrhenius` and `mk_rate_walther` need them, and the
  latter's mm^2/s. Angles are in radians, except `mk_dec_opts`' `minangle` and `fold`, in degrees.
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

## Known limits

- `mk_minmax.h` orders -0 below +0 on every machine. A NaN goes to the linked C library's function. glibc 2.44 orders zeros the
  same way; an older glibc or another C library may not, so only a zero's sign can differ from its own `fmax` and `fmin`.
- No sparse direct solver or ILU. IC(0)'s triangular solves are serial.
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
- `mk_winding_number` costs O(triangles) per point, and so does each node of an odd row in `mk_sdf_mesh`.
- `mk_gauss_legendre` is O(n^2): n 65536 takes about 23 s.
- `mk_dopri` and `mk_ode23s` stop with -1 when the step falls below 1e-14 of the span, so a fast start on a long span
  needs a call of its own. `hmax` is met to within half an ulp of t.
- `mk_lu` refuses a pivot under 1e-13 of the matrix's largest entry, which turns away `mk_ode23s` steps past about 1e10
  on Robertson's problem. `mk_solve3` refuses only an exact zero pivot: a matrix singular to rounding gives 0 and a
  huge x.
- `mk_cg` and `mk_bicgstab` return 1 when a restart does not lower the true residual, so a tol at the attainable
  accuracy can end with 1. On -1, `relres` is the iteration's last.
- An infinite value makes `mk_welford`'s mean NaN from then on.
- `mk_tri_rule` past degree 5 and `mk_tet_rule` past degree 3 return 0 points.
- In mk_sdf.h a box one node thick gets no sweeps (its far nodes keep an upper bound), and above about 2^39 h a
  face-diagonal ray can be counted twice.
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
- `mk_rate_wlf_log10` describes a polymer from its glass temperature to about 100 K above it; under Tref - 0.99 C2 it is
  held, not a glass law. `mk_rate_walther` is for 2 mm^2/s and more, and knows nothing of the wax or polymer that thickens
  a cold oil. Subtracting 1/T and 1/Tref costs `mk_rate_arrhenius` up to theta (1/T + 1/Tref) times 2^-53 of its result.
  `mk_rate_q` and `mk_rate_wlf_log10` form T - Tref in double, and the WLF law C1 (T - Tref) and C2 + T - Tref: where
  one passes the largest double (T - Tref past 1e307 for C1 17.44) they give 0, inf or NaN, not the law's value.
  `mk_rate_walther_fit` also refuses nu up to 0.3 + 2e-16 (nu + 0.7 rounds to 1), an infinite nu, and temperatures so
  near that their log10 are equal.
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
- A start or a goal in the margin backs out along one chain of steepest ascent of the distance; a chain that ends
  inside the margin (a corridor narrower than 2 r) gives `MK_PATH_NONE`.
- One thread a search. On one core of a desktop under load (-O2), a 1024 x 1024 grid: a perfect maze's 91,305-cell
  path in 16 to 20 ms, walls at 25 % (350,000 cells expanded) in 43 to 46 ms, rooms with doors for a walker of radius 7
  under the soft cost (510,000 expanded) in 56 to 59 ms; the map in 19 to 36 ms.
- `mk_red` is a reference for checking, not the fastest sum: its compensated lanes and two-sum tree cost several
  times a plain loop. A NaN result is NaN, its bits the machine's. A GPU form matches it only where the GPU compiler
  fuses nothing (no FMA contraction in the device code).
- `mk_ftz_begin` sets the calling thread's mode only, and flushes double precision as well as float. Expressions the
  compiler evaluates at build time are not flushed. Machines other than x86-64 and aarch64 get -1 and no flushing.
- `mk_theil_sen` keeps every pairwise slope: n is at most `MK_THEIL_MAXN` (4096; 8,386,560 slopes, 64 MiB, about 0.1 s).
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

## What the tests check

- t_vec: known turns, composition, matrix round trips, inverse transforms, slerp, constant-rate integration, `mk_lerp`.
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
- t_fft: a cosine's two bins, Parseval, round trips, a direct DFT in 1-D, 2-D and 3-D, split equal to complex, real
  input; `mk_fftm` against a long-double DFT within its stated bound, both directions, at every length to 520 and at
  13 lengths to 2^20 (Bluestein's included), its stored twiddles and chirps correctly rounded, and its direct-sum
  fallback.
- t_fftv: `mk_fftv` against a long-double DFT within its stated bound, both directions, at every length to 520 and at
  22 lengths to 2^20 (powers of 2, 2^a 3^b 5^c 7^d, a radix-2 pass, 11, 13, 17 and 19 by their pairs, odd lengths,
  Bluestein's); its stored twiddles and chirps correctly rounded (580,445 values in 8 plans); refusals and an empty
  plan; its own scratch giving the bits of the caller's; round trips; agreement with `mk_fftm`. It is built with four
  values a vector, so every path runs on any x86-64 machine; check.sh builds it again with two and one a vector, as
  plain C and with `-march=native`, and each must print the same BITS lines (a hash of 25 lengths' results); planted
  fault 717 (plain C's sums in another order, within the bound) must make them differ.
- t_linalg: solve residuals, determinants, singular and indefinite refusals, least squares with dependent columns
  (two stored cases in test/data), a 6 x 6 symmetric matrix with known values, 3x3 paths, the tridiagonal solve's
  backward error on random systems, refusals.
- t_symeig: random matrices of 3 to 150 (residual and orthogonality within 4 n eps max|a|, values ascending, at most
  3 n steps), values alone the same bits, a NaN below the diagonal not read (the same bits), the matrix times 2^900 and
  2^-1000 (values scaled exactly, vectors the same bits), the values within 8 n eps max|value| of `mk_sym_jacobi`'s;
  tridiag(-1, 2, -1) against 2 - 2 cos(k pi / 51), Wilkinson's W21+ and its close pair, values 1, 1, 1, 2, 2, 3,
  diagonal and zero matrices, n 0, 1 and 2; refusals.
- t_svd: random matrices from 2 x 2 to 150 x 60, tall and wide, 1 x 7 and 7 x 1 (the reconstruction and the
  orthogonality of U and V within 4 max(m, n) eps max|a|, values descending), values alone the same bits, the matrix
  times 2^900 and 2^-1000 (values scaled exactly, vectors the same bits), the largest value against the square root of
  the Gram matrix's largest eigenvalue; known values 3, 2, 2, 1e-4, 1e-8, 1e-12 within 1e-14, a rank-2 7 x 5, the shift
  matrix and a bidiagonal with a 0 on its diagonal (the zero-chasing paths), the zero matrix; refusals.
- t_band: x and L against `mk_chol`'s dense ones for n 1 to 200 and bandwidths 0 to 20 (past n among them), within
  8 (bw + 1) eps; a partial factor's trailing block against the dense Schur complement, and forward, a dense Schur solve
  and back against A's solution; bandwidth 0 exactly; n 0; refusals (indefinite, an infinite pivot, a NaN, nstop past n,
  bw -1, n -1).
- t_rng: xoshiro256** against its authors' reference output, uniform ranges, Gaussian moments, chi-squared of
  `mk_rng_below`, the sum 1 + 1e100 + 1 - 1e100 = 2; with `RIBBON_RNG_H`, seeded streams against an independent
  implementation bit for bit.
- t_stats: known medians, random arrays with ties against sorting, quantiles of 1..10, Welford against a direct sum,
  at an offset of 1e9, and merged.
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
  calls against one, given edges with infinite ends; every refusal, with the outputs untouched.
- t_rvar: each variate against its distribution over 10^6 draws, by Kolmogorov-Smirnov against the CDF (exponential at
  two rates; gamma at shapes 0.01 (its log), 0.3, 0.999, 1, 1.5, 3, 10, 10^4 and with a scale; beta at six pairs; both
  of a Dirichlet's marginals at two alpha sets) and by chi-square over bins of expected count 5 or more (Poisson at means
  0.5 to 10^12 either side of 10; binomial at eleven pairs, both methods and p over 1/2, n to 2^53), each at p > 1e-4,
  and their means; a Dirichlet's sum and covariance; Poisson at 1e15 by mean and variance; the log densities against
  lgammal to 1e5 and by neighbours' ratios to 4e15; the words each draw takes (exactly one for the exponential and the
  inversions; even counts for the two-word tries); gamma and its log on the same words; the bytes of one mixed stream
  twice and as recorded for this version; refusals taking no word.
- t_interp: PCHIP bit for bit against a reference implementation written out in the test (22000 queries),
  monotonicity, a natural spline on sin, straight lines, one-point tables, tiny secants, tables of 2^30 nodes.
- t_opt: Rosenbrock for every method, a coupled quadratic, an exponential fit, golden section, a rotated 10-D
  ellipsoid of condition 1e6, Rastrigin with restarts, and Brown-Dennis and Penalty I at their published minima;
  Nelder-Mead's shrink step, every point it asks for, exactly.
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
- t_ode: RK4's order 4, Dormand-Prince against its tolerance and backward, Verlet's order 2 and bounded energy,
  Robertson's kinetics against Hairer and Wanner's reference values, Van der Pol at mu 1000 against its asymptotic
  period, BDF orders 1 and 2, an infinite first step, atol 0 with a component that stays exactly 0 (all three
  solvers integrate it), a NaN in one component that f does not read (no step is taken), refusals.
- t_sparse: a Laplacian against a known solution, CG within its sqrt(kappa) iteration bound, IC(0) and block-Jacobi
  against a dense LU, a singular periodic Laplacian, BiCGSTAB on upwind convection-diffusion, b scaled by 2^600 giving x
  scaled bit for bit, extreme scales, size refusals.
- t_krylov: GMRES(10) against a reference written out in the test (the textbook steps with serial dots), bit for bit,
  without and with Jacobi; its products counted; matrix-free (a stencil) against mk_csr bit for bit; the caller's work
  array; b scaled by 2^600 and 2^-600 (the same iterations, x scaled exactly); five distinct eigenvalues in five
  iterations; a singular operator (1, x no worse than its start, no zero column read as converged); maxit, b = 0, atol
  alone; IC(0) and block-Jacobi; A scaled by 1e-15 in the iterations A takes; b's largest entry at 2^-1030 and 2^-1060;
  diag(1, 0, 1) with no huge null part; every refusal and callback failure; the Chebyshev smoother against its
  polynomial on a 1-D Laplacian's eigenvectors, from zero and from x, at degrees 1 to 5; its power iterations rising to
  the largest eigenvalue, and 15 of them within 5 % on a 256 x 256 Laplacian; mk_cg_pc, mk_bicgstab_pc and mk_gmres_op
  with it; refusals.
- t_amg: a chain's aggregates counted by hand, a coupling dropped as weak in one row and met by the next, an anisotropic
  grid's aggregates each in one row; an elastic beam of tetrahedra (its stiffness checked against its rigid-body modes):
  the tentative prolongator orthonormal with T Bc = B, CG with the V-cycle with the 6 rigid-body modes against the 3
  translations and against scalar unknowns, the V-cycle symmetric; the coarse operator against R A P formed column by
  column, R = P^T, columns sorted; held unknowns as identity rows left out of the aggregates, and a piece the rest does
  not reach kept on the coarser levels; 2-D Poisson at 64^2, 128^2 and 256^2 (the same iterations), 3-D Poisson with CG
  and BiCGSTAB; a Neumann problem's shifted coarse factor, and a high-contrast chain's unshifted one (CG in one
  iteration); strength from another matrix; one level factored; GMRES with the V-cycle on convection-diffusion (the
  coarsest by LU); refusals.
- t_quad: Gauss-Legendre exact to degree 2n - 1 and not past it (n 1..20), Kronrod 15 exact to degree 22 and its error
  estimate, endpoint singularities, an oscillatory integral, triangle and tetrahedron rules exact to their degree.
- t_spec: I0 against tabulated values, Parseval for each window, a sine's amplitude, white-noise level 2 s^2 / fs,
  coherence and transfer function of a known noisy linear system, the Blackman-Harris -92 dB sidelobe, STFT padding.
- t_geom: closest point against an independent method (200000 cases), ray-triangle against Möller-Trumbore, rays
  aimed at every edge and vertex of a closed sphere (none slips through), tree queries against brute force, inside
  tests against analytic solids, and edge cases (NaN and 1e308 vertices, deep trees, ties, slivers).
- t_sdf: a sphere and a torus against their analytic distance, the sign at every node of nested shells, a random closed
  mesh against brute force, an open mesh, overlapping spheres with and without `MK_SDF_FILL`, refusals, sampling.
- t_snet: a ball raw and relaxed (closed, Euler 2, each vertex in its dual cell), a ball from its distance field, two
  labels sharing their interface, a torus, two voxels meeting at an edge, refusals; writes OBJ files for meshcheck.
- t_vpflow: div u, a ball's volume carried through the flow, the map's Jacobian, a rigid rotation against its exact
  answer (order 4), a periodic axis, refusals.
- t_hhd: a pinhole camera's flow (Longuet-Higgins and Prazdny 1980) over a wall, a tilted plane and a room against the
  formulas for focus, expansion and roll, and the focus fit's residual; the parts' orthogonality, divergence and curl;
  known potentials split back along either axis and through Bluestein's transform; the sum within 4 ulps and |cos|
  within 1e-10 at sizes from 2 x 2 to 3840 x 2160.
- t_sepvol: balls and cubes sunk into each other, a ball out of a held one (the held mesh unchanged byte for byte),
  crossed bars, nested shells; inside judged independently by each part's winding number; inside vertices plus
  crossing pairs never above the input's, and bit 128 when the pairs alone are; in held mode the moves smoothed in
  space and no new fold over 90 degrees; several held meshes in one call; the volume given back; writes OBJ for
  meshcheck.
- t_dec: a sphere and a torus within the distance bound (by brute force both ways) and the volume within `dist` times
  the area, topology kept, close walls without crossings, no new folds, held vertices, regions, an open rim, a face
  map over two groups (and `mk_decimate`'s faces equal to `mk_decimate_map`'s), a tent over a sliver with no low
  triangle made, the neighbour list after the marks pass 2^31 and 2^32, refusals; writes OBJ for meshcheck.
- t_ovl: two spheres' lens against its analytic volume on each axis, whole volumes with `MK_OVL_ALL` within 0.05 % of
  the meshes' own, a box pair on the lattice (exact), disjoint and nested pairs, an open mesh's odd lines, refusals.
- t_graft: marching tetrahedra on a sphere and a torus (closed, Euler, the volume against its law, no zero-area
  triangle), then a dent carved into a sphere and stitched back closed, against the analytic volume, with the untouched
  triangles kept; the patch unthinned, on a fine sphere and a coarse one; each return code over 0 on an input made to
  give it, in their order, and the refusals with their reasons; writes OBJ for meshcheck.
- t_refit: the checker on pairs with known answers (two balls 0.03 apart against the gap by brute force, one inside
  another, crossing balls, an open sheet through a ball read with and without an inside, a needle through a plate either
  way round, a pair past reach, an edge over a plate with no vertex near); edge uses; refits of a ball against a ball it overlaps, an open sheet and a thin closed
  slab (their shells against the swept volumes), two balls as one source, two overlapping balls (one solid piece under
  `MK_REFIT_UNION`, the overlap hollow under `MK_REFIT_PARITY`), a hollow ball with its void dropped and kept, a ball
  over 2 x 2 x 2 tiles, a ball cut in two by an open sheet; a first try in contact and the wider gap after it; a target
  volume reached from below and never passed; the budget's h against its formula; refusals, an obstacle refused for a
  NaN left empty, and a lattice past 2^52 h from 0 refused (h 1e-20, and a ball at x 1e18 with h 0.5); with
  `-fopenmp`, the same bytes at 1, 2 and 12 threads; writes OBJ for meshcheck.
- t_cut: a U tube cut three times, only each plane's loop round its point (the left leg's plane crosses the right leg
  too), the pieces closed, wound one way and outward, the volumes summing to the whole, each cap in its two pieces wound
  opposite, each cap vertex on its plane, every new vertex from its source edge bit for bit, the caps' worst triangle; a
  cut 2 um off a ring of vertices, which snaps onto it; a cone whose plane moves one step to pass rmax; a ball clipped
  by one plane and by three in one call, and wound inward (the pieces wound so too); a torus clipped through its axis
  (two loops, two halves) and through its equator (nested, refused); a plane beside a saddle vertex, which keeps its
  place, and one a dimple short of a vertex, not cut; the probe on a tube inside a tube; each refusal; writes OBJ for
  meshcheck.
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
- t_dct: every type against its definition in long double at every n to 160 and at 13 lengths to 4096 (primes and
  Bluestein lengths among them), two lines through one transform and one alone, a line at stride 3 the same bytes with
  the values between untouched, round trips over each factor, a sampled sine series, every line along each axis of a 3-D
  and a 2-D grid, refusals; with `-fopenmp`, a grid's bytes the same at 1, 2 and 12 threads and as without OpenMP.
  A grid pair of a line of 1e-20 beside one of 1 within the small line's own bound; a zero line beside it 0.
- t_poisson: periodic and Dirichlet in 1-D to 3-D, prime sizes among them: modes inside the band (a Nyquist cosine
  among them) solved within the problem's own amplification of rounding, the stencil giving rho back, phi of mean 0, in
  place the same bytes, 2-D the same bytes as one plane of 3-D, a Gaussian charge with its images against its series in
  long double, the stencil's h^2 convergence on it and on a quartic, exact on a product of quadratics, refusals (a point
  count past 2^40 whose product would wrap among them); with `-fopenmp`, the bytes the same at 1, 2 and 12 threads and
  as without OpenMP.
  Box lengths of 1e155, 1e160, 1e-155 and 1e-160 against -rho / lam.
- t_jac: forward and central differences of a 4 x 3 function at points from 1e-12 to 1e3 against its exact Jacobian
  within truncation plus rounding, the identity exactly I (at 200000 random points from 1e-40 to 1e40 too), a central
  column within a step of overflow refused, typ unread beside typv, fx given or not, the calls counted, typ per
  component, steps that underflow (a NaN column and -1) and a subnormal step that does not, a step away from zero and
  one back from overflow, a value of f not finite, refusals.
  A central side rounding onto x refused at x = -1 as at +1; sides, and values of f, whose difference passes DBL_MAX.
- t_edt: every point against brute force on grids of one, two and three dimensions, from no source to all sources,
  at sides of 4096 and past them (4500 x 30, a line of 10000), walls of 1 x 4096 x 300 and x 600 and two sources in
  1 x 4096 x 130 (sides under 4096, diagonal past it), a line of 5000 whose results pass 2^24; a sourceless grid keeping `MK_EDT_FAR`; the bytes against the method written out in the
  test, on real-valued sources, a real field and values to 3e37; one line in place; the labels (each one a nearest
  source's, the unique nearest where there is one, the same choices at 1, 2, 4 and 8 bytes); the signed distance of
  a ball against |x - c| - R (sign, bound, mean error each side), twice the step, a mask all inside and all outside;
  refusals.
- t_path: the least cost against Dijkstra written in the test (every cell scanned for the least, the same integer costs
  of 2^-24 summed exactly) on 27 random grids from 19 x 37 to 37 x 19, walls 2 % to 40 %, with corners cut, cost
  factors, radii 0.7 to 2.2 and the soft cost (810 queries, 748 paths, every status and cost equal), each path checked
  step by step (walked cells, the corner rule, its cost again); the clearance, walked cells and factors against brute
  force; a door of 5 cells refused at radius 2.6 and passed at 2.4 through its middle cell, a blocked door, a squeeze
  between two walls, a corner past one with and without corners cut, corridors 1 x 40 and 40 x 1; the tie rule on a
  case worked by hand and the same path at 24 orders of the neighbours (60 queries); every waypoint segment against an
  exact test of each cell it meets, their length and cost against the path's, their cost against sampling; a segment
  through a wall's corner point and one across a cell entered on the minor axis refused; a corridor's middle under the
  soft cost; a start and a goal in the margin, a narrow door's mouth the backing out must not pass, and a corridor
  narrower than the walker; the refusals; the bytes recorded for this version; and the time on three 1024 x 1024 grids,
  each cost a heap Dijkstra's.
- t_red: sums, dot products (double and float), extrema and the mean and variance against the tree written out in
  the test, bit for bit, at lengths from 0 to 3,000,017 and on cancelling heads where the merge order shows; the group
  count; the sum against `mk_sum`; an exact integer sum; the variance against `mk_welford`; infinities, NaN, -0;
  refusals.
- t_f32: a denormal product flushed and a denormal input read as zero while flushing, double precision too, the mode
  back after `mk_ftz_end`, nesting, the refusal; reciprocals within 2^-24 + 2^-52 of 1 / x, exact powers of two,
  special values, flushing of a reciprocal under `FLT_MIN`.
- t_regr: exact inputs that once gave wrong results, hangs or overflows in mk_ovl, mk_dec, mk_graft, mk_geom and mk_sdf;
  calls that could hang run in a child process under a CPU limit.
- t_par: with `-fopenmp`, every threaded call at 1, 2 and 12 threads (the transforms, distance transforms, GMRES, the AMG build and
  reductions among them), batches against single calls, and BITS hashes.

No test reaches the NaN guard in `mk_bdf_step`'s error norm with a finite value after the NaN (its Newton change
spreads a NaN to every component, so no input shows it), the rule in `mk_graft_init` that puts a vertex just
off the seam on its neighbours' side (planted fault 372, which changes results only on large meshes), or `mk_refit`'s
margin on carrying a node's inside state (planted fault 423: without it, a node within rounding of a face on a tile's
face can take one sign in one tile and the other in its neighbour, and the surface opens there; seen once in a
30,000-triangle part at h 0.1 mm). `mk_cut`'s `MK_CUT_SPLIT` is reached by large snaps,
points at the surface and a loop's side holding two regions (rows in t_cut and the fuzz harness).

## References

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
- mk_interp.h: Fritsch and Butland 1984, "A method for constructing local monotone piecewise cubic interpolants".
- mk_symeig.h: Golub and Van Loan 2013, "Matrix Computations", fourth edition, section 8.3 (Householder
  tridiagonalization, the symmetric QR step); the implicit QL step as in EISPACK's tql2 (Smith et al. 1976, "Matrix
  Eigensystem Routines: EISPACK Guide").
- mk_svd.h: Golub and Kahan 1965, "Calculating the singular values and pseudo-inverse of a matrix". Golub and Reinsch
  1970, "Singular value decomposition and least squares solutions". Golub and Van Loan 2013, section 8.6.
- mk_band.h: Golub and Van Loan 2013, section 4.3 (banded systems).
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
- mk_quad.h: Piessens, de Doncker-Kapenga, Überhuber and Kahaner 1983, "QUADPACK: a subroutine package for automatic
  integration" (the Gauss-Kronrod 7-15 constants). Radon 1948, "Zur mechanischen Kubatur" (7-point triangle rule).
  Keast 1986, "Moderate-degree tetrahedral quadrature formulas".
- mk_ode.h: Dormand and Prince 1980, "A family of embedded Runge-Kutta formulae". Shampine and Reichelt 1997, "The
  MATLAB ODE suite" (ode23s). Hairer and Wanner 1996, "Solving Ordinary Differential Equations II" (the Robertson
  reference in the tests).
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
- mk_geom.h: Ericson 2005, "Real-Time Collision Detection", section 5.1.5 (closest point on a triangle). Woop, Benthin
  and Wald 2013, "Watertight ray/triangle intersection". Jeannerod, Louvet and Muller 2013, "Further analysis of Kahan's
  algorithm for the accurate computation of 2 x 2 determinants" (a*b - c*d). Möller and Trumbore 1997, "Fast, minimum
  storage ray-triangle intersection" (the strict edge test). Wald 2007, "On fast construction of SAH-based bounding
  volume hierarchies" (binned SAH). Van Oosterom and Strackee 1983, "The solid angle of a plane triangle" (winding
  number).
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
- mk_reg.h: Horn 1987, "Closed-form solution of absolute orientation using unit quaternions". Kabsch 1976, "A solution
  for the best rotation to relate two sets of vectors". Umeyama 1991, "Least-squares estimation of transformation
  parameters between two point patterns". Besl and McKay 1992, "A method for registration of 3-D shapes". Chen and
  Medioni 1992, "Object modelling by registration of multiple range images" (point to plane). Chetverikov, Svirko,
  Stepanov and Krsek 2002, "The trimmed iterative closest point algorithm".
- mk_rate.h: Arrhenius 1889, "Über die Reaktionsgeschwindigkeit bei der Inversion von Rohrzucker durch Säuren". Andrade
  1930, "The viscosity of liquids". Williams, Landel and Ferry 1955, "The temperature dependence of relaxation mechanisms
  in amorphous polymers and other glass-forming liquids". Walther 1928, "The variation of viscosity with temperature";
  ASTM D341, "Viscosity-temperature equations and charts for liquid petroleum or hydrocarbon products".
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
- mk_red.h: Neumaier 1974 (each lane's sum, through mk_rng.h); Knuth 1969, "The Art of Computer Programming", vol. 2,
  section 4.2.2 (the two-sum of the merges); Chan, Golub and LeVeque 1983 (the pairwise merge of means and variances).

## Changes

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
