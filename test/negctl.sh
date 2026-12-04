#!/bin/sh
# Negative controls for the rows that no planted fault in the headers reaches: each must FAIL on its known-bad input.
# Each that changes a file runs in a copy of the tree under build/neg (the tests include ../include, so a changed header
# needs its own tree); a copy that fails is told as such, not as a miss. Prints one line a control and exits with the
# count not caught. check.sh runs it; CC and CFLAGS as there
# (without -fopenmp). An argument runs that control alone (test/drvctl.sh does).
cd "$(dirname "$0")/.." || exit 2
S=$PWD W=$PWD/build/neg CC=${CC:-gcc} F=${CFLAGS:--std=c23 -O2 -ffp-contract=off -Wall -Wextra -Wpedantic -Werror} only=${1:-}
export OMP_WAIT_POLICY=passive
rm -rf "$W" && mkdir -p "$W" || exit 2
bad=0
want() { [ -z "$only" ] || [ "$only" = "$1" ]; }
tree() { mkdir -p "$W/$1" && cp -r "$S/include" "$S/test" "$W/$1/" || { nocopy=1; return 1; }; }
say() { # name, 1 if the known-bad input was caught
	if [ "${nocopy:-0}" = 1 ]; then printf '%-20s %-28s WRONG (not run: the copy of the tree failed)\n' "negative control" "$3"; bad=$((bad + 1)); nocopy=0
	elif [ "$2" = 1 ]; then printf '%-20s %-28s PASS (fails on: %s)\n' "negative control" "$3" "$1"
	else printf '%-20s %-28s WRONG (not caught: %s)\n' "negative control" "$3" "$1"; bad=$((bad + 1)); fi
}
row() { grep -q "^FAIL.*$2" "$1" 2> /dev/null && echo 1 || echo 0; }
# 1. t_vec's version row against an mk_version.h that names another version (1.4.0)
if want 1; then
	tree v && printf '#ifndef MK_VERSION_H\n#define MK_VERSION_H\n#define MK_VERSION "1.4.0"\n#define MK_VERSION_MAJOR 1\n#define MK_VERSION_MINOR 4\n#define MK_VERSION_PATCH 0\n#endif\n' > "$W/v/include/mk_version.h" &&
		$CC $F "$W/v/test/t_vec.c" -o "$W/v/t" -lm && "$W/v/t" > "$W/v.out"
	say "an mk_version.h of another version" "$(row "$W/v.out" "mathkit version")" "t_vec version"
fi
# 2. t_par's row of CG's block sums against one serial sum, with a block longer than any vector (one block gives the
# serial sum's bits, which the row must catch)
if want 2; then
	tree b && sed -i 's/enum { MK_PAR_BLK = 4096, MK_PAR_NBLK = 256 };/enum { MK_PAR_BLK = 1 << 30, MK_PAR_NBLK = 256 };/' "$W/b/include/mk_par.h" &&
		grep -q '1 << 30' "$W/b/include/mk_par.h" && $CC $F "$W/b/test/t_par.c" -o "$W/b/t" -lm && "$W/b/t" > "$W/b.out"
	say "one block (the serial sum)" "$(row "$W/b.out" "block sums against one serial sum")" "t_par block sums"
fi
# 3. the sdf cases' reach: the sphere closed (no odd row) and the box flush with the nodes (no near node)
if want 3; then
	tree r && sed -i 's/box(&bx, (10 + 1e-5) \* 0.05)/box(\&bx, 10 * 0.05)/; s/sphere(&open, 48, 24, 0.97)/sphere(\&open, 48, 24, 2)/' "$W/r/test/t_par.c" &&
		grep -q 'sphere(&open, 48, 24, 2)' "$W/r/test/t_par.c" && $CC $F "$W/r/test/t_par.c" -o "$W/r/t" -lm && "$W/r/t" > "$W/r.out"
	say "closed sphere, flush box" "$(row "$W/r.out" "the sdf cases reach what they test")" "t_par sdf reach"
fi
# 4. check.sh's BITS comparison: a build without OpenMP whose bits differ (planted fault 97 drops a point there too)
# against the OpenMP build. Caught only when both built and ran, printed as many lines, and the lines differ: a build
# that failed leaves no lines to compare. Nothing is changed in the tree, so it is built where it is
if want 4; then
	c4=0
	if mkdir -p "$W/p" && $CC $F -DMK_MUTATE=97 "$S/test/t_par.c" -o "$W/p/ts" -lm && $CC $F -fopenmp "$S/test/t_par.c" -o "$W/p/to" -lm; then
		"$W/p/ts" > "$W/ps.out" 2>&1; "$W/p/to" > "$W/po.out" 2>&1; ro=$?
		grep '^BITS' "$W/ps.out" > "$W/ps.bits"; grep '^BITS' "$W/po.out" > "$W/po.bits"
		if [ "$ro" -eq 0 ] && [ -s "$W/ps.bits" ] && [ "$(wc -l < "$W/ps.bits")" -eq "$(wc -l < "$W/po.bits")" ] && ! cmp -s "$W/ps.bits" "$W/po.bits"; then c4=1; fi
	fi
	say "97 in the build without OpenMP" "$c4" "t_par BITS comparison"
fi
# 5. the batch inside query against its single calls without OpenMP: planted fault 98 at one thread (the last point
# left out)
if want 5; then
	mkdir -p "$W/i" && $CC $F -DMK_MUTATE=98 "$S/test/t_par.c" -o "$W/i/t" -lm && "$W/i/t" > "$W/i.out"
	say "98 without OpenMP" "$(row "$W/i.out" "mk_bvh_inside_many: the single calls")" "t_par inside vs single"
fi
# 6. t_edt's row of a grid with no source keeping MK_EDT_FAR, against float breakpoints (planted fault 620, 1.14.0's
# form) with a far value too small to absorb the squared distances (1e10: a line's (q - v)^2 adds to it)
if want 6; then
	tree e && sed -i 's/#define MK_EDT_FAR 1e20f/#define MK_EDT_FAR 1e10f/' "$W/e/include/mk_edt.h" &&
		grep -q 'MK_EDT_FAR 1e10f' "$W/e/include/mk_edt.h" && $CC $F -DMK_MUTATE=620 "$W/e/test/t_edt.c" -o "$W/e/t" -lm && "$W/e/t" > "$W/e.out"
	say "float breakpoints with a far value of 1e10" "$(row "$W/e.out" "no source: a line of 65536 points")" "t_edt no source"
fi
# 7-10. t_edt's rows that no planted fault reaches, each against its header changed one way: 7 the signed form taking any
# step but NaN; 8 a negative side let through (two of them make a positive count); 9 the signed form's half step not
# scaled by h; 10 the one-line form reading the line where it writes it
edtneg() { # control number, sed expression, a string the change must leave, the row's text, what was done
	if want "$1"; then
		tree "e$1" && sed -i "$2" "$W/e$1/include/mk_edt.h" && grep -qF "$3" "$W/e$1/include/mk_edt.h" &&
			$CC $F "$W/e$1/test/t_edt.c" -o "$W/e$1/t" -lm && "$W/e$1/t" > "$W/e$1.out"
		say "$5" "$(row "$W/e$1.out" "$4")" "t_edt control $1"
	fi
}
edtneg 7 's/!(h > 0 \&\& isfinite(h))) return -1;/isnan(h)) return -1;/' 'isnan(h)) return -1;' "signed: a step of 0" "any step but NaN taken"
edtneg 8 's/if (nx < 0 || ny < 0 || nz < 0 || (double)nx \* ny \* nz > 4e18) return -1;/if ((double)nx * ny * nz > 4e18) return -1;/' 'if ((double)nx * ny * nz > 4e18) return -1;' "a negative side (or two)" "a negative side let through"
edtneg 9 's/(float)((sqrt((double)d) - half) \* h)/(float)(sqrt((double)d) * h - half)/' '(float)(sqrt((double)d) * h - half)' "signed: twice the step" "the half step not scaled"
edtneg 10 's/^    mk_edt_line_(g, d, n, v, z, NULL);/    mk_edt_line_(f, d, n, v, z, NULL);/' '    mk_edt_line_(f, d, n, v, z, NULL);' "the line in place gives the same bits" "the line read where it is written"
# 11-14. t_f32's rows that no planted fault reaches, against mk_f32.h changed one way: 11 mk_ftz_end giving nothing back;
# 12 FTZ off, DAZ alone; 13 no place for the mode taken; 14 a reciprocal's sign lost
f32neg() { # control number, sed expression, a string the change must leave, the row's text, what was done
	if want "$1"; then
		tree "f$1" && sed -i "$2" "$W/f$1/include/mk_f32.h" && grep -qF "$3" "$W/f$1/include/mk_f32.h" &&
			$CC $F "$W/f$1/test/t_f32.c" -o "$W/f$1/t" -lm && "$W/f$1/t" > "$W/f$1.out"
		say "$5" "$(row "$W/f$1.out" "$4")" "t_f32 control $1"
	fi
}
if [ "$(uname -m)" = x86_64 ]; then
	f32neg 11 's/^    _mm_setcsr((unsigned)saved);/    (void)saved;/' '    (void)saved;' "after mk_ftz_end the denormals are back" "mk_ftz_end a no-op"
	f32neg 12 's/_mm_setcsr(csr | 0x8040u);/_mm_setcsr(csr | 0x0040u);/' '_mm_setcsr(csr | 0x0040u);' "flushing: a denormal product becomes 0" "DAZ without FTZ"
fi
f32neg 13 's/if (!saved) return -1;/if (!saved) return 0;/' 'if (!saved) return 0;' "no place for the mode refused" "no place for the mode taken"
f32neg 14 's|inv\[i\] = (float)(1.0 / x\[i\]);|inv[i] = (float)(1.0 / __builtin_fabs(x[i]));|' 'inv[i] = (float)(1.0 / __builtin_fabs(x[i]));' "0 and -0 give +-INFINITY" "the sign lost"
# 15-17. t_red's rows that no planted fault reaches, against mk_red.h changed one way: 15 max and min swapped; 16 a lane's
# m2 left unupdated; 17 a NaN no longer winning an extremum
redneg() { # control number, sed expression, a string the change must leave, the row's text, what was done
	if want "$1"; then
		tree "r$1" && sed -i "$2" "$W/r$1/include/mk_red.h" && grep -qF "$3" "$W/r$1/include/mk_red.h" &&
			$CC $F "$W/r$1/test/t_red.c" -o "$W/r$1/t" -lm && "$W/r$1/t" > "$W/r$1.out"
		say "$5" "$(row "$W/r$1.out" "$4")" "t_red control $1"
	fi
}
redneg 15 's/return op == 1 ? mk_fmin(a, b) : mk_fmax(a, b);/return op == 1 ? mk_fmax(a, b) : mk_fmin(a, b);/' 'return op == 1 ? mk_fmax(a, b) : mk_fmin(a, b);' "max, min and maxabs the tree" "max and min swapped"
redneg 16 's/a->m2 += d \* (xv - a->mean);/a->m2 += 0.0;/' 'a->m2 += 0.0;' "mean and variance of 100,003 values" "m2 not updated"
redneg 17 's/    if (a != a || b != b) return a + b;/    (void)0;/' '    (void)0;' "a NaN gives NaN in the sum, max" "a NaN not winning"
# 18. the thread rows of t_poisson and t_dct (the same bytes at 1, 2 and 12 threads), built with -fopenmp, against copies
# whose runs of lines follow the thread count, each run one pair or line short when there is more than one
if want 18; then
	tree p && sed -i 's/const int nr = nl < MK_POIS_LANES_ ? (int)nl : MK_POIS_LANES_;/const int nr = MK_PAR_NTHREADS_();/; s|const size_t per = (nl + (size_t)nr - 1) / (size_t)nr;|const size_t per = nl / (size_t)nr - (nr > 1);|' "$W/p/include/mk_poisson.h" &&
		grep -q 'nl / (size_t)nr - (nr > 1)' "$W/p/include/mk_poisson.h" && $CC $F -fopenmp -DMK_MUTATE=0 "$W/p/test/t_poisson.c" -o "$W/p/t" -lm && "$W/p/t" > "$W/p.out"
	say "runs of lines by thread count" "$(row "$W/p.out" "the same bytes at 1, 2 and 12 threads")" "t_poisson threads"
	tree d && sed -i 's/const int nr = np < MK_DCT_LANES_ ? (int)np : MK_DCT_LANES_;/const int nr = MK_PAR_NTHREADS_();/; s|const size_t per = (np + (size_t)nr - 1) / (size_t)nr;|const size_t per = np / (size_t)nr - (nr > 1);|' "$W/d/include/mk_dct.h" &&
		grep -q 'np / (size_t)nr - (nr > 1)' "$W/d/include/mk_dct.h" && $CC $F -fopenmp -DMK_MUTATE=0 "$W/d/test/t_dct.c" -o "$W/d/t" -lm && "$W/d/t" > "$W/d.out"
	say "runs of pairs by thread count" "$(row "$W/d.out" "the same bytes at 1, 2 and 12 threads")" "t_dct threads"
fi
exit "$bad"
