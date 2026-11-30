#!/bin/sh
# Each header compiles alone; each test passes on the real header (exit 0); each planted fault (-DMK_MUTATE=N) makes
# its test print a FAIL row (the rules: test/judge.sh). OMP=1 builds every test and every planted fault with -fopenmp
# as well. Either way the threads' own checks run: t_par built with -fopenmp (every threaded routine the same at 1, 2
# and 12 threads), its BITS lines equal to a build without OpenMP, and the planted faults that make an order follow the
# thread count, each of which must fail it. The mesh rows need an external closed-mesh checker: MESHCHECK when set,
# else meshcheck on PATH; with neither, each of them prints SKIP. RIBBON_RNG_H, when set, is the path of an independent
# xoshiro256** header for t_rng to compare with bit for bit; without it that row prints SKIP. Prints a line a check,
# then "wrong: N, skipped: M" (a skip is counted apart and is not a pass); exits with N, at most 100.
cd "$(dirname "$0")/.." || exit 2
B=build
mkdir -p "$B"
wrong=0 skipped=0
OPENMP=-fopenmp CFLAGS0=$CFLAGS
[ -n "${RIBBON_RNG_H:-}" ] && CFLAGS="$CFLAGS -DMK_RIBBON_RNG_H=\"$RIBBON_RNG_H\"" # one word, its quotes kept
[ "${OMP:-0}" = 1 ] && CFLAGS="$CFLAGS $OPENMP"
export OMP_WAIT_POLICY=passive # threads sleep at a barrier: spinning ones crawl on a loaded machine
# each header alone with -Wdouble-promotion too: a float met where a double is meant warns in a caller's build
for h in include/mk_*.h; do
	if printf '#include "%s"\nint main(void) { return 0; }\n' "$h" | $CC $CFLAGS -Wdouble-promotion -x c - -o "$B/alone" -lm 2> "$B/alone.err"; then
		printf '%-20s %-28s PASS\n' "$(basename "$h")" "compiles alone"
	else
		printf '%-20s %-28s WRONG\n' "$(basename "$h")" "compiles alone"; cat "$B/alone.err"; wrong=$((wrong + 1))
	fi
done
for h in include/mk_*.h; do # C11 as well: programs built as C11 include the headers
	if printf '#include "%s"\nint main(void) { return 0; }\n' "$h" | $CC $CFLAGS -Wdouble-promotion -std=c11 -x c - -o "$B/alone" -lm 2> "$B/alone.err"; then
		printf '%-20s %-28s PASS\n' "$(basename "$h")" "compiles alone, -std=c11"
	else
		printf '%-20s %-28s WRONG\n' "$(basename "$h")" "compiles alone, -std=c11"; cat "$B/alone.err"; wrong=$((wrong + 1))
	fi
done
if [ "${OMP:-0}" != 1 ]; then # the pragmas as well: each header alone with -fopenmp
	for h in include/mk_*.h; do
		if printf '#include "%s"\nint main(void) { return 0; }\n' "$h" | $CC $CFLAGS -Wdouble-promotion $OPENMP -x c - -o "$B/alone" -lm 2> "$B/alone.err"; then
			printf '%-20s %-28s PASS\n' "$(basename "$h")" "compiles alone, -fopenmp"
		else
			printf '%-20s %-28s WRONG\n' "$(basename "$h")" "compiles alone, -fopenmp"; cat "$B/alone.err"; wrong=$((wrong + 1))
		fi
	done
fi
CRASHES="" # planted faults caught by a crash rather than a FAIL row, as fault:signal (none)
. test/judge.sh
for spec in "vec 1 2 1097 1098" "ozaki 1010 1011 1012 1013 1014 1015 1016 1017 1018 1019 1020 1021" "minmax 380 381 382" "vcache 390 391 392 393" "rate 400 401 402 403 404 405 406 407 408" "fft 11 12 238 239 300 301 302 303 304 305 306 307 309 1057" "fftv 700 701 702 703 704 705 706 707 708 709 710 711 712 713 714 715 716 718 1057" "hhd 240 241 242 243 244 245 310 311 312 313 314 1064" "linalg 21 22 23 24 25 26 27 840 841 842 843 844 1069 1004 1006" "rng 31 32 33 34 1120" "opt 41 42 43 44 45 446 447 448 1040 1072 1073 1150" "ode 51 52 53 54 55 449 450 451 452 453 1070 1071 1148 1149" "stats 61 62 63 64 65 1095 1108 1109 1110 1111 1112 1113 1114 1115 1116 1117 1118 1119" "interp 71 72 1065 1066" "vpflow 131 132 1099" "snet 121 122 123 124 125 1166 1167" "sdf 141 142 143 144 145 207 208 931 932 933 934 935 936 1002 1087 1163 1164 1165" "sparse 101 102 103 104 105 106 1090 1091 1092 1168 1169 1170 1173" "quad 111 112 113 114 1077 1078 1005 1151 1152" "spec 81 82 83 84 1093 1094" "geom 91 92 93 94 95 206 214 991 1060 1061 1062 1007 1008 1124" "sepvol 151 152 153 154 155 156 157 158 159 191 192 193 194 195 212 213 215 216 217 218 219 220 221 340 341 342 343 344 345 346 347 348 1161 1162 1172" "dec 161 162 163 164 165 201 320 321 454" "ovl 171 172 173 371 1074 1009" "graft 181 182 202 203 204 205 209 210 360 361 362 363 364 365 366 367 368 369 373 1063 1125 1126 1129 1130" "refit 409 410 411 412 413 414 415 416 417 418 420 421 422 424 425 426 752 950 951 952 953 954 955 956 957 958 959 970 971 972 973 1080 1081 1082 1127 1128" "cut 427 428 429 430 431 432 433 434 435 436 437 438 439 440 441 442 443 444 445 1121 1122 1123" "par 211" "regr 222 223 224 225 226 227 228 229 230 231 232 233 234 235 236 237" "edt 455 456 457 458 459 460 461 462 463 464 469 620 621 1055" "red 465 466 1079 1003" "f32 467 468" "dct 470 471 472 473 474 475 476 477 478 479 622 1049 1050" "poisson 480 481 482 483 484 485 486 487 488 489 623 1075 1076" "jac 490 491 492 493 494 495 496 497 498 624 625 626" "krylov 500 501 502 503 504 505 506 507 508 509 518 519 522 523 525 526 527 528 681 1067 1068" "amg 510 511 512 513 514 515 516 517 524 529 680 751 1041 1042 1137 1138" "reg 530 531 532 533 534 535 536 537 538 539 540 541 542 543 544 545 546 547 548 549 740 1083" "root 550 551 552 553 554 555 556 557 1100 1101 1102 1103 1104 1105 1106 1107" "dist 558 559 560 561 562 563 564 565 566 567 568 569 748 749 1051" "corr 570 571 572 573 574 575 576 577 578 579 580 745 960 961 962 963 964 965 966 967 968 969 988 1045 1046 1047 1048" "rvar 581 582 583 584 585 586 587 588 589" "symeig 640 641 642 643 644 645 646 647 741 742 1096" "svd 650 651 652 653 654 655 656 657 743 744 1096" "band 660 661 662 663 664" "bopt 590 591 592 593 594 595 596 597 598 599 600 601 602 603 604 605 606 607 608 609 610 611 612 613 614 746 747 750 1139 1140 1141" "path 800 801 802 803 804 805 806 807 808 809 810 811 812 813 814 815 816 817 818 819 860 861 862 863 864 865 866 867 868 869" "hull2 760 761 762 763 764 765 766 767 768 769 845" "geod 770 771 772 773 774 775 776 777 778 779 850 851 852 853 854 855 856 857 858 859 1058 1059" "dd 780 781 782 783 784 785 786 787 788 789 846" "smooth 790 791 792 793 794 795 796 797 798 799" "dsp 820 821 822 823 824 825 826 827 828 829 830 831 832 833 834 835 836 837 838 839 847 930 1052 1053 1054 1135 1136" "bdf 870 871 872 873 874 875 876 877 878 879 880 881 882 883 884 885 886 887 888 889 980 981 982 983 984 985 989 1000 1001 1043 1044" "wind 890 891 892 893 894 895 896 897 898 899 992 993 994 995 996 998 1171" "ilu 900 901 902 903 904 905 906 907 908 909 986 987" "sobol 910 911 912 913 914 915 916 917 918 919" "hooks 1056 1084 1085 1086 1088 1089" "hexq 920 921 922 923 924 925 926 927 928 929 990 997"; do
	set -- $spec
	t=$1; shift
	run "$t" 0
	for m in "$@"; do run "$t" "$m"; done
done
# mk_fftv's other forms: t_fftv (four values a vector above) built with two and one a vector, as plain C, and for this
# machine's own vectors (-march=native); each passes and prints the BITS lines (a hash of each length's result) of the
# run above
fftvbits() { # name, flags, and "differ" for a planted fault the comparison must catch
	exe="$B/t_fftv_$1"; fresh "$exe"
	if ! $CC $CFLAGS $2 test/t_fftv.c -o "$exe" -lm 2> "$exe.err"; then bad_ "t_fftv $1" "same bits as 4 a vector" "build"; cat "$exe.err"; return; fi
	runexe "$exe"
	if [ "$ended" != ok ] || [ "$fails" -ne 0 ]; then bad_ "t_fftv $1" "same bits as 4 a vector" "$ended, $fails rows fail"; return; fi
	grep '^BITS' "$exe.out" > "$B/fftvbits.$1"; grep '^BITS' "$B/t_fftv_0.out" > "$B/fftvbits.4"
	nb=$(wc -l < "$B/fftvbits.4")
	if [ "$nb" -ne 25 ]; then bad_ "t_fftv $1" "same bits as 4 a vector" "$nb lines, the test prints 25"
	elif cmp -s "$B/fftvbits.4" "$B/fftvbits.$1"; then
		if [ "${3:-}" = differ ]; then bad_ "t_fftv $1" "planted fault, bits differ" "not caught: the same bits"
		else say_ "t_fftv $1" "same bits as 4 a vector" "PASS ($passes rows, $nb lengths)"; fi
	elif [ "${3:-}" = differ ]; then say_ "t_fftv $1" "planted fault, bits differ" "PASS (caught: $(diff "$B/fftvbits.4" "$B/fftvbits.$1" | grep -c '^>') of $nb lengths differ)"
	else bad_ "t_fftv $1" "same bits as 4 a vector" "they differ"; diff "$B/fftvbits.4" "$B/fftvbits.$1"; fi
}
fftvbits k2 -DMK_FFTV_K=2
fftvbits k1 -DMK_FFTV_K=1
fftvbits plain -DMK_FFTV_PLAIN
fftvbits native "-march=native -DT_FFTV_NATIVE"
fftvbits plain717 "-DMK_FFTV_PLAIN -DMK_MUTATE=717" differ # plain C's sums in another order: within the bounds, other bits
# the threads: t_par built with -fopenmp; its BITS lines (a hash of every threaded routine's result) equal to those of a
# build without OpenMP; then the planted faults that make an order follow the thread count, each to be caught
runo 0
bits 26
for m in 96 97 98 107 108 146 147 148 310 464 520 521; do runo $m; done
# t_refit built with -fopenmp: the same bytes at 1, 2 and 12 threads, and the planted fault that joins its tiles in an
# order that follows the thread count, to be caught
runr() { exe="$B/t_refit_omp_$1"; build_run refit "$1" "t_refit -fopenmp" "$OPENMP"; } # mutant (0 = none)
runr 0
runr 419
# The OBJ files t_snet, t_sepvol, t_dec, t_graft, t_refit and t_cut write, through the external closed-mesh checker (closed, manifold,
# oriented, Euler characteristic and genus, winding, crossings). The second line of its -t output: field 8 the Euler
# characteristic, 9 the genus, 19 positive for an outward surface, the last the verdict
if [ -n "${MESHCHECK:-}" ]; then MC=$MESHCHECK; else MC=$(command -v meshcheck) || MC=; fi
mcrows() { # the group's name, a prefix for its row names, the folder written, the tests that write it, then the rows
	# as "file chi genus verdict"
	g=$1 p=$2 d=$B/$3 ts=$4; shift 4
	mkdir -p "$d" && rm -f "$d"/*.obj
	if [ -z "$MC" ]; then
		for spec; do
			printf '%-20s %-28s SKIP (no meshcheck: set MESHCHECK or put it on PATH)\n' "meshcheck" "$p${spec%% *}"; skipped=$((skipped + 1))
		done
		return
	fi
	if [ ! -x "$MC" ]; then printf '%-20s %-28s WRONG (no %s)\n' "meshcheck" "$g" "$MC"; wrong=$((wrong + 1)); return; fi
	for t in $ts; do
		if ! "$B/t_${t}_0" "$d" > /dev/null; then printf '%-20s %-28s WRONG (t_%s did not write them)\n' "meshcheck" "$g" "$t"; wrong=$((wrong + 1)); return; fi
	done
	for spec; do
		set -- $spec
		got=$("$MC" -t "$d/$1.obj" | awk -F'\t' 'NR == 2 { print $8, $9, ($19 > 0 ? "out" : "in"), $NF }')
		if [ "$got" = "$2 $3 out $4" ]; then printf '%-20s %-28s PASS (chi %s, genus %s, outward, %s)\n' "meshcheck" "$p$1" "$2" "$3" "$4"
		else printf '%-20s %-28s WRONG (read: %s; want chi %s genus %s out %s)\n' "meshcheck" "$p$1" "$got" "$2" "$3" "$4"; wrong=$((wrong + 1)); fi
	done
}
# mk_snet's surfaces; the two voxels that share only an edge must read FAULT (the negative control)
mcrows "snet surfaces" "" snetobj snet "ball_raw 2 0 clean" "ball_relaxed 2 0 clean" "ball_iso 2 0 clean" "half1 2 0 clean" \
	"half2 2 0 clean" "torus 0 1 clean" "diagonal 3 -1 FAULT"
# mk_sepvol's results: each separated pair clean (no crossing faces, winding 1 just inside and 0 just outside every
# face); the pairs before separation must read FAULT (the negative controls)
mcrows "sepvol results" "sepvol " sepvolobj sepvol "twoball 4 0 clean" "pair 4 0 clean" "cubes 4 0 clean" "three 6 0 clean" \
	"crumpled 4 0 clean" "coarse 4 0 clean" "plate 4 0 clean" "cubes_before 4 0 FAULT" "crumpled_before 4 0 FAULT" \
	"coarse_before 4 0 FAULT" "plate_before 4 0 FAULT"
# mk_decimate's and the graft's results (the hollow ball: two shells, the inner one inward)
mcrows "dec and graft results" "" decobj "dec graft" "dec_sphere 2 0 clean" "dec_torus 0 1 clean" "dec_hollow 4 0 clean" \
	"mtet_sphere 2 0 clean" "mtet_torus 0 1 clean" "graft 2 0 clean"
# mk_refit's results: a ball cut clear of another, an open sheet's shell, a thin slab, two overlapping balls as one, a
# ball cut in two by an open sheet
mcrows "refit results" "" refitobj refit "refit_ball 2 0 clean" "refit_sheet 2 0 clean" "refit_slab 2 0 clean" \
	"refit_union 2 0 clean" "refit_slot 4 0 clean"
# mk_cut's pieces: a U tube's two middle pieces (two caps each), a ball's half, a torus's two halves; the half with its
# + side cap not reversed must read FAULT (the negative control)
mcrows "cut results" "" cutobj cut "cut_u1 2 0 clean" "cut_u2 2 0 clean" "cut_ball0 2 0 clean" "cut_torus0 2 0 clean" \
	"cut_torus1 2 0 clean" "cut_flip 2 -1 FAULT"
# test/negctl.sh: the negative controls of the rows no planted fault in the headers reaches, each to fail on its
# known-bad input; test/drvctl.sh: the verdicts of test/judge.sh itself, each on a known-bad input
CC="$CC" CFLAGS="$CFLAGS0" sh test/negctl.sh; wrong=$((wrong + $?))
CC="$CC" CFLAGS="$CFLAGS0" sh test/drvctl.sh; wrong=$((wrong + $?))
# test/docs.sh: README's version and planted-fault count against the headers
sh test/docs.sh; wrong=$((wrong + $?))
echo "wrong: $wrong, skipped: $skipped"
exit "$(clamp "$wrong")"
