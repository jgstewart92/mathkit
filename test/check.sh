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
for spec in "vec 1 2 1097 1098" "ozaki 1010 1011 1012 1013 1014 1015 1016 1017 1018 1019 1020 1021" "minmax 380 381 382" "vcache 390 391 392 393" "rate 400 401 402 403 404 405 406 407 408" "fft 11 12 238 239 300 301 302 303 304 305 306 307 309 1057" "fftv 700 701 702 703 704 705 706 707 708 709 710 711 712 713 714 715 716 718 1057" "hhd 240 241 242 243 244 245 310 311 312 313 314 1064" "linalg 21 22 23 24 25 26 27 840 841 842 843 844 1069 1004 1006" "rng 31 32 33 34 1120" "opt 41 42 43 44 45 446 447 448 1040 1072 1073 1150" "ode 51 52 53 54 55 449 450 451 452 453 1070 1071 1148 1149" "stats 61 62 63 64 65 1095 1108 1109 1110 1111 1112 1113 1114 1115 1116 1117 1118 1119" "interp 71 72 1065 1066" "vpflow 131 132 1099" "snet 121 122 123 124 125 1166 1167" "sdf 141 142 143 144 145 207 208 931 932 933 934 935 936 1002 1087 1163 1164 1165" "sparse 101 102 103 104 105 106 1090 1091 1092 1168 1169 1170 1173" "quad 111 112 113 114 1077 1078 1005 1151 1152" "spec 81 82 83 84 1093 1094" "geom 91 92 93 94 95 206 214 991 1060 1061 1062 1007 1008 1124" "sepvol 151 152 153 154 155 156 157 158 159 191 192 193 194 195 212 213 215 216 217 218 219 220 221 340 341 342 343 344 345 346 347 348 1161 1162 1172" "dec 161 162 163 164 165 201 320 321 454" "ovl 171 172 173 371 1074 1009" "graft 181 182 202 203 204 205 209 210 360 361 362 363 364 365 366 367 368 369 373 1063 1125 1126 1129 1130 2550 2551 2552 2553 2554 2555 2556 2557 2558 2559 2560 2561 2562 2563 2564 2565 2566 2567 2568 2569" "refit 409 410 411 412 413 414 415 416 417 418 420 421 422 424 425 426 752 950 951 952 953 954 955 956 957 958 959 970 971 972 973 1080 1081 1082 1127 1128 2570 2571 2572 2573 2574 2575 2576 2577 2578 2579" "cut 427 428 429 430 431 432 433 434 435 436 437 438 439 440 441 442 443 444 445 1121 1122 1123 2600 2601 2602 2603 2604 2605 2606 2607 2608 2609 2610 2611 2612 2613 2614 2615 2616 2617 2618 2619 2620 2621 2622 2623 2624 2625 2626 2627 2628 2629 2887 2891" "par 211" "regr 222 223 224 225 226 227 228 229 230 231 232 233 234 235 236 237" "edt 455 456 457 458 459 460 461 462 463 464 469 620 621 1055" "red 465 466 1079 1003" "f32 467 468" "dct 470 471 472 473 474 475 476 477 478 479 622 1049 1050" "poisson 480 481 482 483 484 485 486 487 488 489 623 1075 1076" "jac 490 491 492 493 494 495 496 497 498 624 625 626" "krylov 500 501 502 503 504 505 506 507 508 509 518 519 522 523 525 526 527 528 681 1067 1068" "amg 510 511 512 513 514 515 516 517 524 529 680 751 1041 1042 1137 1138" "reg 530 531 532 533 534 535 536 537 538 539 540 541 542 543 544 545 546 547 548 549 740 1083" "root 550 551 552 553 554 555 556 557 1100 1101 1102 1103 1104 1105 1106 1107" "dist 558 559 560 561 562 563 564 565 566 567 568 569 748 749 1051" "corr 570 571 572 573 574 575 576 577 578 579 580 745 960 961 962 963 964 965 966 967 968 969 988 1045 1046 1047 1048" "rvar 581 582 583 584 585 586 587 588 589" "symeig 640 641 642 643 644 645 646 647 741 742 1096" "svd 650 651 652 653 654 655 656 657 743 744 1096 2660" "band 660 661 662 663 664" "bopt 590 591 592 593 594 595 596 597 598 599 600 601 602 603 604 605 606 607 608 609 610 611 612 613 614 746 747 750 1139 1140 1141" "path 800 801 802 803 804 805 806 807 808 809 810 811 812 813 814 815 816 817 818 819 860 861 862 863 864 865 866 867 868 869" "hull2 760 761 762 763 764 765 766 767 768 769 845" "geod 770 771 772 773 774 775 776 777 778 779 850 851 852 853 854 855 856 857 858 859 1058 1059" "dd 780 781 782 783 784 785 786 787 788 789 846" "smooth 790 791 792 793 794 795 796 797 798 799" "dsp 820 821 822 823 824 825 826 827 828 829 830 831 832 833 834 835 836 837 838 839 847 930 1052 1053 1054 1135 1136" "onset 2860 2861 2862 2863 2864 2865 2866 2867 2888" "bdf 870 871 872 873 874 875 876 877 878 879 880 881 882 883 884 885 886 887 888 889 980 981 982 983 984 985 989 1000 1001 1043 1044" "wind 890 891 892 893 894 895 896 897 898 899 992 993 994 995 996 998 1171" "ilu 900 901 902 903 904 905 906 907 908 909 986 987" "sobol 910 911 912 913 914 915 916 917 918 919" "hooks 1056 1084 1085 1086 1088 1089" "hexq 920 921 922 923 924 925 926 927 928 929 990 997" "zlin 2000 2001 2002 2003 2004 2005 2006 2007 2008 2009 2010 2011 2012 2013 2014 2015 2016 2017 2018 2019" "eig 2020 2021 2022 2023 2024 2025 2026 2027 2028 2029 2030 2031 2032 2033 2034 2035 2036 2037 2038 2039 2040 2041 2042 2043 2044 2045 2046 2047 2048 2049" "fdtd 2050 2051 2052 2053 2054 2055 2056 2057 2058 2059 2060 2061 2062 2063 2064 2065 2066 2067 2068 2069 2070 2071 2072 2073 2074 2075 2076 2077 2078 2079 2080 2081 2082 2083" "rgrid 2110 2111 2112 2113 2114 2115 2116 2117 2118 2119 2120 2121" "net 2150 2151 2152 2153 2154 2155 2156 2157 2158 2159 2160 2161 2162 2163 2164 2165" "touchstone 2166 2167 2168 2169 2170 2171 2172 2173 2174 2175 2176 2177 2178 2179" "tline 2180 2181 2182 2183 2184 2185 2186 2187 2188 2189 2190 2191 2192 2195 2196 2197 2199" "poly2_exact 2200 2201 2202 2203 2204 2220 2221" "poly2 2205 2206 2207 2208 2209 2210 2211 2212 2213 2214 2215 2216 2217 2218" "poly2_offset 2219 2222 2223 2224 2225 2226 2227 2228 2229 2230 2231 2232" "poly2_mesh 2233 2234 2235 2236 2237 2238 2239 2240 2241 2242 2243" "nf2ff 2250 2251 2252 2253 2254 2255 2256 2257 2258 2259 2260 2261 2262 2263 2264 2265 2266 2267 2268 2269 2270 2271 2272 2273 2274 2275" "vfit 2323 2324 2325 2326 2327 2328 2329" "vfit_fit 2280 2281 2282 2283 2284 2285 2286 2287 2288 2289 2290 2291 2292 2293 2294 2295" "vfit_model 2298 2299 2318 2319 2320 2321 2322" "vfit_passive 2300 2301 2302 2303 2304 2305 2306 2307 2308 2309 2310 2311 2312 2313 2314 2315 2316 2317 2661" "mom 2330 2331 2332 2333 2334 2335 2336 2337 2338 2339 2340 2341 2342 2343 2344 2345 2346 2347 2348 2349 2350 2351 2352 2353 2354" "mie 2380 2381 2382 2383 2384 2385 2386 2387 2388 2389 2390 2391 2392" "fdtd_disp 2400 2401 2402 2403 2404 2405 2406 2407 2408 2409 2410 2419 2420 2421 2422 2423 2425 2426 2427 2428 2429 2430 2431 2432 2433 2434 2435 2436 2437 2443 2444 2445 2446 2447 2448" "mom_layer 2491 2492 2493 2494 2495 2496 2497 2498 2499 2503 2504 2505 2506 2509 2510 2511 2512 2513 2514 2699" "mom_layer_line 2475 2476 2477 2478 2479 2480 2481 2482 2483 2484 2485" "mom_layer_mode 2450 2451 2452 2453 2454 2455 2456 2457 2458 2459 2460 2461 2462 2463 2464 2465 2466" "mom_layer_port 2500 2501 2502 2507 2508" "lod" "grav 2630 2631 2632 2633 2634 2635 2636 2637 2638 2639 2640 2641 2642 2643 2644 2645 2646 2647 2648 2649 2650 2651 2652 2653 2654 2655 2656 2657 2658 2659" "fdtd_auto 3025 3026 3027 3029 3030 3031 3032 3033 3038 3040 3041 3042 3043 3044 3047 3048" "fdtd_auto_boundary 3028 3039" "fdtd_auto_cavity" "fdtd_auto_geom 3000 3001 3002 3003 3004 3005 3006 3007 3008 3009 3010 3011 3012 3013 3014 3015 3016 3017 3018 3019" "fdtd_auto_line" "fdtd_auto_patch" "fdtd_auto_time 3034 3035 3036 3037 3045 3046" "geom_segment 2662 2663 2664 2665 2666 2667 2668 2669 2670 2671 2672 2673 2674 2675 2676 2677 2678 2679 2680 2681 2830" "geom_refit 2682 2683 2684 2685 2686 2687 2688 2689 2690 2691 2692 2693 2694 2695 2696 2697 2698" "fem 2700 2701 2702 2703 2704 2705 2706 2707 2708 2709 2710 2711 2712 2713 2714 2715 2716 2717 2718 2719 2720 2721 2722 2723 2868" "sbdf 2724 2725 2726 2727 2728 2729 2730 2731 2732 2733 2734 2735 2736 2737 2738 2739" "etdrk4 2740 2741 2742 2743 2744 2745 2746 2747 2748 2749 2750 2751 2752 2753 2754 2755 2756 2757 2758 2759" "speig 2760 2761 2762 2763 2764 2765 2766 2767 2768 2769 2770 2771 2772 2773 2774 2775 2776 2777 2778 2779" "turing 2780 2781 2782 2783 2784 2785 2786 2787 2788 2789 2790 2791 2792 2793 2794 2795 2796 2797 2798 2799" "mqs 2869 2870 2871 2872 2873 2874 2875 2876 2877 2878 2879 2880 2881 2882 2883 2884 2885 2886 2889 2890 2892 2893 2894 2895 2896 2897 2898" "fdtd_rows 3100 3101 3102 3103 3104 3105 3106 3107 3108 3109 3110 3111 3112 3113 3114 3115 3116 3117 3118 3119" "mna 3120 3121 3122 3123 3124 3125 3126 3127 3128 3129 3130 3131 3132 3133 3134 3135 3136 3137 3138 3139 3140 3141 3142 3143 3144 3145 3146 3147 3148 3149 3220 3221 3222 3223 3224 3320 3321 3322 3323 3324" "sens 3150 3151 3152 3153 3154 3155 3156 3157 3158 3159 3160 3161 3162 3163 3164 3165 3166 3167 3168 3169 3227" "conv 3170 3171 3172 3173 3174 3175 3176 3177 3178 3179 3225" "change 3180 3181 3182 3183 3184 3185 3186 3187" "change_batch 3188 3189 3190 3191 3192 3193 3226" "change_sensor 3194 3195 3196 3197 3198 3199" "trace 3200 3201 3202 3203 3204 3205 3206 3207 3208 3300"; do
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
# Exercise a real-header executable with a working directory outside the source root.
if (cd "$B" && ./t_vec_0 >vec-docs.out 2>vec-docs.err) &&
   [ ! -s "$B/vec-docs.err" ] && [ "$(grep -c '^PASS  Changes lists version ' "$B/vec-docs.out")" = 5 ]; then
    say_ t_vec "Changes from build directory" PASS
else
    bad_ t_vec "Changes from build directory" "expected five Changes entries"
fi
# test/docs.sh: README's version and planted-fault count against the headers
sh test/docs.sh; wrong=$((wrong + $?))
if CC="$CC" CFLAGS="$CFLAGS" sh test/grav_generated.sh; then
    printf '%-20s %-28s PASS\n' 'mk_grav.h' 'generated fast forms'
else
    printf '%-20s %-28s WRONG\n' 'mk_grav.h' 'generated fast forms'
    wrong=$((wrong + 1))
fi
echo "wrong: $wrong, skipped: $skipped"
exit "$(clamp "$wrong")"
