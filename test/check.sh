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
for spec in "vec 1 2 1097 1098" "ozaki 1010 1011 1012 1013 1014 1015 1016 1017 1018 1019 1020 1021" "minmax 380 381 382" "vcache 390 391 392 393" "rate 400 401 402 403 404 405 406 407 408" "fft 11 12 238 239 300 301 302 303 304 305 306 307 309 1057" "fftv 700 701 702 703 704 705 706 707 708 709 710 711 712 713 714 715 716 718 1057" "hhd 240 241 242 243 244 245 310 311 312 313 314 1064" "linalg 21 22 23 24 25 26 27 840 841 842 843 844 1069 1004 1006" "rng 31 32 33 34 1120" "opt 41 42 43 44 45 446 447 448 1040 1072 1073 1150" "ode 51 52 53 54 55 449 450 451 452 453 1070 1071 1148 1149" "stats 61 62 63 64 65 1095 1108 1109 1110 1111 1112 1113 1114 1115 1116 1117 1118 1119" "interp 71 72 1065 1066" "vpflow 131 132 1099" "snet 121 122 123 124 125 1166 1167" "sdf 141 142 143 144 145 207 208 931 932 933 934 935 936 1002 1087 1163 1164 1165" "sparse 101 102 103 104 105 106 1090 1091 1092 1168 1169 1170 1173" "quad 111 112 113 114 1077 1078 1005 1151 1152" "spec 81 82 83 84 1093 1094" "geom 91 92 93 94 95 206 214 991 1060 1061 1062 1007 1008 1124" "sepvol 151 152 153 154 155 156 157 158 159 191 192 193 194 195 212 213 215 216 217 218 219 220 221 340 341 342 343 344 345 346 347 348 1161 1162 1172" "dec 161 162 163 164 165 201 320 321 454" "ovl 171 172 173 371 1074 1009" "graft 181 182 202 203 204 205 209 210 360 361 362 363 364 365 366 367 368 369 373 1063 1125 1126 1129 1130 2550 2551 2552 2553 2554 2555 2556 2557 2558 2559 2560 2561 2562 2563 2564 2565 2566 2567 2568 2569" "refit 409 410 411 412 413 414 415 416 417 418 420 421 422 424 425 426 752 950 951 952 953 954 955 956 957 958 959 970 971 972 973 1080 1081 1082 1127 1128 2570 2571 2572 2573 2574 2575 2576 2577 2578 2579 2831 2832 2833 2834 2835 2836 2837 2838 2839 2840 2841 2842 2843 2844 2845 2846 2848 2849 2850 2851 2852 2853 2854 3261 3340 3341 3342 3343 3344 3345 3346 3347 3348 3349" "cut 427 428 429 430 431 432 433 434 435 436 437 438 439 440 441 442 443 444 445 1121 1122 1123 2600 2601 2602 2603 2604 2605 2606 2607 2608 2609 2610 2611 2612 2613 2614 2615 2616 2617 2618 2619 2620 2621 2622 2623 2624 2625 2626 2627 2628 2629 2887 2891" "par 211" "regr 222 223 224 225 226 227 228 229 230 231 232 233 234 235 236 237" "edt 455 456 457 458 459 460 461 462 463 464 469 620 621 1055" "red 465 466 1079 1003" "f32 467 468" "dct 470 471 472 473 474 475 476 477 478 479 622 1049 1050" "poisson 480 481 482 483 484 485 486 487 488 489 623 1075 1076" "jac 490 491 492 493 494 495 496 497 498 624 625 626" "krylov 500 501 502 503 504 505 506 507 508 509 518 519 522 523 525 526 527 528 681 1067 1068" "amg 510 511 512 513 514 515 516 517 524 529 680 751 1041 1042 1137 1138" "reg 530 531 532 533 534 535 536 537 538 539 540 541 542 543 544 545 546 547 548 549 740 1083" "root 550 551 552 553 554 555 556 557 1100 1101 1102 1103 1104 1105 1106 1107" "dist 558 559 560 561 562 563 564 565 566 567 568 569 748 749 1051" "corr 570 571 572 573 574 575 576 577 578 579 580 745 960 961 962 963 964 965 966 967 968 969 988 1045 1046 1047 1048" "rvar 581 582 583 584 585 586 587 588 589" "symeig 640 641 642 643 644 645 646 647 741 742 1096" "svd 650 651 652 653 654 655 656 657 743 744 1096 2660" "band 660 661 662 663 664" "bopt 590 591 592 593 594 595 596 597 598 599 600 601 602 603 604 605 606 607 608 609 610 611 612 613 614 746 747 750 1139 1140 1141" "path 800 801 802 803 804 805 806 807 808 809 810 811 812 813 814 815 816 817 818 819 860 861 862 863 864 865 866 867 868 869" "hull2 760 761 762 763 764 765 766 767 768 769 845" "geod 770 771 772 773 774 775 776 777 778 779 850 851 852 853 854 855 856 857 858 859 1058 1059" "dd 780 781 782 783 784 785 786 787 788 789 846" "smooth 790 791 792 793 794 795 796 797 798 799" "dsp 820 821 822 823 824 825 826 827 828 829 830 831 832 833 834 835 836 837 838 839 847 930 1052 1053 1054 1135 1136" "onset 2860 2861 2862 2863 2864 2865 2866 2867 2888" "bdf 870 871 872 873 874 875 876 877 878 879 880 881 882 883 884 885 886 887 888 889 980 981 982 983 984 985 989 1000 1001 1043 1044" "wind 890 891 892 893 894 895 896 897 898 899 992 993 994 995 996 998 1171" "ilu 900 901 902 903 904 905 906 907 908 909 986 987" "sobol 910 911 912 913 914 915 916 917 918 919 3280 3281 3282 3283 3284 3285 3286 3287 3288 3289 3290 3291 3292 3293" "hooks 1056 1084 1085 1086 1088 1089" "hexq 920 921 922 923 924 925 926 927 928 929 990 997 3420 3421 3422 3423 3424 3425 3426 3427 3428" "zlin 2000 2001 2002 2003 2004 2005 2006 2007 2008 2009 2010 2011 2012 2013 2014 2015 2016 2017 2018 2019" "eig 2020 2021 2022 2023 2024 2025 2026 2027 2028 2029 2030 2031 2032 2033 2034 2035 2036 2037 2038 2039 2040 2041 2042 2043 2044 2045 2046 2047 2048 2049" "fdtd 2050 2051 2052 2053 2054 2055 2056 2057 2058 2059 2060 2061 2062 2063 2064 2065 2066 2067 2068 2069 2070 2071 2072 2073 2074 2075 2076 2077 2078 2079 2080 2081 2082 2083" "rgrid 2110 2111 2112 2113 2114 2115 2116 2117 2118 2119 2120 2121" "net 2150 2151 2152 2153 2154 2155 2156 2157 2158 2159 2160 2161 2162 2163 2164 2165" "touchstone 2166 2167 2168 2169 2170 2171 2172 2173 2174 2175 2176 2177 2178 2179" "tline 2180 2181 2182 2183 2184 2185 2186 2187 2188 2189 2190 2191 2192 2195 2196 2197 2199" "poly2_exact 2200 2201 2202 2203 2204 2220 2221" "poly2 2205 2206 2207 2208 2209 2210 2211 2212 2213 2214 2215 2216 2217 2218" "poly2_offset 2219 2222 2223 2224 2225 2226 2227 2228 2229 2230 2231 2232" "poly2_mesh 2233 2234 2235 2236 2237 2238 2239 2240 2241 2242 2243" "nf2ff 2250 2251 2252 2253 2254 2255 2256 2257 2258 2259 2260 2261 2262 2263 2264 2265 2266 2267 2268 2269 2270 2271 2272 2273 2274 2275" "vfit 2323 2324 2325 2326 2327 2328 2329" "vfit_fit 2280 2281 2282 2283 2284 2285 2286 2287 2288 2289 2290 2291 2292 2293 2294 2295" "vfit_model 2298 2299 2318 2319 2320 2321 2322" "vfit_passive 2300 2301 2302 2303 2304 2305 2306 2307 2308 2309 2310 2311 2312 2313 2314 2315 2316 2317 2661" "mom 2330 2331 2332 2333 2334 2335 2336 2337 2338 2339 2340 2341 2342 2343 2344 2345 2346 2347 2348 2349 2350 2351 2352 2353 2354" "mie 2380 2381 2382 2383 2384 2385 2386 2387 2388 2389 2390 2391 2392" "fdtd_disp 2400 2401 2402 2403 2404 2405 2406 2407 2408 2409 2410 2419 2420 2421 2422 2423 2425 2426 2427 2428 2429 2430 2431 2432 2433 2434 2435 2436 2437 2443 2444 2445 2446 2447 2448" "mom_layer 2491 2492 2493 2494 2495 2496 2497 2498 2499 2503 2504 2505 2506 2509 2510 2511 2512 2513 2514 2699" "mom_layer_line 2475 2476 2477 2478 2479 2480 2481 2482 2483 2484 2485" "mom_layer_mode 2450 2451 2452 2453 2454 2455 2456 2457 2458 2459 2460 2461 2462 2463 2464 2465 2466" "mom_layer_port 2500 2501 2502 2507 2508" "lod" "grav 2630 2631 2632 2633 2634 2635 2636 2637 2638 2639 2640 2641 2642 2643 2644 2645 2646 2647 2648 2649 2650 2651 2652 2653 2654 2655 2656 2657 2658 2659" "fdtd_auto 3025 3026 3027 3029 3030 3031 3032 3033 3038 3040 3041 3042 3043 3044 3047 3048" "fdtd_auto_boundary 3028 3039" "fdtd_auto_cavity" "fdtd_auto_geom 3000 3001 3002 3003 3004 3005 3006 3007 3008 3009 3010 3011 3012 3013 3014 3015 3016 3017 3018 3019 3075 3076 3077 3078" "fdtd_auto_line" "fdtd_auto_patch" "fdtd_auto_time 3034 3035 3036 3037 3045 3046 3060 3091" "fdtd_auto_solid 3049 3050 3053 3054 3055 3059 3068 3080 3081 3082 3083 3088 3089 3090" "fdtd_auto_size 3051 3052 3056 3057 3058 3061 3062 3063 3064 3065 3066 3067 3069 3070 3071 3072 3073 3074 3079 3084 3085 3086 3087 3260 3365" "geom_segment 2662 2663 2664 2665 2666 2667 2668 2669 2670 2671 2672 2673 2674 2675 2676 2677 2678 2679 2680 2681 2830" "geom_refit 2682 2683 2684 2685 2686 2687 2688 2689 2690 2691 2692 2693 2694 2695 2696 2697 2698" "fem 2700 2701 2702 2703 2704 2705 2706 2707 2708 2709 2710 2711 2712 2713 2714 2715 2716 2717 2718 2719 2720 2721 2722 2723 2868" "sbdf 2724 2725 2726 2727 2728 2729 2730 2731 2732 2733 2734 2735 2736 2737 2738 2739" "etdrk4 2740 2741 2742 2743 2744 2745 2746 2747 2748 2749 2750 2751 2752 2753 2754 2755 2756 2757 2758 2759" "speig 2760 2761 2762 2763 2764 2765 2766 2767 2768 2769 2770 2771 2772 2773 2774 2775 2776 2777 2778 2779" "turing 2780 2781 2782 2783 2784 2785 2786 2787 2788 2789 2790 2791 2792 2793 2794 2795 2796 2797 2798 2799" "mqs 2869 2870 2871 2872 2873 2874 2875 2876 2877 2878 2879 2880 2881 2882 2883 2884 2885 2886 2889 2890 2892 2893 2894 2895 2896 2897 2898" "fdtd_rows 3100 3101 3102 3103 3104 3105 3106 3107 3108 3109 3110 3111 3112 3113 3114 3115 3116 3117 3118 3119" "mna 3120 3121 3122 3123 3124 3125 3126 3127 3128 3129 3130 3131 3132 3133 3134 3135 3136 3137 3138 3139 3140 3141 3142 3143 3144 3145 3146 3147 3148 3149 3220 3221 3222 3223 3224 3320 3321 3322 3323 3324" "sens 3150 3151 3152 3153 3154 3155 3156 3157 3158 3159 3160 3161 3162 3163 3164 3165 3166 3167 3168 3169 3227" "conv 3170 3171 3172 3173 3174 3175 3176 3177 3178 3179 3225" "change 3180 3181 3182 3183 3184 3185 3186 3187" "change_batch 3188 3189 3190 3191 3192 3193 3226" "change_sensor 3194 3195 3196 3197 3198 3199" "trace 3200 3201 3202 3203 3204 3205 3206 3207 3208 3300" "xsec 3230 3231 3232 3233 3234 3235 3236 3237 3238 3239 3240 3241 3242 3243 3244 3245 3246 3247 3248 3249 3250 3251 3252 3253 3254 3255 3256 3257 3258 3259 3262 3263 3264 3360 3361 3362 3363" "fdtd_run 3400 3401 3402 3403 3404 3405 3406 3407 3408 3409 3410 3411 3412 4000" "mmeas_topology 3441 3442 3443" "mmeas_mass 3430 3431 3432 3433 3434 3435 3436 3437 3438 3439 3440" "mmeas_dev 3444 3445 3446 3447 3448 3449 3450 3451 3452 3453 3454 3455 3456 3457 3458 3459" "flat 3530 3531 3532 3533 3534 3535 3536 3537 3538 3539 3540 3541 3542 3543 3544 3545" "flat_topo 3546 3547 3548 3549 3550 3551 3552 3553 3554 3555 3556 3557 3558 3559" "lod_precision 3910 3911 3912 3913 3914 3915 3916 3917 3918 3919 3920 3921 3922 3923 3924 3925 3926 3927 3928 3929" "ubudget 3720 3721 3722 3723 3724 3725 3726 3727 3728 3729 3730 3731 3732 3733 3734 3735 3736 3737 3738 3739" "frame 3650 3651 3652 3653 3654 3655 3656 3657 3658 3659 3660 3661 3662 3663 3664 3665 3666 3667 3668 3669 3670 3671 3672 3673 3674 3675 3676 3677 3684 3685 3686 3687 3688 3689" "frame_examples 3678 3679 3680 3681 3682 3683" "ctrl 3740 3741 3742 3743 3744 3745 3746 3747 3748 3749" "ctrl_system 3750 3751 3752 3753 3754 3755 3756 3757 3758 3759 3760 3761" "ctrl_freq 3762 3763 3764 3765 3766 3767 3768 3769" "ctrl_est 3770 3771 3772 3773 3774 3775 3776 3777 3778 3779" "sigwave 3810 3811 3812 3813 3814 3815 3816 3817" "sigorder 3818 3819 3820 3821 3822 3823 3824 3825 3826" "sigstats 3827 3828 3829 3830 3831 3832 3833 3834 3835 3836 3837 3838 3839" "earth 3840 3841 3842 3843 3844 3845 3846" "utm 3847 3848 3849 3850 3851" "can 3852 3853 3854 3855 3856 3857 3858 3859" "fdtd_ring 3860 3861 3862 3863 3864 3865 3866 3867 3868 3869" "fdtd_cable 3870" "fdtd_ring_auto 3862" "fdtd_ring_sweep 3866 3869" "fdtd_metal 3870 3871 3872 3873 3874 3875 3876 3877 3878 3879" "fdtd_shield 3880 3881 3882 3883 3884 3885 3886 3887 3888 3889" "tline_kj 4001 4002 4003 4004 4005 4006 4007 4008" "net_twoline 4011 4012 4013 4014 4015 4016 4017 4018 4019 4020 4021 4022 4023 4024" "fdtd_port_width 4025 4026 4027 4028 4029 4030 4031 4032" "pack 3980 3981 3982 3983 3984 3988 3989" "pack_lz4 3930 3931 3932 3933 3934 3935 3936 3937" "pack_lzwrite 3938 3939 3985 3986 3987" "pack_entropy 3940 3941 3942 3943 3944" "pack_dict 3945 3946 3947 3948 3949" "pack_zstd 3950 3951 3952 3953 3954 3955 3956 3957 3958 3959" "pack_zentropy 3960 3961 3962 3963 3964 3965" "pack_zwrite 3970 3971 3972 3973 3974 3975 3976 3977 3978 3979" "raster2 3990 3991 3992 3993 3994 3995 3996 3997 3998 3999" "zlib 4061 4062 4063 4064 4065 4066 4067 4068 4069 4070 4071 4072 4073 4074 4075 4076 4077 4078 4079 4080" "sha 4081 4082 4083 4084 4085 4086 4087 4088 4089" "text 4091 4092 4093 4094 4095 4096 4097 4098 4099 4100"; do
	set -- $spec
	t=$1; shift
	run "$t" 0
	for m in "$@"; do run "$t" "$m"; done
done
mrepair_faults="3460 3461 3462 3463 3464 3465 3466 3467 3468 3469 3470 3471 3472 3473 3474 3475 3476 3477 3478 3479 3480 3481 3482 3483 3484 3485 3486 3487 3488 3490"
run mrepair 0
for m in $mrepair_faults; do run mrepair "$m"; done
remesh_faults="3500 3501 3502 3503 3504 3505 3506 3507 3508 3509 3510 3511 3512 3513 3514 3515"
run remesh 0
for m in $remesh_faults; do run remesh "$m"; done
if [ "${OMP:-0}" != 1 ]; then
    exe="$B/t_remesh_omp_0"
    build_run remesh 0 "t_remesh -fopenmp" "$OPENMP"
fi
nfp_faults="3560 3561 3562 3563 3564 3565 3566 3567 3568 3569 3570 3571 3572 3573 3574 3575 3576 3577 3578 3579"
run nfp 0
for m in $nfp_faults; do run nfp "$m"; done
locate_faults="3890 3891 3892 3893 3894 3895 3896 3897 3898 3899 3900 3901 3902 3903 3904 3905 3906 3907 3908 3909"
run locate 0
for m in $locate_faults; do run locate "$m"; done
fatigue_faults="3690 3691 3692 3693 3694 3695 3696 3697 3698 3699 3700 3701 3702 3703 3704 3705 3706 3707 3708 3709 3710 3711 3712 3713 3714 3715 3716 3717 3718 3719"
run fatigue 0
for m in $fatigue_faults; do run fatigue "$m"; done
flow_faults='3780 3781 3782 3783 3784 3785 3786 3787 3788 3789 3790 3791 3792 3793 3794 3795 3796 3797 3798 3799 3800 3801 3802 3803 3804 3805 3806 3807 3808 3809'
run flow 0
for m in $flow_faults; do run flow "$m"; done
FPACK_FAULTS="3620 3621 3622 3623 3624 3625 3626 3627 3628 3629 3630 3631 3632 3633 3634 3635 3636 3637 3638 3639 3640 3641 3642 3643 3644 3645 3646 3647 3648 3649"
for m in 0 $FPACK_FAULTS; do run fpack "$m"; done
run tet 0
tet_faults="3590 3591 3592 3593 3594 3595 3596 3597 3598 3599 3600 3601 3602 3603 3604 3605 3606 3607 3608 3609 3610 3611 3612 3613 3614 3615 3616 3617 3618 3619 4060"
for m in $tet_faults; do run tet "$m"; done
run vrd 0
vrd_faults="4041 4042 4043 4044 4045 4046 4047 4048 4049 4050 4051 4052 4053 4054 4055 4056 4057 4058 4059"
for m in $vrd_faults; do run vrd "$m"; done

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
mcrows "mesh repair results" "" repairobj mrepair "repair_good 0 1 clean" "repair_soup_before 192 -1 FAULT" "repair_torus 0 1 clean" \
    "repair_cleanup_before 3 -1 FAULT" "repair_cleanup 2 0 clean" "repair_flips 4 0 clean" \
    "repair_bowtie 4 0 clean" "repair_shared_edge_before 3 -1 FAULT" "repair_shared_edge 4 0 clean" \
    "repair_triangle 2 0 clean" "repair_two_holes_before 0 -1 FAULT" "repair_two_holes 2 0 clean" \
    "repair_concave_before 1 -1 FAULT" "repair_concave 2 0 clean" "repair_warped_before 1 -1 FAULT" \
    "repair_warped 2 0 clean" "repair_hollow_before 4 0 FAULT" "repair_hollow 4 0 clean" \
    "repair_boxes_before 6 0 FAULT" "repair_boxes 4 0 clean" "repair_coplanar_before 4 0 FAULT" \
    "repair_coplanar 2 0 clean" "repair_shared_face_before 4 0 FAULT" "repair_shared_face 2 0 clean" \
    "repair_edge_cross_before 4 0 FAULT" "repair_edge_cross 2 0 clean" "repair_tetra_union_before 4 0 FAULT" \
    "repair_tetra_union 2 0 clean" "repair_field_before 4 0 FAULT" "repair_field 2 0 clean" \
    "repair_fold_before 2 0 FAULT" "repair_fold 0 1 clean" "repair_soup_adjacent 4 0 clean" \
    "repair_soup_seam 4 0 clean" "repair_tangent_edge 4 0 clean"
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
if CC="$CC" CFLAGS="$CFLAGS" sh test/hexq_generated.sh; then
    printf '%-20s %-28s PASS\n' 'mk_hexq.h' 'generated rules'
else
    printf '%-20s %-28s WRONG\n' 'mk_hexq.h' 'generated rules'
    wrong=$((wrong + 1))
fi
# test/sobol_generated.sh: mk_sobol.h's direction numbers against the program that searches them, part of it run again
if CC="$CC" CFLAGS="$CFLAGS" sh test/sobol_generated.sh > "$B/sobol_generated.out" 2>&1; then
    printf '%-20s %-28s PASS\n' 'mk_sobol.h' 'generated direction numbers'
else
    printf '%-20s %-28s WRONG\n' 'mk_sobol.h' 'generated direction numbers'
    cat "$B/sobol_generated.out"
    wrong=$((wrong + 1))
fi
echo "wrong: $wrong, skipped: $skipped"
exit "$(clamp "$wrong")"
