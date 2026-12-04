#!/bin/sh
# mk_sobol.h's direction numbers against test/gen_sobol.c, from the kit root: the block is the one the generator writes
# from those numbers, its polynomials are the generator's, and part of the search, run again, gives the same numbers.
# --write STATE puts the table of a finished search (gen_sobol --search STATE) into the header.
set -eu
header=include/mk_sobol.h
case ${1:-} in
'') [ "$#" -eq 0 ] || exit 2 ;;
--write) [ "$#" -eq 2 ] || exit 2 ;;
*) exit 2 ;;
esac
mkdir -p build
if [ "$#" -eq 2 ]; then work=$(mktemp -d include/.sobol.XXXXXXXX); else work=$(mktemp -d build/sobol.XXXXXXXX); fi
trap 'rm -rf "$work"' EXIT
cp -p "$header" "$work/original"
${CC:-cc} ${CFLAGS:--std=c23 -O2 -ffp-contract=off} test/gen_sobol.c -o "$work/gen" -lm
"$work/gen" --block ${2:+"$2"} > "$work/block"
awk -v block="$work/block" '
    /^\/\* BEGIN generated direction numbers: test\/gen_sobol.c \*\/$/ {
        if (started++) exit 1
        while ((getline line < block) > 0) print line
        inside = 1
    }
    !inside { print }
    /^\/\* END generated direction numbers \*\/$/ { ended++; inside = 0 }
    END { if (started != 1 || ended != 1 || inside) exit 1 }
' "$work/original" > "$work/header"
cmp -s "$header" "$work/original" || { echo "sobol header changed during generation" >&2; exit 1; }
if [ "$#" -eq 2 ]; then
    if ! cmp -s "$header" "$work/header"; then
        cat "$work/header" > "$work/original"
        mv -f "$work/original" "$header"
    fi
else
    diff -u "$header" "$work/header"
    "$work/gen" --check
fi
