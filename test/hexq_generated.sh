#!/bin/sh
# Run from the kit root. --write updates the delimited block in the header.
set -eu
case ${1:-} in ''|--write) ;; *) exit 2 ;; esac
[ "$#" -le 1 ] || exit 2
header=include/mk_hexq.h
if [ "${1:-}" = --write ]; then
    work=$(mktemp -d include/.hexq.XXXXXXXX)
else
    mkdir -p build
    work=$(mktemp -d build/hexq.XXXXXXXX)
fi
trap 'rm -rf "$work"' EXIT
cp -p "$header" "$work/original"
${CC:-cc} ${CFLAGS:--std=c23 -O2 -ffp-contract=off} test/gen_hexq.c -o "$work/gen" -lm
"$work/gen" > "$work/block"
awk -v block="$work/block" '
    /^\/\* BEGIN generated hexahedron rules \*\/$/ {
        if (started++) exit 1
        while ((getline line < block) > 0) print line
        inside = 1
    }
    !inside { print }
    /^\/\* END generated hexahedron rules \*\/$/ { ended++; inside = 0 }
    END { if (started != 1 || ended != 1 || inside) exit 1 }
' "$work/original" > "$work/header"
cmp -s "$header" "$work/original" || { echo "hexahedron header changed during generation" >&2; exit 1; }
if [ "${1:-}" = --write ]; then
    if ! cmp -s "$header" "$work/header"; then
        cat "$work/header" > "$work/original"
        mv -f "$work/original" "$header"
    fi
else
    diff -u "$header" "$work/header"
fi
