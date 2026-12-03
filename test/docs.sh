#!/bin/sh
# With a check name, return its status for the corresponding module test.
# Without arguments, report all documentation checks from the kit root.
documented() {
    case "$1" in
    thomas)
        sed -n '/^## Known limits$/,/^## /p' README.md | grep -Eq '^- .*`mk_tridiag_lu`.*2\^-52' ;;
    winding) grep -Fq 'scales its vertex-to-point vectors by a power of two' README.md ;;
    changes-*) grep -Fxq "${1#changes-}:" README.md ;;
    gmres)
        grep -Fq 'b and x must be disjoint' include/mk_krylov.h &&
        grep -Fq 'GMRES requires disjoint `b` and `x` arrays' README.md ;;
    dsp-readme|dsp-header)
        file=README.md
        [ "$1" = dsp-header ] && file=include/mk_dsp.h
        grep -Fq '0.45 fs < f < 0.4995 fs' "$file" && grep -Fq 'larger of 1e-11' "$file" ;;
    implementations) grep -Fq 'The headers contain the implementations.' README.md ;;
    version)
        v=$(sed -n 's/^#define MK_VERSION "\([^"]*\)"/\1/p' include/mk_version.h)
        [ -n "$v" ] && grep -Fq "This is version $v (" README.md ;;
    faults)
        n=$(grep -Eho 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_*.h | sed 's/.*[!=]=[[:space:]]*//' | sort -nu | wc -l)
        grep -Fq "The headers hold $n test-only faults" README.md ;;
    listed) # every planted fault is a word of check.sh's lists, but for the two it names as not caught
        for n in $(grep -Eho 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_*.h | sed 's/.*[!=]=[[:space:]]*//' | sort -nu); do
            case $n in 372|423) continue ;; esac
            grep -qw "$n" test/check.sh || return 1
        done ;;
    fdtd-rows) awk -f test/gen_fdtd_rows.awk include/mk_fdtd.h | cmp -s - include/mk_fdtd.h ;;
    *) return 2 ;;
    esac
}
if [ "$#" -eq 1 ]; then documented "$1"; exit $?; fi
[ "$#" -eq 0 ] || exit 2
wrong=0
row() {
    if documented "$1"; then printf '%-20s %-28s PASS\n' docs "$2"
    else printf '%-20s %-28s WRONG (%s)\n' docs "$2" "$3"; wrong=$((wrong + 1)); fi
}
row thomas "Thomas pivot threshold" "missing in README Known limits"
row winding "winding number scale" "missing solid-angle scaling rule"
row version "README's version" "README and version header disagree"
for release in 1.20.3 1.20.6 1.20.7 1.20.8 1.20.9; do
    row "changes-$release" "Changes for $release" "missing release entry"
done
row faults "README's fault count" "fault inventory and README disagree"
row listed "faults listed in check.sh" "a header's planted fault is in no list"
row fdtd-rows "generated FDTD row" "mk_fdtd.h's uniform row differs from the one test/gen_fdtd_rows.awk makes"
row gmres "GMRES array overlap" "missing array separation requirement"
row dsp-readme "near-Nyquist bound (README.md)" "missing tested band or tolerance"
row dsp-header "near-Nyquist bound (include/mk_dsp.h)" "missing tested band or tolerance"
row implementations "out-of-line geometry helpers" "missing header implementation description"
exit "$wrong"
