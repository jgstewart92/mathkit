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
    tet-faults)
        ids=$(grep -Eo 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_tet.h |
            sed 's/.*[!=]=[[:space:]]*//' | sort -nu | paste -sd ' ' -)
        [ -n "$ids" ] && grep -Fxq "tet_faults=\"$ids\"" test/check.sh ;;
    vrd-faults)
        ids=$(grep -Eo 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_vrd.h |
            sed 's/.*[!=]=[[:space:]]*//' | sort -nu | paste -sd ' ' -)
        [ -n "$ids" ] && grep -Fxq "vrd_faults=\"$ids\"" test/check.sh ;;
    check-parses) bash -n test/check.sh && sh -n test/check.sh ;;
    listed) # every planted fault is a word of check.sh's lists, but for the two it names as not caught
        # The measures share one header and three test units. Count each fault once across those units.
        needed=$(grep -Eho 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_mmeas.h |
                 sed 's/.*[!=]=[[:space:]]*//' | sort -nu)
        assigned=$(tr '"' '\n' < test/check.sh |
                   awk '$1 ~ /^mmeas_(mass|dev|topology)$/ {for (i=2; i<=NF; ++i) print $i}' | sort -n)
        [ -n "$needed" ] && [ "$needed" = "$assigned" ] || return 1
        for n in $(grep -Eho 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_*.h | sed 's/.*[!=]=[[:space:]]*//' | sort -nu); do
            case $n in 372|423) continue ;; esac
            grep -qw "$n" test/check.sh || return 1
        done ;;
    mrepair)
        numbers=$(grep -Eo 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_mrepair.h |
            sed 's/.*[!=]=[[:space:]]*//' | sort -nu | paste -sd ' ' -)
        [ -n "$numbers" ] && grep -Fxq "mrepair_faults=\"$numbers\"" test/check.sh ;;
    remesh)
        numbers=$(grep -Eo 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_remesh.h |
            sed 's/.*[!=]=[[:space:]]*//' | sort -nu | paste -sd ' ' -)
        [ -n "$numbers" ] && grep -Fxq "remesh_faults=\"$numbers\"" test/check.sh ;;
    nfp)
        numbers=$(grep -Eo 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_nfp.h |
            sed 's/.*[!=]=[[:space:]]*//' | sort -nu | paste -sd ' ' -)
        [ -n "$numbers" ] && grep -Fxq "nfp_faults=\"$numbers\"" test/check.sh ;;
    field-faults)
        ids=$(grep -Eo 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_fpack.h |
              sed 's/.*[!=]=[[:space:]]*//' | sort -nu | paste -sd ' ' -)
        [ -n "$ids" ] && grep -Fxq "FPACK_FAULTS=\"$ids\"" test/check.sh ;;
    flat-faults)
        n=$(grep -Eho 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_flat.h include/mk_flat_topo.h | sed 's/.*[!=]=[[:space:]]*//' | sort -nu | wc -l)
        grep -Fq "The two flattening headers hold $n of these faults" README.md ;;
    lod-modes)
        for mode in EXACT32 QUANTIZED EXACT64; do
            grep -Fq "| \`MK_LOD_$mode\` |" LOD_FORMAT.md || return 1
        done
        grep -Fq 'MKLODP01' LOD_FORMAT.md && grep -Fq 'MKLODP02' LOD_FORMAT.md ;;
    locate-faults)
        ids=$(grep -Eo 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_locate.h |
            sed 's/.*[!=]=[[:space:]]*//' | sort -nu | paste -sd ' ' -)
        [ -n "$ids" ] && grep -Fxq "locate_faults=\"$ids\"" test/check.sh ;;
    fatigue-faults)
        ns=$(grep -Eo 'MK_MUTATE[[:space:]]*==[[:space:]]*[0-9]+' include/mk_fatigue.h |
             sed 's/.*==[[:space:]]*//' | sort -nu | paste -sd ' ' -)
        [ -n "$ns" ] && grep -Fxq "fatigue_faults=\"$ns\"" test/check.sh ;;
    frame-count)
        n=$(grep -Eho 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_frame.h | sed 's/.*[!=]=[[:space:]]*//' | sort -nu | wc -l)
        grep -Fq "The frame header contains $n planted faults." README.md ;;
    control-faults)
        n=$(grep -Eho 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_ctrl*.h | sed 's/.*[!=]=[[:space:]]*//' | sort -nu | wc -l)
        [ "$n" -gt 0 ] && grep -Fq "The control tests exercise $n planted faults." README.md ;;
    flow-faults)
        ids=$(sed -n "s/^flow_faults='\([0-9 ]*\)'$/\1/p" test/check.sh)
        found=$(grep -Eho 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_flow.h include/mk_mna.h |
            sed 's/.*[!=]=[[:space:]]*//' | awk '$1 >= 3780 && $1 <= 3809' | sort -nu | paste -sd ' ' -)
        [ -n "$ids" ] && [ "$ids" = "$found" ] && set -- $ids &&
            grep -Fq "The flow tests exercise $# planted faults." README.md ;;
    earth-utm-can)
        n=$(grep -Eho 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*[0-9]+' include/mk_earth.h include/mk_utm.h include/mk_can.h | sed 's/.*[!=]=[[:space:]]*//' | sort -nu | wc -l)
        grep -Fq "The Earth, UTM and CAN headers contain $n planted faults." README.md ;;
    cable-faults)
        n=$(grep -Eho 'MK_MUTATE[[:space:]]*[!=]=[[:space:]]*38[678][0-9]' include/mk_fdtd*.h | sed 's/.*[!=]=[[:space:]]*//' | sort -nu | wc -l)
        grep -Fq "The cable field extensions contain $n planted faults." README.md ;;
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
row mrepair "mesh repair fault inventory" "header and test list differ"
row remesh "remeshing fault inventory" "header and test list differ"
row nfp "no-fit polygon fault list" "header and test list differ"
row field-faults "field pack fault list" "field pack test and header inventories disagree"
row flat-faults "flattening fault count" "flattening headers and README disagree"
row lod-modes "indexed LOD wire modes" "missing a position mode or a footer revision"
row locate-faults "locator fault list" "locator header and test list disagree"
row fatigue-faults "fatigue fault list and count" "faults assigned to t_fatigue differ from its header"
row frame-count "frame fault count" "frame header and README disagree"
row control-faults "control fault count" "control headers and README disagree"
row flow-faults "flow fault count and list" "flow tests and documented count disagree"
row earth-utm-can "Earth, UTM and CAN faults" "header counts and README disagree"
row cable-faults "cable field fault count" "cable headers and README disagree"
row tet-faults "tetrahedral test fault list" "tetrahedral test and header fault numbers differ"
row vrd-faults "volume reaction-diffusion fault list" "reaction-diffusion test and header fault numbers differ"
row check-parses "check.sh parses" "bash -n or sh -n refuses test/check.sh"
row listed "faults listed in check.sh" "a header's planted fault is in no list"
row fdtd-rows "generated FDTD row" "mk_fdtd.h's uniform row differs from the one test/gen_fdtd_rows.awk makes"
row gmres "GMRES array overlap" "missing array separation requirement"
row dsp-readme "near-Nyquist bound (README.md)" "missing tested band or tolerance"
row dsp-header "near-Nyquist bound (include/mk_dsp.h)" "missing tested band or tolerance"
row implementations "out-of-line geometry helpers" "missing header implementation description"
exit "$wrong"
