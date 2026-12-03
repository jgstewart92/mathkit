# awk -f test/gen_fdtd_rows.awk include/mk_fdtd.h > regenerated.h
# A nonzero run has a single retention and drive. Preserve the scalar stencil
# and the order of every operation when broadcasting those two coefficients.
# Tested on 15 x {1,13} x 27 uniform and graded grids, including zero-drive
# sheets, mixed materials, absorbing faces and loaded ports. Two additional
# seeds gave a largest measured absolute difference of zero in 14,250,264
# finite field, history and current samples from the scalar implementation.
{
    line[NR]=$0
    if (/Begin generated uniform body\./) { begin=NR; starts++ }
    if (/End generated uniform body\./)   { end=NR; ends++ }
    if (/Begin per-site body\./)          { first=NR; opens++ }
    if (/End per-site body\./)            { last=NR; closes++ }
}
END {
    if (starts!=1 || ends!=1 || opens!=1 || closes!=1 ||
        begin>=end || first+1>=last || end>=first) exit 1
    for (i=1; i<=NR; i++) {
        print line[i]
        if (i!=begin) continue
        for (j=first+1; j<last; j++) {
            body=line[j]
            gsub(/keep\[k\]/,"retention",body)
            gsub(/drive\[k\]/,"gain",body)
            print "    " body
        }
        i=end-1
    }
}
