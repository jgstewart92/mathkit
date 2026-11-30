#!/bin/sh
# A full rule at degree 2^30 takes quadratic time and 16 GiB of output. Compile
# the two actual steps with k fixed at that degree to check their integer arithmetic.
# Return 0 for success or 64 plus bits 1 (Newton) and 2 (weights) for overflow.
# Any other exit status denotes a broken probe.
export LC_ALL=C
cc=${CC:-cc}
source=$($cc -std=c11 -DMK_MUTATE="$1" -E -P -x c include/mk_quad.h) || exit 4
steps=$(printf '%s\n' "$source" | awk '
    /^static inline int mk_gauss_legendre\(/ { active = 1 }
    active && /^[[:space:]]*double p2 =/ { print; count++ }
    active && /^}/ { active = 0 }
    END { if (count != 2) exit 1 }
') || { echo "Expected two Legendre recurrence steps." >&2; exit 4; }
mask=0
for site in 1 2; do
    step=$(printf '%s\n' "$steps" | sed -n "${site}p")
    if messages=$(printf '%s\n' 'enum { k = 1 << 30 };' 'void step(double z, double p1, double p0) {' "$step" '(void)p2; }' |
        $cc -std=c11 -Wall -Wextra -Wpedantic -Werror -x c -fsyntax-only - 2>&1); then
        continue
    fi
    printf '%s\n' "$messages" >&2
    printf '%s\n' "$messages" | awk '/error:/ { if (/overflow in expression/ && /-Werror=overflow|-Winteger-overflow/) overflow = 1; else other = 1 }
        END { exit !(overflow && !other) }' || exit 4
    mask=$((mask + site))
done
[ "$mask" -eq 0 ] && exit 0
exit $((64 + mask))
