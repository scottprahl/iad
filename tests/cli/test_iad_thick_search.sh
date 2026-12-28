#!/bin/sh

# With only one unknown optical depth, the search used to jump over the answer
# for thick samples and stop at a sample that transmits nothing.
#
# Each measurement was calculated with
#     iad -z -M 0 -S 0 -a A -b B -g G -d 1 -n 1.4

. "$(dirname "$0")/lib.sh"

announce "one unknown optical depth in thick samples"

# usage: check MU_A MU_SP options
check() {
    mu_a=$1
    mu_sp=$2
    shift 2
    "$IAD_EXECUTABLE" -M 0 -S 0 -d 1 -n 1.4 "$@" > "$TEST_TMP/out" 2>/dev/null ||
        fail "iad failed: $*"
    tail -1 "$TEST_TMP/out" | awk -v a="$mu_a" -v s="$mu_sp" '
        function off(x, y) { return (x > y ? x - y : y - x) > 0.02 * y + 0.0005 }
        { exit ($NF != "*" || off($6, a) || off($7, s)) }' ||
        fail "expected mu_a=$mu_a mu_s'=$mu_sp with $*: $(tail -1 "$TEST_TMP/out")"
}

# find b with a known: a=0.99 b=40 g=0.8, a=0.99 b=15 g=0, and a=0.8 b=2 g=0
check 0.4 7.92 -a 0.99 -g 0.8 -t 0.0331
check 0.15 14.85 -a 0.99 -g 0 -t 0.0429
check 0.4 1.6 -a 0.8 -g 0 -r 0.1785

# find mu_a with mu_s known: a=0.3 b=6 g=0
check 4.2 1.8 -F 1.8 -g 0 -t 0.0030

# find mu_s with mu_a known: a=0.99 b=120 g=0.95
check 1.2 5.94 -A 1.2 -g 0.95 -t 0.0061

# the example in the changelog
check 0.13 5.174 -a 0.995 -g 0.8 -n 1 -t 0.16
