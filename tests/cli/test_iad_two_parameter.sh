#!/bin/sh

# Every search for two unknown values must match exact measurements.
#
# The samples and their measurements are in expected/two_parameter.txt.  They
# were calculated with iadpython, so this also compares the two programs.  The
# same samples are used by tests/test_two_parameter_searches.py in iadpython.

. "$(dirname "$0")/lib.sh"

announce "two unknown values for many samples"

. "$CLI_DIR/search_samples.sh"

SAMPLES="$CLI_DIR/expected/two_parameter.txt"
BACKWARD=no

for setup in no_slides slides top_slide tilted one_sphere no_baffle two_spheres; do
    # known: g, b, a, mu_a, mu_s, and mu_s'
    for known in g b a A F j; do
        check "$setup" "$known" rt all
    done
    check "$setup" "" rtu all
done

# the simplex alone does not find a match for these
grep -v "^#" "$SAMPLES" | awk '$2 != "all" { print $1, $2 }' | sort -u > "$TEST_TMP/hard"
while read -r setup known; do
    check "$setup" "$known" rt "$known  *rt"
done < "$TEST_TMP/hard"

[ "$failures" -eq 0 ] || fail "$failures searches did not find the sample"

# Both g=-0.917 with mu_a=0.705 and g=-0.763 with mu_a=0.436 match exactly.
"$IAD_EXECUTABLE" -V 0 -r 0.4 -t 0.1 -u 0.045884 -n 1.5 2>/dev/null | tail -1 |
    awk '{ exit !($NF == "*" && $6 > 0.43 && $6 < 0.44) }' || fail "the sample that scatters backward less was not found"

# M_U is too large only if it is more than the part of M_T that is not scattered
mark() {
    "$IAD_EXECUTABLE" -M 0 -V 0 -r 0.2 -n 1.4 "$@" 2>/dev/null | tail -1 | awk '{ print $NF }'
}
[ "$(mark -S 0 -t 0.0457 -u 0.04571)" != U ] || fail "M_U was refused because of rounding"
[ "$(mark -S 0 -t 0.0457 -u 0.05)" = U ] || fail "M_U is larger than M_T but was accepted"
[ "$(mark -S 0 -t 0.0457 -u 0.05 -C 0)" != U ] || fail "M_U was refused although M_T does not include it"
