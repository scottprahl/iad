#!/bin/sh

# Every search for one unknown value must match exact measurements.
#
# The samples and their measurements are in expected/one_parameter.txt.  They
# were calculated with iadpython, so this also compares the two programs.  The
# same samples are used by tests/test_one_parameter_searches.py in iadpython.

. "$(dirname "$0")/lib.sh"

announce "one unknown value for many samples"

. "$CLI_DIR/search_samples.sh"

SAMPLES="$CLI_DIR/expected/one_parameter.txt"

for setup in no_slides slides top_slide tilted one_sphere no_baffle two_spheres; do
    # known: b g, a g, mu_a g, mu_s g, mu_s' g, a b, a mu_s', mu_a mu_s', and b mu_s'
    for known in bg ag Ag Fg jg ab aj Aj bj; do
        for measured in r t rt; do
            check "$setup" "$known" "$measured" all
        done
    done
done

# the error has a dip that is narrower than the first spacing of the trial values
check one_sphere aj rt "aj  *rt"
check one_sphere bj t "bj  *t"
check no_baffle ab rt "ab  *rt"
check no_baffle Aj rt "Aj  *rt"
check two_spheres bj rt "bj  *rt"

[ "$failures" -eq 0 ] || fail "$failures searches did not find the sample"
