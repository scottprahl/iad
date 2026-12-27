#!/bin/sh

# A few rows from measurements that have been hard to invert.  Each row must end with
# the expected status letter and values.  Rows that cannot be matched must keep failing.
#
# Lost light is not included because it is slow and still being worked on.

. "$(dirname "$0")/lib.sh"

announce "iad convergence cases (-M 0)"

expected="$CLI_DIR/expected/iad_convergence.txt"
actual="$TEST_TMP/iad_convergence.txt"

for name in lost_light_1_sphere low_absorption thin_sample medium_sample \
            thick_sample bad_geometry two_sphere dual_beam; do
    option=""
    [ "$name" = dual_beam ] && option="-X"
    spheres=1
    [ "$name" = two_sphere ] && spheres=2
    "$IAD_EXECUTABLE" $option -M 0 -V 0 -o "$TEST_TMP/$name.txt" \
        "$ROOT_DIR/tests/rxt/${spheres}_sphere/$name.rxt" > "$TEST_TMP/$name.log" 2>&1 ||
        fail "iad failed for $name"
    echo "# $name"
    grep -v '^#' "$TEST_TMP/$name.txt" | awk 'NF { $1 = $1; print }'
done > "$actual"

if [ "${1:-}" = "--print" ]; then
    cat "$actual"
    exit 0
fi

awk '{ print $1, $NF }' "$expected" > "$TEST_TMP/expected_status"
awk '{ print $1, $NF }' "$actual" > "$TEST_TMP/actual_status"
diff "$TEST_TMP/expected_status" "$TEST_TMP/actual_status" ||
    fail "the status letter of a row changed (expected < > actual)"

compare_numeric_file "$expected" "$actual" 2e-4

# a miss of 0.4% is only a match when a larger error is allowed, and -e must not change
# how well the lost light has to settle
for limit in 0.000001 0.0001; do
    "$IAD_EXECUTABLE" -e "$limit" -M 0 -l "800 800" -o "$TEST_TMP/limit.txt" \
        "$ROOT_DIR/tests/rxt/1_sphere/medium_sample.rxt" > /dev/null 2>&1
    letter=x
    [ "$limit" = 0.0001 ] && letter="*"
    [ "$(tail -1 "$TEST_TMP/limit.txt" | awk '{print $NF}')" = "$letter" ] ||
        fail "-e $limit should give $letter"
    assert_contains "$TEST_TMP/limit.txt" "MC tolerance for mu_a and mu_s' =   0.01000"
done
