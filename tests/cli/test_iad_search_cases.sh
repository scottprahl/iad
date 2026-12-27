#!/bin/sh

. "$(dirname "$0")/lib.sh"

announce "which search is done for every combination of measurements and constraints"
"$PYTHON" "$CLI_DIR/check_search_cases.py" "$IAD_EXECUTABLE" "$CLI_DIR/expected/search_cases.txt"

# usage: mark options...
mark() {
    "$IAD_EXECUTABLE" -V 1 -M 0 -S 0 "$@" 2>/dev/null </dev/null | awk '$1 ~ /^[0-9]/ {print $NF}'
}

expect_mark() {
    expected=$1
    shift
    actual=$(mark "$@")
    [ "$actual" = "$expected" ] || fail "expected '$expected' but got '$actual' for: $*"
}

announce "constraints that contradict each other"
assert_fails "$IAD_EXECUTABLE" -M 0 -S 0 -r 0.1 -t 0.3 -a 0.5 -A 1 -F 2
assert_fails "$IAD_EXECUTABLE" -M 0 -S 0 -r 0.1 -t 0.3 -b 1 -F 2
assert_fails "$IAD_EXECUTABLE" -M 0 -S 0 -r 0.1 -t 0.3 -F 2 -j 1 -g 0.9
assert_fails "$IAD_EXECUTABLE" -M 0 -S 0 -r 0.1 -t 0.3 -a 1 -A 1
assert_contains "$TEST_TMP/fail.out" "contradict each other"

# rounded values are fine
expect_mark '*' -n 1.4 -r 0.11018 -t 0.32195 -a 0.8 -A 0.398 -b 2 -g 0.5

announce "only the rows that contradict are marked in a data file"
{
    sed '/Number of measurements/,$d' "$ROOT_DIR/tests/rxt/0_sphere/sample_A.rxt"
    echo "r t a b A"
    echo "0.11018 0.32195 0.8 2 0.4"
    echo "0.11018 0.32195 0.8 2 0.8"
    echo "0.11018 0.32195 0.8 2 0.4"
} > "$TEST_TMP/columns.rxt"
"$IAD_EXECUTABLE" -V 0 -M 0 -n 1.4 -N 1 -o "$TEST_TMP/columns.txt" "$TEST_TMP/columns.rxt" >/dev/null 2>&1
marks=$(awk '$1 ~ /^[0-9]/ {printf "%s", $NF}' "$TEST_TMP/columns.txt")
[ "$marks" = "*C*" ] || fail "expected '*C*' but got '$marks'"

announce "a missing transmission is not the same as zero"
expect_mark '*' -n 1.4 -r 0.11018 -b 2 -g 0.5
expect_mark 'x' -n 1.4 -r 0.11018 -t 0 -b 2 -g 0.5
expect_mark '*' -n 1.4 -t 0.32195 -b 2 -g 0.5
expect_mark 'N' -t 0

announce "unscattered transmission is a check when b is known"
expect_mark '*' -n 1.4 -r 0.11018 -t 0.32195 -u 0.12792 -b 2
expect_mark 'x' -n 1.4 -r 0.11018 -t 0.32195 -u 0.10000 -b 2

announce "the program says when more is known than needed"
"$IAD_EXECUTABLE" -V 1 -M 0 -S 0 -n 1.4 -r 0.11018 -t 0.32195 -b 2 -g 0.5 > "$TEST_TMP/extra.out" 2>&1 </dev/null
assert_contains "$TEST_TMP/extra.out" "More is known than needed"
"$IAD_EXECUTABLE" -V 1 -M 0 -S 0 -n 1.4 -r 0.11018 -t 0.32195 -g 0.5 > "$TEST_TMP/exact.out" 2>&1 </dev/null
if grep "More is known" "$TEST_TMP/exact.out"; then
    fail "nothing extra was given"
fi

announce "lost light is included even when the first fit does not work"
spheres() {
    "$IAD_EXECUTABLE" -V 1 -p 50000 -r 0.16 -t 0.36 -g 0.8 -n 1.4 -d 2 -B 5 -S 1 \
        -1 "100 20 13 2 0.95" -2 "100 20 0 2 0.95" "$@" 2>/dev/null </dev/null |
        awk '$1 ~ /^[0-9]/ {print $NF}'
}
[ "$(spheres)" = "*" ] || fail "lost light should settle"
[ "$(spheres -M 0 -A 0.1139)" = "x" ] || fail "should not match without lost light"
[ "$(spheres -A 0.1139)" = "*" ] || fail "known mu_a should match with lost light"
[ "$(spheres -A 0.05)" = "x" ] || fail "wrong mu_a should not match"

announce "forward scattering is preferred when two samples match"
"$IAD_EXECUTABLE" -V 1 -M 0 -S 0 -n 1.4 -r 0.11018 -t 0.32195 -j 0.8 2>/dev/null </dev/null |
    awk '$1 ~ /^[0-9]/ {g = $8} END {exit !(g > 0.49 && g < 0.51)}' || fail "g should be 0.5"
expect_mark '*' -n 1.4 -r 0.11018 -t 0.32195 -j 0.8 -A 0.4
assert_fails "$IAD_EXECUTABLE" -M 0 -S 0 -r 0.1 -t 0.3 -b 1 -j 2.1
