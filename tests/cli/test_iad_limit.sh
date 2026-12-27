#!/bin/sh

# A row is marked '*' even if -M stops the calculation while the lost light is
# still changing, so there must be a warning.

. "$(dirname "$0")/lib.sh"

announce "limit on lost-light iterations"

DATA="$ROOT_DIR/tests/rxt/1_sphere/lost_light_1_sphere.rxt"
LOG="$TEST_TMP/limit.log"

"$IAD_EXECUTABLE" -M 1 -o "$TEST_TMP/limit.txt" "$DATA" > "$LOG" 2>&1
assert_contains "$LOG" "still changing in 6 of 6 rows"

# lost light is ignored on purpose, or nothing should be printed
for options in "-M 0" "-M 1 -V 0"; do
    # shellcheck disable=SC2086
    "$IAD_EXECUTABLE" $options -o "$TEST_TMP/limit.txt" "$DATA" > "$LOG" 2>&1
    if grep "still changing" "$LOG" >/dev/null; then
        fail "unexpected warning with $options"
    fi
done
