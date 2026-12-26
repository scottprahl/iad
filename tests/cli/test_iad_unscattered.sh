#!/bin/sh

# Try every combination of -c and -C (0 or 1) with one and two spheres, with the exit
# port closed or 20 mm wide, and with and without baffles.  The expected values are
# from an independent calculation.  See expected/iad_unscattered.txt

. "$(dirname "$0")/lib.sh"

announce "iad unscattered light (-c and -C)"

expected="$CLI_DIR/expected/iad_unscattered.txt"
actual="$TEST_TMP/unscattered.txt"
found="$TEST_TMP/unscattered_found.txt"
answers="$TEST_TMP/unscattered_answers.txt"
R_SPHERE="100 20 10 5 0.97"

forward() {
    "$IAD_EXECUTABLE" -z -a 0.8 -b 1 -g 0.5 -n 1.4 -q 8 -M 0 -R 0.99 -T 0.95 \
        -1 "$R_SPHERE" "$@" 2>&1 | awk '/^ *M_[RT] / { printf " %s", $NF }'
}

grep -v '^#' "$expected" > "$TEST_TMP/cases"
while read -r spheres port baffle c C m_r m_t; do
    set -- -S "$spheres" -2 "100 20 $port 5 0.97" -H "$baffle"
    echo "$spheres $port $baffle $c $C$(forward "$@" -c "$c" -C "$C")"

    # collecting all of the unscattered light is the default
    if [ "$c$C" = 11 ]; then
        [ "$(forward "$@")" = "$(forward "$@" -c 1 -C 1)" ] ||
            fail "default is not -c 1 -C 1 for $*"
    fi

    # The inverse calculation must use the same rules.  M_U is needed because two different
    # samples can have the same M_R and M_T when only scattered light is collected.
    "$IAD_EXECUTABLE" -V 0 -r "$m_r" -t "$m_t" -u 0.3478 -n 1.4 -q 8 -M 0 -R 0.99 -T 0.95 \
        -1 "$R_SPHERE" "$@" -c "$c" -C "$C" > "$TEST_TMP/one" 2>&1 ||
        fail "inversion failed for $* -c $c -C $C"
    awk 'NF { print $6, $7, $8 }' "$TEST_TMP/one" >> "$found"
    echo "0.2 0.4 0.5" >> "$answers"
done < "$TEST_TMP/cases" > "$actual"

compare_numeric_file "$expected" "$actual" 1.01e-4

# warn once when light must leave through a port that is closed or too small, or when the
# beam is wider than the standard, and only then
warnings() {
    "$IAD_EXECUTABLE" -M 0 -q 8 -1 "$R_SPHERE" "$@" 2>&1 >/dev/null | grep -c "^Warning:" || true
}
expect_warnings() {
    count=$1
    shift
    [ "$(warnings "$@")" = "$count" ] || fail "expected $count warning(s) for $*"
}
CLOSED="100 20 0 5 0.97"
OPEN="100 20 20 5 0.97"
SMALL="100 20 5 5 0.97"
for spheres in 1 2; do
    expect_warnings 1 -z -a 0.8 -b 1 -S $spheres -2 "$CLOSED" -C 0
    expect_warnings 1 -r 0.1 -t 0.2 -S $spheres -2 "$CLOSED" -C 0
    expect_warnings 0 -r 0.1 -t 0.2 -S $spheres -2 "$CLOSED"
    expect_warnings 0 -r 0.1 -t 0.2 -S $spheres -2 "$OPEN" -C 0
    expect_warnings 1 -z -a 0.8 -b 1 -S $spheres -2 "$SMALL" -C 0 -B 8
    expect_warnings 1 -r 0.1 -t 0.2 -S $spheres -2 "$SMALL" -C 0 -B 8
    expect_warnings 1 -z -a 0.8 -b 1 -S $spheres -2 "$SMALL" -C 1 -B 8
    expect_warnings 1 -r 0.1 -t 0.2 -S $spheres -2 "$SMALL" -B 8
    expect_warnings 0 -r 0.1 -t 0.2 -S $spheres -2 "$SMALL" -B 5

    # the standard reflects the entire beam, so its width does not matter
    for run in "-z -a 0.8 -b 1" "-V 0 -r 0.1 -t 0.2"; do
        "$IAD_EXECUTABLE" $run -M 0 -q 8 -S $spheres -1 "$R_SPHERE" -2 "$SMALL" -B 5 > "$TEST_TMP/fits" 2>/dev/null
        "$IAD_EXECUTABLE" $run -M 0 -q 8 -S $spheres -1 "$R_SPHERE" -2 "$SMALL" -B 8 > "$TEST_TMP/wide" 2>/dev/null
        cmp -s "$TEST_TMP/fits" "$TEST_TMP/wide" || fail "beam width changed the result of $run"
    done
    expect_warnings 0 -r 0.1 -t 0.2 -S $spheres -2 "$SMALL" -C 0 -B 5
    expect_warnings 0 -r 0.1 -t 0.2 -S $spheres -2 "$CLOSED" -C 0 -V 0
done
expect_warnings 0 -r 0.1 -S 1 -2 "$CLOSED" -C 0
expect_warnings 0 -r 0.1 -t 0.2 -S 1 -2 "$CLOSED" -C 0 -X
expect_warnings 0 -z -a 0.8 -b 1 -S 0 -C 0

# just one warning for a file with many rows
count=$("$IAD_EXECUTABLE" -M 0 -C 0 -o "$TEST_TMP/rows.txt" \
    "$ROOT_DIR/tests/rxt/convergence/two_sphere.rxt" 2>&1 >/dev/null | grep -c "Warning: -C 0" || true)
[ "$count" = 1 ] || fail "expected 1 warning for a file, got $count"
compare_numeric_file "$answers" "$found" 1e-3
