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
compare_numeric_file "$answers" "$found" 1e-3
