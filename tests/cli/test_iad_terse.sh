#!/bin/sh

# The number of measurements in a data file and the data that follow it.

. "$(dirname "$0")/lib.sh"

announce "iad terse data files"

header='IAD1 1.34 1.5 1 1 5 .96 1 203.2 25.4 12.7 1 .96 203.2 25.4 12.7 1 .96'

# usage: check_rows name
# the two rows of data must give the same results however they are arranged
check_rows() {
    "$IAD_EXECUTABLE" -M 0 -V 1 -o "$TEST_TMP/terse.txt" "$TEST_TMP/terse.rxt" > /dev/null 2>&1 ||
        fail "$1: iad did not finish"
    grep -v '^#' "$TEST_TMP/terse.txt" | awk 'NF > 5 { print $6, $7, $NF }' > "$TEST_TMP/terse.rows"
    printf '0.4254 1.3820 *\n0.4206 1.2825 *\n' | cmp -s - "$TEST_TMP/terse.rows" ||
        fail "$1: got $(cat "$TEST_TMP/terse.rows")"
}

cp "$ROOT_DIR/tests/rxt/1_sphere/terse_A.rxt" "$TEST_TMP/terse.rxt"
check_rows "everything on one line"

printf '%s 2\n0.168 0.249\n0.162 0.264\n' "$header" > "$TEST_TMP/terse.rxt"
check_rows "data on separate lines"

printf '%s\n2 .168 0.249\n.162 0.264\n' "$header" > "$TEST_TMP/terse.rxt"
check_rows "first row after the number"

printf '%s\n2 # M_R and M_T\n0.168 0.249\n0.162 0.264\n' "$header" > "$TEST_TMP/terse.rxt"
check_rows "comment after the number"

printf '%s\n2 M_R M_T\n0.168 0.249\n0.162 0.264\n' "$header" > "$TEST_TMP/terse.rxt"
check_rows "words after the number"

printf '%s\nr t\n0.168 0.249\n0.162 0.264\n' "$header" > "$TEST_TMP/terse.rxt"
check_rows "column letters"
