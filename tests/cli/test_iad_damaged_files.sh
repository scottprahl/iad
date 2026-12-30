#!/bin/sh

. "$(dirname "$0")/lib.sh"

# usage: data_file name, with the column line and the data on standard input
data_file() {
    {
        sed '/Number of measurements/,$d' "$ROOT_DIR/tests/rxt/0_sphere/sample_A.rxt"
        cat
    } > "$TEST_TMP/$1.rxt"
}

# usage: expect_error name message rows
expect_error() {
    rm -f "$TEST_TMP/$1.txt"
    if "$IAD_EXECUTABLE" -V 0 -M 0 -o "$TEST_TMP/$1.txt" "$TEST_TMP/$1.rxt" > "$TEST_TMP/$1.out" 2>&1; then
        fail "iad should not succeed for $1.rxt"
    fi
    line=$(grep -n 'WRONG' "$TEST_TMP/$1.rxt" | cut -d: -f1)
    assert_contains "$TEST_TMP/$1.out" "line $line of the input file: $2"
    rows=$(grep -c '^ *[0-9]' "$TEST_TMP/$1.txt" 2>/dev/null || true)
    [ "${rows:-0}" -eq "$3" ] || fail "expected $3 rows but got '$rows' for $1.rxt"
}

announce "a number that was cut off"
data_file cut <<EOF
L r t
800 0.3 0.1
801 0.3 7.8e- # WRONG
802 0.3 0.1
EOF
expect_error cut "'7.8e-' is not a number" 1

announce "values that an option would refuse"
for bad in "S 3" "M 51" "H 4" "q 10" "f 1.1" "g -2" "j -1" "i 90" "i 91"; do
    letter=${bad% *}
    data_file limit <<EOF
L r t $letter
800 0.3 0.1 ${bad#* } # WRONG
EOF
    expect_error limit "column '$letter' is ${bad#* } but must" 0
done

announce "the wall reflectance of the second sphere"
data_file wall <<EOF
L r t
800 0.3 0.1
EOF
if "$IAD_EXECUTABLE" -V 0 -M 0 -W 1.5 -o "$TEST_TMP/wall.txt" "$TEST_TMP/wall.rxt" > "$TEST_TMP/wall.out" 2>&1; then
    fail "iad -W 1.5 should not succeed"
fi
assert_contains "$TEST_TMP/wall.out" "'-W 1.5'"

announce "missing and extra values"
data_file missing <<EOF
L r t
800 0.3 0.1
801 0.3 # WRONG
802 0.3 0.1
EOF
expect_error missing "there should be 3 values, but this has 2" 1

data_file missing2 <<EOF
2
800 0.3 0.1
801 0.3 # WRONG
802 0.3 0.1
EOF
expect_error missing2 "there should be 3 values, but this has 2" 1

data_file extra <<EOF
r t
0.3 0.1
0.3 0.1
0.3 0.1 0.2 # WRONG
EOF
expect_error extra "there should be 2 values, but this has 3" 2

announce "no line that describes the columns"
data_file legend <<EOF
600.00 0.3 0.1 # WRONG
601.00 0.3 0.1
EOF
expect_error legend "'600.00' should be the number of measurements" 0

announce "the number of measurements may be written as 2.00"
for legend in 2 2.00 "2.00 # note" "2 measurements"; do
    { echo "$legend"; echo "800 0.3 0.1"; echo; echo "801 0.4 0.1 # note"; } | data_file count
    "$IAD_EXECUTABLE" -V 0 -M 0 -o "$TEST_TMP/count.txt" "$TEST_TMP/count.rxt" || fail "iad failed for '$legend'"
    found=$(awk '$1 ~ /^[0-9]/ {printf "%s:%s ", $1, $2}' "$TEST_TMP/count.txt")
    [ "$found" = "800.0:0.3000 801.0:0.4000 " ] || fail "got '$found' for '$legend'"
done

announce "a terse file has several rows on a line"
{ tr '\n' ' ' < "$ROOT_DIR/tests/rxt/1_sphere/terse_A.rxt"; echo " 0.3 # WRONG"; } > "$TEST_TMP/terse.rxt"
expect_error terse "there should be 2 values, but this has 1" 2
