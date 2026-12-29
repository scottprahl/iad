#!/bin/sh

# Every way that M_R, M_T, and M_U can be impossible has its own mark.
#
# The same rows are used by tests/test_bad_measurements.py in iadpython.

. "$(dirname "$0")/lib.sh"

announce "impossible values for M_R, M_T, and M_U"

failures=0

# usage: rows spheres columns options, with "mark values # reason" from stdin
rows() {
    spheres=$1
    columns=$2
    shift 2
    cat > "$TEST_TMP/cases"
    {
        echo "IAD1 1.4 1 1 1 1 0.99 $spheres  100 20 12 5 0.97  100 20 0 5 0.97"
        echo "$columns"
        sed 's/^[^ ]* *//; s/#.*//' "$TEST_TMP/cases"
    } > "$TEST_TMP/bad.rxt"
    "$IAD_EXECUTABLE" -M 0 -V 0 "$@" -o "$TEST_TMP/bad.txt" "$TEST_TMP/bad.rxt" > /dev/null 2>&1 ||
        fail "iad stopped for $columns with $spheres spheres"
    awk 'NF { print $NF, $3 + $5 + $6 + $7 + $8 }' "$TEST_TMP/bad.txt" > "$TEST_TMP/marks"
    [ "$(wc -l < "$TEST_TMP/marks")" -eq "$(wc -l < "$TEST_TMP/cases")" ] || fail "rows are missing"
    paste -d ' ' "$TEST_TMP/marks" "$TEST_TMP/cases" > "$TEST_TMP/both"
    while read -r mark sum expected case; do
        if [ "$mark" != "$expected" ]; then
            echo "    $spheres spheres, $columns = $case: expected $expected but found $mark"
            failures=$((failures + 1))
        elif [ "$mark" != "*" ] && [ "$sum" != 0 ]; then
            echo "    $spheres spheres, $columns = $case: refused but the results are not zero"
            failures=$((failures + 1))
        fi
    done < "$TEST_TMP/both"
}

rows 0 "r t" <<EOF
* 0.3    0.2     # nothing is wrong
r -0.1   0.2     # negative
r 0.02   0.2     # less than the surface reflects
N 0.02777 0      # rounded and as dark as possible, but not refused
R 1.1    0       # more than all of the light
t 0.3    -0.1    # negative
T 0.3    1.1     # more than all of the light
T 0.03   0.95    # more than a clear sample transmits
* 0.0541 0.946   # clear and rounded up
! 0.4    0.7     # too much light
* 0.6    0.4001  # rounded up
? nan    0.2     # not a number
? 0.3    nan
R inf    0.2
r -inf   0.2
t -0.1   -0.1    # M_T is checked before M_R
T 1.1    1.1
T -0.1   0.99
R 1.1    0.2     # before the total light
EOF

rows 0 "r t u" <<EOF
* 0.3    0.2     0.1
u 0.3    0.2     -0.1    # negative
U 0.3    0.2     1.1     # more than all of the light
U 0.3    0.2     0.95    # more than a clear sample transmits
U 0.3    0.2     0.25    # more than M_T
U 0.3    0       0.3     # nothing was transmitted
? 0.3    0.2     nan
U 0.02   0.2     0.3     # M_U is checked before the smallest M_R
u 0.02   0.2     -0.1
r 0.03   0.4     0.4     # less than both surfaces reflect
EOF

# M_T does not include the unscattered light
rows 0 "r t u" -C 0 <<EOF
* 0.3    0.1     0.2
U 0.3    0.1     0.95
T 0.03   0.95    0.2
EOF

rows 0 "r u" -g 0.8 <<EOF
* 0.1    0.1
! 0.6    0.6     # M_T is at least as large as M_U
EOF

rows 0 "u" -a 0.5 <<EOF
* 0.3
u -0.1
U 0.95
U 1.1
EOF

# without a reflecting surface
rows 0 "r t" -n 1 -N 1 <<EOF
* 0        0.5
* 0.1      0.9
! 0.1      0.95
EOF

for spheres in 1 2; do
    rows $spheres "r t u" <<EOF
r -0.1   0.2     0.1
r 0.02   0.2     0.1
R 1.1    0.2     0.1
t 0.3    -0.1    0.1
T 0.3    1.1     0.1
u 0.3    0.2     -0.1
U 0.3    0.2     0.95
U 0.3    0.2     1.1
? nan    0.2     0.1
? 0.3    nan     0.1
? 0.3    0.2     nan
t -0.1   -0.1    0.1
T 1.1    1.1     0.1
EOF
done

# a white sample reads more than the standard if that is not white
for spheres in 1 2; do
    rows $spheres "r t R" <<EOF
R 1.05   0       0.99
* 1.05   0       0.8
R 1.07   0       0.8
* 1.2    0       0.2
R 1.3    0       0.2
EOF
done

[ "$failures" -eq 0 ] || fail "$failures rows have the wrong mark"

# the same is true on the command line
for value in 1.05 1.07; do
    "$IAD_EXECUTABLE" -M 0 -V 0 -S 1 -1 "100 20 12 5 0.97" -2 "100 20 0 5 0.97" -R 0.8 -n 1.4 -t 0 -r $value \
        > "$TEST_TMP/white.txt" 2>/dev/null
    expected="*"
    [ $value = 1.07 ] && expected=R
    [ "$(tail -1 "$TEST_TMP/white.txt" | awk '{ print $NF }')" = "$expected" ] || fail "-r $value should be $expected"
done

# impossible values are refused on the command line
for option in "-r -0.1" "-r 1.1" "-r nan" "-t -0.1" "-t 1.1" "-t nan" "-u -0.1" "-u 1.1" "-u nan"; do
    # shellcheck disable=SC2086
    if "$IAD_EXECUTABLE" -V 0 $option > "$TEST_TMP/option.log" 2>&1; then
        fail "$option was accepted"
    fi
    assert_contains "$TEST_TMP/option.log" "Error in the command line"
done
