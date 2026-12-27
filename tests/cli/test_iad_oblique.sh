#!/bin/sh

# Light incident at an angle.

. "$(dirname "$0")/lib.sh"

announce "iad oblique incidence"

out="$TEST_TMP/oblique.out"

# run iad but give up after 20 seconds
limited() {
    perl -e 'alarm 20; exec @ARGV' "$IAD_EXECUTABLE" "$@" 2>/dev/null </dev/null
}

value() {
    awk -F= -v name="$1" 'index($1, name) { print $2 + 0 }' "$out"
}

# usage: check_round_trip angle options...
# M_R, M_T, and M_U from a forward calculation must give back mu_a = 0.1 and mu_s' = 0.45
check_round_trip() {
    angle=$1
    shift
    limited -z -a 0.9 -b 1 -g 0.5 -n 1.4 -d 1 -S 0 -q 12 -i "$angle" "$@" > "$out"
    r=$(value "R total")
    t=$(value "T total")
    u=$(value "T unscattered")
    limited -V 1 -r "$r" -t "$t" -u "$u" -n 1.4 -d 1 -S 0 -q 12 -i "$angle" "$@" |
        grep -v '^#' | awk 'NF > 5' > "$TEST_TMP/oblique.row"
    awk '{ rows++; if ($6 < 0.098 || $6 > 0.102 || $7 < 0.44 || $7 > 0.46 || $NF != "*") bad = 1 }
        END { exit (bad || rows != 1) }' "$TEST_TMP/oblique.row" ||
        fail "angle $angle $*: expected 0.1 and 0.45 but got $(cat "$TEST_TMP/oblique.row")"
}

for angle in 0 30 60; do
    check_round_trip "$angle"
    check_round_trip "$angle" -N 1.5 -D 1
    check_round_trip "$angle" -N 1.5 -D 1 -E 0.2
done

# all of the light is unscattered when nothing scatters
for index in 1 1.4; do
    for angle in 0 40 75; do
        limited -z -a 0 -b 0.1 -g 0 -n "$index" -d 1 -N 1.5 -D 1 -E 0.2 -S 0 -q 24 -i "$angle" > "$out"
        awk -v r="$(value "R total")" -v ru="$(value "R unscattered")" \
            -v t="$(value "T total")" -v tu="$(value "T unscattered")" '
            function off(x, y) { return x > y ? x - y : y - x }
            BEGIN { exit (r == "" || t == "" || off(r, ru) > 0.0003 || off(t, tu) > 0.0003) }' ||
            fail "n=$index angle=$angle did not finish or unscattered and total light differ: $(cat "$out")"
    done
done

# the table of angles is only for debugging
"$IAD_EXECUTABLE" -V 1 -r 0.2 -t 0.4 -S 0 -i 40 2>&1 </dev/null | grep -q "Cone Angle" &&
    fail "the table of angles was printed without -x 1024"
"$IAD_EXECUTABLE" -V 1 -r 0.2 -t 0.4 -S 0 -i 40 -x 1024 2>&1 </dev/null | grep -q "Cone Angle" ||
    fail "-x 1024 did not print the table of angles"
