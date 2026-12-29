#!/bin/sh

# The wall of a sample port makes it a short cylinder (-y, -Y, and -K).  The sizes of the
# effects are tested against a ray tracer in test_iad_ray_trace.sh.

. "$(dirname "$0")/lib.sh"

announce "iad port walls"

iad() {
    "$IAD_EXECUTABLE" "$@" </dev/null
}

same() {
    [ -n "$2" ] && [ "$2" = "$3" ] || fail "$1: '$2' is not '$3'"
}

# near label tolerance actual expected
near() {
    awk -v t="$2" -v a="$3" -v e="$4" 'BEGIN { d = a - e; exit !(a != "" && d <= t && -d <= t) }' || \
        fail "$1: got $3, expected $4 within $2"
}

# print M_R and M_T for a forward calculation
forward() {
    iad -z -B 3 -c 0 -C 1 -1 "152 12.7 6 1 0.98" -2 "152 12.7 0 1 0.98" "$@" 2>/dev/null |
        awk '/M_[RT] \(sphere\)/ { printf "%s ", $NF }'
}

# bad values are refused
for bad in "-y -1" "-Y -1" "-K 1.1" "-K -0.1" "-y x" "-y 9 -i 60" "-Y 9 -i 60"; do
    # shellcheck disable=SC2086
    if iad -z -a 0.9 -b 1 -d 1 -B 3 -S 1 -1 "152 12.7 6 1 0.98" -2 "152 12.7 6 1 0.98" $bad >/dev/null 2>&1; then
        fail "iad $bad should fail"
    fi
done

sample="-a 0.99 -b 5 -g 0.5 -n 1.4 -d 2"
empty="-a 1 -b 0.000001 -n 1 -d 0.001"
for spheres in 1 2; do
    # shellcheck disable=SC2086
    same "zero length, $spheres" "$(forward $sample -S $spheres -y 0 -Y 0 -K 0.5 -p 20000)" \
        "$(forward $sample -S $spheres -p 20000)"

    # the port wall is made of the same material as the sphere unless -K is used
    # shellcheck disable=SC2086
    same "default reflectance, $spheres" "$(forward $sample -S $spheres -y 2 -Y 2 -p 20000)" \
        "$(forward $sample -S $spheres -y 2 -Y 2 -K 0.98 -p 20000)"

    # nothing in the port is the 100% transmission measurement
    # shellcheck disable=SC2086
    near "empty port, $spheres" 0.002 "$(forward $empty -S $spheres -y 4 -Y 4 -K 0.8 -p 200000 | awk '{ print $2 }')" 1

    # find the properties of a sample from its own M_R and M_T
    # shellcheck disable=SC2086
    measured=$(forward $sample -S $spheres -y 3 -Y 3 -p 1000000)
    found=$(iad -r "${measured%% *}" -t "$(echo "$measured" | awk '{ print $2 }')" -g 0.5 -n 1.4 -d 2 -B 3 -c 0 -C 1 \
        -S $spheres -1 "152 12.7 6 1 0.98" -2 "152 12.7 0 1 0.98" -y 3 -Y 3 -V 0 2>/dev/null | tail -1)
    near "mu_a, $spheres" 0.001 "$(echo "$found" | awk '{ print $6 }')" 0.025
    near "mu_s', $spheres" 0.02 "$(echo "$found" | awk '{ print $7 }')" 1.2375
done

# The columns y, Y, and K do the same as the options
header=$(sed '/^2 *# Two measurements/,$d' "$ROOT_DIR/tests/rxt/2_sphere/sample_E.rxt")
printf '%s\n\nL r t\n800 0.1683 0.24974\n' "$header" > "$TEST_TMP/option.rxt"
printf '%s\n\nL r t y Y K\n800 0.1683 0.24974 2 3 0.9\n' "$header" > "$TEST_TMP/column.rxt"
iad -p 20000 -y 2 -Y 3 -K 0.9 "$TEST_TMP/option.rxt" >/dev/null 2>&1 || fail "options y, Y, and K"
iad -p 20000 "$TEST_TMP/column.rxt" >/dev/null 2>&1 || fail "columns y, Y, and K"
same "options and columns" "$(grep -v '^#' "$TEST_TMP/option.txt")" "$(grep -v '^#' "$TEST_TMP/column.txt")"
same "header" "$(grep -c 'port wall' "$TEST_TMP/option.txt") $(grep 'port wall' "$TEST_TMP/option.txt")" \
    "4 $(grep 'port wall' "$TEST_TMP/column.txt")"

printf '%s\n\nL r t y\n800 0.1683 0.24974 -2\n' "$header" > "$TEST_TMP/bad.rxt"
if iad "$TEST_TMP/bad.rxt" >/dev/null 2>&1; then
    fail "a negative length in a column should fail"
fi

# Each row uses its own wall
printf '%s\n\nL r t y Y K\n800 0.1683 0.24974 0 0 0.9\n801 0.1683 0.24974 2 3 0.9\n802 0.1683 0.24974 0 0 0.9\n' \
    "$header" > "$TEST_TMP/rows.rxt"
iad -p 20000 "$TEST_TMP/rows.rxt" >/dev/null 2>&1 || fail "rows with different walls"
rows=$(awk '!/^#/ && NF > 5 { $1 = ""; print }' "$TEST_TMP/rows.txt")
same "rows without a wall" "$(echo "$rows" | sed -n 1p)" "$(echo "$rows" | sed -n 3p)"
[ "$(echo "$rows" | sed -n 1p)" != "$(echo "$rows" | sed -n 2p)" ] || fail "the wall did nothing"

# Walls are part of the lost light, so say when they are ignored
for off in "-M 0 -S 2" "-S 0"; do
    # shellcheck disable=SC2086
    iad $off -y 2 "$TEST_TMP/option.rxt" 2>&1 >/dev/null | grep -q "port walls (-y and -Y) are ignored" ||
        fail "no warning with $off"
done

# A perfectly white sample is brighter behind a white wall: 1.075 and not 1.057 for an 80% standard.
# A black wall does not lower the limit.
printf '%s\n\nr y K\n1.07 0 1\n1.07 5 1\n1.09 5 1\n1.055 5 0\n' \
    'IAD1 1.4 1.5 1 1 2 0.8 1  100 20 12 5 0.97  100 20 0 5 0.97' > "$TEST_TMP/white.rxt"
iad -M 1 -p 1000 "$TEST_TMP/white.rxt" >/dev/null 2>&1 || true
marks=$(awk '!/^#/ && NF > 5 { printf "%s", ($NF == "R") ? "R" : "." }' "$TEST_TMP/white.txt")
same "largest M_R" "$marks" "R.R."

echo "iad port walls passed"
