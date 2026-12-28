#!/bin/sh

# The wall of the sphere makes the sample port a short cylinder.  These tests compare
# light crossing it with published values and check what must be true for any sample.
#
#   Clausing, Ann. Physik 12, 961 (1932), Table II, tubes with a perfectly white wall
#   Tang et al., Appl. Opt. 57, 1581 (2018), Table 1, integrating sphere ports

. "$(dirname "$0")/lib.sh"

announce "monte carlo port walls"

MC_LOST_EXECUTABLE=${MC_LOST_EXECUTABLE:-"$ROOT_DIR/mc_lost"}
if [ ! -x "$MC_LOST_EXECUTABLE" ]; then
    echo "   (skipped: build it with 'make mc_lost')"
    exit 0
fi

mc() {
    "$MC_LOST_EXECUTABLE" "$@" || fail "mc_lost $*"
}

# near label tolerance actual expected
near() {
    awk -v t="$2" -v a="$3" -v e="$4" 'BEGIN { d = a - e; exit !(a != "" && d <= t && -d <= t) }' || \
        fail "$1: got $3, expected $4 within $2"
}

same() {
    [ -n "$2" ] && [ "$2" = "$3" ] || fail "$1: '$2' is not '$3'"
}

field() {
    echo "$2" | awk -v f="$1" '{ print $f }'
}

# impossible geometry is refused
for bad in "-y -1" "-Y -1" "-y nan" "-y 2 -K 1.1" "-y 2 -K -0.1" "-y 2 -R 2" "-y 2 -S 3" \
    "-y 2 -P 10 -B 11" "-y 6 -P 10 -B 4 -i 45" "-y 2 -P 0" "-y 2 -S 2 -P 10 -Q 12" "-y 2 -C" "-y 2 -f" "-c" "-Y 2 -W 2"; do
    # shellcheck disable=SC2086
    if "$MC_LOST_EXECUTABLE" -p 100 $bad >/dev/null 2>&1; then
        fail "mc_lost $bad should fail"
    fi
done

# A length of zero changes nothing
sample="-a 0.98 -b 5 -g 0.5 -n 1.4 -t 2 -B 3 -P 10 -p 20000"
# shellcheck disable=SC2086
same "zero length" "$(mc $sample -L -y 0 -Y 0 -K 0.5 -R 0.9 -S 2)" "$(mc $sample -L)"

# Light through an empty port.  The sample is thin and clear, and the far port is huge, so
# whatever gets past the wall is transmitted.
# length/diameter, wall reflectance, fraction returned, fraction through
clear="-a 1 -b 0 -n 1 -N 1 -T 0 -t 0.001 -B 1 -P 10 -Q 1000 -m -p 400000"
while read -r ratio white back through; do
    length=$(awk -v r="$ratio" 'BEGIN { print 10 * r }')
    # shellcheck disable=SC2086
    out=$(mc $clear -y "$length" -K "$white")
    near "light returned by wall, L/D=$ratio r=$white" 0.004 "$(field 11 "$out" | sed 's/^-//')" "$back"
    near "light through wall, L/D=$ratio r=$white" 0.004 "$(field 12 "$out" | awk '{ print 1 - $1 }')" "$through"
    # shellcheck disable=SC2086
    out=$(mc $clear -c -y "$length" -K "$white")
    near "empty port, L/D=$ratio r=$white" 0.005 "$(field 3 "$out")" "$back"
done <<'TABLE'
0.05 1    0.0476 0.9524
0.1  1    0.091  0.909
0.5  1    0.328  0.672
1.0  1    0.486  0.514
2.5  1    0.690  0.310
0.1  0.98 0.089  0.907
0.5  0.98 0.318  0.662
1.0  0.96 0.444  0.480
2.5  0.96 0.589  0.243
0.1  0    0      0.819
0.5  0    0      0.382
1.0  0    0      0.172
TABLE

# Light from a white standard behind a white wall has nowhere else to go
# shellcheck disable=SC2086
out=$(mc $clear -c -y 5 -Y 3 -K 1 -R 1)
near "white standard in beam" 1e-8 "$(field 1 "$out")" 1
near "white standard in diffuse light" 1e-8 "$(field 2 "$out")" 1

# The same standard behind a black wall is seen only by light that misses the wall twice.  The beam is
# narrow, and light from the center misses the wall when tan(angle) < R/L.
out=$(mc -c -P 10 -Q 10 -B 0.01 -y 5 -K 0 -R 0.9 -t 0.001 -b 0 -p 400000)
near "standard behind black wall" 0.004 "$(field 1 "$out")" 0.45
same "empty port with black wall" "$(field 3 "$out")" "0.000000000"

# No light may vanish or appear when nothing absorbs and the sample is too thin to spread it
out=$(mc -a 1 -b 1 -g 0 -n 1.4 -N 1 -T 0 -t 0.001 -B 3 -P 10 -y 3 -Y 5 -K 1 -S 2 -m -p 200000)
near "energy in beam" 0.002 "$(echo "$out" | awk '{ print $9 + $10 }')" 0
near "energy in diffuse light" 0.004 "$(echo "$out" | awk '{ print $11 + $12 }')" 0

# Two empty ports of length 5 facing each other are one port with length 10, from Clausing again.  The
# walls may have different reflectances.
out=$(mc -c -S 2 -P 10 -y 5 -Y 5 -K 1)
near "returned by joined ports" 0.003 "$(field 5 "$out")" 0.486
near "through joined ports" 0.003 "$(field 7 "$out")" 0.514
same "walls with different reflectances" "$(mc -c -P 10 -y 5 -Y 3 -K 0.5 -W 0.9 | awk '{ print $3, $4 }')" \
    "$(mc -c -P 10 -y 5 -K 0.5 | awk '{ print $3 }') $(mc -c -P 10 -Y 3 -K 0.9 | awk '{ print $4 }')"

# Light goes from one sphere to the other as easily as it comes back
common="-a 0.99 -b 3 -g 0.5 -n 1.4 -t 2 -B 3 -P 10 -K 0.9 -S 2 -m -p 200000"
# shellcheck disable=SC2086
one=$(mc $common -N 1.5 -T 2 -j 1 -k 0 -y 2 -Y 5 | awk '{ print $4 - $12 }')
# shellcheck disable=SC2086
two=$(mc $common -N 1 -T 0 -j 1.5 -k 2 -y 5 -Y 2 | awk '{ print $4 - $12 }')
near "reciprocity" 0.005 "$one" "$two"

# Turning everything around exchanges the spheres.  The random numbers are the same, so the
# answers are too.
common="-a 0.99 -b 3 -g 0.5 -n 1.4 -t 2 -B 3 -K 0.9 -L -p 20000"
for spheres in 1 2; do
    top="-N 1.5 -T 2 -j 1 -k 0"
    bottom="-N 1 -T 0 -j 1.5 -k 2"
    # shellcheck disable=SC2086
    one=$(mc $common -S $spheres $top -y 2 -Y 5)
    # shellcheck disable=SC2086
    two=$(mc $common -S $spheres $bottom -y 5 -Y 2)
    same "diffuse loss for transmission sphere, $spheres" "$(field 5 "$one")" "$(field 3 "$two")"

    # a flipped sample shows its other face to the beam for M_T only
    # shellcheck disable=SC2086
    flipped=$(mc $common -S $spheres $top -y 2 -Y 5 -f)
    # shellcheck disable=SC2086
    exchanged=$(mc $common -S $spheres $bottom -y 2 -Y 5)
    same "flipped direct R loss, $spheres" "$(field 1 "$flipped")" "$(field 1 "$one")"
    same "flipped direct T loss, $spheres" "$(field 2 "$flipped")" "$(field 2 "$exchanged")"
    same "flipped diffuse T loss, $spheres" "$(field 4 "$flipped")" "$(field 4 "$exchanged")"
done

# With one sphere at a time, each measurement knows only about its own wall
# shellcheck disable=SC2086
both=$(mc $common -y 2 -Y 5)
# shellcheck disable=SC2086
same "M_R ignores the other wall" "$(field 1 "$both") $(field 3 "$both")" "$(mc $common -y 2 | awk '{ print $1, $3 }')"
# shellcheck disable=SC2086
same "M_T ignores the other wall" "$(field 2 "$both") $(field 5 "$both")" "$(mc $common -Y 5 | awk '{ print $2, $5 }')"

echo "monte carlo port walls passed"
